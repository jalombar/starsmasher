Choosing the gravity solver
===========================

By default the gravity of the particles is the direct sum over all pairs.  It
runs on the GPUs of an executable built with ``make`` and on the CPUs of one
built with ``make cpu``.  ``ngravtree`` in ``sph.input`` selects another solver.

Gravity with a tree on the CPUs
-------------------------------

``ngravtree = 1`` computes the gravity with a tree on the CPU cores.  Its cost
grows as :math:`N \log N` instead of :math:`N^2`, and it uses the threads of
every rank (see :doc:`../installation` for the OpenMP build), so with many
particles and few or no GPUs it is much faster than the direct sum.  It needs
``nselfgravity = 1``, which the code sets for you.

The tree is a k-d tree whose leaves hold at most ``nleafgrav`` particles.  It is
built and walked as the tree of Phantom is (Price et al. 2018, PASA 35, e031):
a leaf collects the nodes that are far enough away, replaces each by its
quadrupole in one Taylor series of the force about the centre of the leaf, and
sums the near particles directly with the pair formula of the direct sum.  Two
settings control it, and both are in the reference of ``sph.input``:

* ``treeacc`` is the opening angle :math:`\theta`.  A node is used as a whole if
  :math:`\theta^2 r^2 > (s_A + s_B)^2` and if every pair between the two nodes
  is farther apart than the softening lengths, so that the force between them is
  Newtonian.  Smaller values are more accurate and slower, and ``treeacc = 0``
  gives the direct sum.  The error of the force depends on the model: a star
  that is centrally condensed needs a smaller value than a uniform lattice.
* ``nleafgrav`` is the largest number of particles of a leaf.

The result does not depend on the number of threads (the same bits for any
``OMP_NUM_THREADS``), as in the rest of the code.  The tree, unlike the direct
sum, is not antisymmetric in the forces it gives: the total momentum and angular
momentum of the particles drift slowly, while the total energy is conserved as
well as with the direct sum.  Use the direct sum where they must stay exact.

Things to know when running it:

* It does not use a GPU.  Use ``make cpu`` on a node without one; the
  executable of ``make gpu`` also runs it, but stops at start-up when no GPU is
  visible.
* Every rank builds the whole tree.  With the OpenMP build, one rank with all
  the cores (or one per socket) is the right layout.
* At most ``ngravprocsmax`` (32) ranks compute gravity; the others only do the
  hydrodynamics.
* ``gravtree.f90`` and ``gravpair.f90`` are compiled with ``-mavx2 -mfma
  -fno-trapping-math`` on x86-64, and nothing else is, so the default gravity
  keeps its bits.  ``make TREEFLAGS=`` (empty) builds them for a processor
  without AVX2.

Overlapping the GPUs with the smoothing-length solve
----------------------------------------------------

With the direct sum on the GPUs the card is idle while the CPUs solve the
smoothing lengths.  ``ngravoverlap = 1`` uses that time.  Before the lengths are
solved, the GPU starts the tiles of particles that are far from each block
whatever the lengths turn out to be (almost all the pairs of a large model);
when they are solved the code checks that none has grown past the limit that
was assumed, and the GPU does the remaining tiles and adds the two parts in a
fixed order.  If a length did grow past its limit, which is rare, the gravity of
that step is done again in the usual way and a line is written to the standard
output.

The result is deterministic, but not the same bits as ``ngravoverlap = 0``: the
force sums are grouped differently, which changes them in the last digits.  The
energy is conserved as well as without it.  It is not used with block time steps
(``nblock = 1``) or with the tree on the CPUs.

The default, ``ngravoverlap = -1``, chooses once at the start: 1 for the direct
sum on one GPU and for the tree on the GPUs, and 0 for the direct sum on more than
one GPU (``ngravprocs`` above 1, or ``ngpuperrank`` other than 1), where the
overlap made the step longer for 100k to 500k particles (it made it shorter at 2M,
where the tree is the better solver, which ``ngravtree = -1`` takes), and 0 where
there is no CUDA library (``make cpu``, the Metal build).  The choice is written in the
log of rank 0.  ``ngravoverlap = 0`` and ``ngravoverlap = 1`` set it by hand;
``ngravoverlap = 0`` gives back the bits of the direct sum without the overlap.

Several GPUs for one process
----------------------------

By default each process that does gravity (up to ``ngravprocs`` of them) uses one
GPU.  ``ngpuperrank = N`` lets a process use ``N`` GPUs: the process with local
number *r* on its node uses the GPUs *r*\ N to *r*\ N + N - 1.  Each of them sorts
all the particles in the same order, takes a run of whole blocks of the sorted
list and sums over all the other particles with the same division as a single
GPU, so **the forces have the same bits for any** ``N``, however the blocks are
shared.  The blocks are shared in proportion to the speed each GPU showed in the
last calls, which moves only the borders between the runs; a warning is written
when the GPUs of a process are out of balance (the slowest more than 10% above
the mean) in three calls in a row.  ``ngpuperrank = 0`` divides all the GPUs of
the node among the gravity processes.

This is the way to use all the GPUs of a node from a single process that has all
the cores (``-np 1`` with the OpenMP build): the preparation of the particles
and the sort are done by every GPU, so the gain is smaller than the number of
GPUs for a small number of particles.  It works with ``ngravoverlap = 1``.  The
tree gravity on the CPUs does not use the GPUs, and the block time steps use
the first GPU of the process only.

The tree on the GPUs
--------------------

``ngravtree = 2`` is the same tree gravity as ``ngravtree = 1`` (the same opening
criterion, the same Taylor series of the far field about the centre of mass of each
leaf, the same pair formula for the leaves that are near), with the visit of the
tree done by the GPUs.  The CPUs make the tree and its moments, and the GPUs do the
rest: a warp for each leaf, a thread for each particle.  It needs a build with CUDA
(``make cpu`` and the Metal build stop with a message) and ``nleafgrav`` of at most
32; ``treeacc`` and ``nleafgrav`` mean the same as for ``ngravtree = 1``, and the
default is still ``ngravtree = 0``, the direct sum.

The forces differ from those of ``ngravtree = 1`` with the same ``treeacc`` and
``nleafgrav`` only by the rounding of the float arithmetic of the GPU, which is far
below the error of the tree itself.  The force on a particle depends on the tree and
on nothing else: **the same bits for any number of GPUs** (``ngpuperrank``), **of
processes and of threads**, and with block steps the active particles have the bits
they have when all are active.  (The dumps of two runs with a different number of
processes still differ, with every gravity solver, because the sums of the SPH part
depend on it.)

A leaf that holds a particle whose softening length is larger than a star (the
particles thrown out of a collision) cannot use any node near it: its list is the
whole system.  Such a leaf is divided in chunks of its list that different warps, and
different GPUs, do, and the sums of the chunks are added in a fixed order, so that the
bits do not depend on who did what; the other leaves are done as they would be
otherwise.  With several GPUs for one process the leaves are divided among the GPUs in
proportion to the speed each showed in its first pass.

``ngravoverlap = 1`` with ``ngravtree = 2`` makes the tree and queues the visit on the
GPUs as soon as the smoothing lengths are solved (before the pressure is computed, which
the CPUs do while the GPUs visit the tree), and collects the forces after the
loop over the pairs, so that the CPUs and the GPUs work together.  Everything of the
tree and of the buffers of the visit but the smoothing lengths (the nodes, the order of the particles, the
moments of the nodes) depends on the positions and the masses only, so the CPUs make it while the GPUs solve the
smoothing lengths (see :doc:`gpu_sph`); when the lengths are final the CPUs add the smoothing lengths of the particles
and the largest one of each node.  The bits are those of ``ngravoverlap = 0``.

As the tree on the CPUs, the tree on the GPUs does not conserve the momentum and the
angular momentum exactly, and conserves the energy as well as the direct sum does.  Use
one process with the OpenMP build: every process builds the whole tree, so one process
for each GPU repeats the work.

Letting the code choose
-----------------------

``ngravtree = -1`` chooses the solver once, when the number of particles N is known,
and writes the choice in the log of rank 0, for example::

   gravity: ngravtree=-1 (auto): N=499770 >= ngravtreeauto=5000 and a GPU -> ngravtree=2 (tree walked on the GPU)

.. warning::

   With ``ngravtree = -1`` the code can take the tree, which does not conserve the angular momentum as the direct sum does.
   How well it does depends on the opening angle ``treeacc``: a smaller angle conserves it better and takes more time,
   above all when the CPUs walk the tree.  A small change of the total energy does not show that the angular momentum is
   conserved, so check both.  Where the angular momentum matters, keep ``ngravtree = 0``, the default: ``ngpusph = -1`` still
   chooses the part of the SPH done on the GPU then.

The rule is:

* no GPU (the CPU build, or no GPU on the node): the tree on the CPUs (1);
* a GPU and N below ``ngravtreeauto``: the direct sum (0);
* a GPU and N at least ``ngravtreeauto``: the tree walked on the GPU (2), if
  ``nleafgrav`` is at most 32, and the direct sum otherwise;
* ``ngravtreeauto = -1``, the default, is 5000 when there is one process and the GPU does the SPH too
  (``ngpusph`` 3, 7 or -1, in a run whose forces the GPU can do), and 299000 otherwise;
* no gravity (``ngr = 0``), no self-gravity or an invalid tree setting: the direct
  sum, with the reason in the log, rather than a stop;
* a GPU that cannot walk the tree (the Metal build): the direct sum.

The choice depends on nothing but N and the hardware, never on a time measured during
the run, so a run and its restart choose the same, and the results are bit for bit
those of the value chosen, set by hand.  The part of the SPH done on the GPUs is chosen the same way
by ``ngpusph = -1`` from the gravity chosen here, the threads per rank and the GPUs (see :doc:`gpu_sph`).  ``ngravtreeauto`` was measured on one kind
of node (63 cores and Blackwell GPUs); on other hardware the best value may be
different; :doc:`autotune` measures the pairs of ``ngravtree`` and ``ngpusph`` on your machine and your input and says which values to write.  ``ngravoverlap = -1`` (the default) then takes the value that suits the
choice, 1 for the tree on the GPU.  With several MPI processes
the rule is the same, but the tree is built by each of them, so one process is
advised.  The default stays ``ngravtree = 0``, which keeps the results of earlier
versions.
