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
well as with the direct sum.  ``ngravbal = 1`` removes most of this drift (see
`Momentum and angular momentum with the tree`_).  Use the direct sum where they
must stay exact.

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
otherwise.  (With ``ngravorder = 4`` and a large opening angle we divide the particles
of the leaf in groups instead, and each group has a list of its own.)  With several
GPUs for one process the leaves are divided among the GPUs in proportion to the speed
each showed in its first pass.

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

The order of the expansion
--------------------------

The tree replaces each distant node by the first terms of a series.  The default,
``ngravorder = 3``, uses the mass and the quadrupole of the node.  With ``ngravorder = 4`` we
add the octupole and one more derivative of the force.  For the same ``treeacc`` the forces
are then several times more accurate, so a larger opening angle can be used.  For example, with
60,000 particles or more in each star the errors with ``ngravorder = 4`` and ``treeacc = 0.6``
are about as large as those with ``ngravorder = 3`` and ``treeacc = 0.3``, the defaults.  With
20,000 particles they are several times larger, and a smaller angle is a better choice.  This
works with ``ngravtree = 1`` and 2.

With a larger angle the angular momentum drifts more, even where the forces are as accurate as
before.  We then recommend ``ngravbal = 1`` (see `Momentum and angular momentum with the tree`_).

Point particles and the tree
----------------------------

The force on a point particle, such as a black hole or the core of a giant, and its potential
are a direct sum over all the particles, also when the other particles use the tree
(``ngravtree = 1`` or 2).  A point particle can hold most of the mass, and the error of its
potential would then be a large error of the total energy.  With more than 64 point particles
the tree is used for them too.

Reusing the structure of the tree
---------------------------------

Building the tree has two parts.  The structure determines which particles share a node and how
the nodes are connected.  The properties of each node, such as its mass, center of mass, size
and quadrupole, are then computed from the particles that it contains.  Because particles move
very little in one step, the same structure can be used for several steps.  With
``ngravrebuild = k``, where ``k`` is from 2 to 16, the structure is built once every ``k``
steps.

The properties of the nodes are computed from the current positions, masses and smoothing
lengths at every step.  The opening criterion therefore uses the true size of each node, and a
node whose particles have moved apart is simply opened more often.  An old structure makes the
calculation slower rather than less accurate, although the results differ from those of
``ngravrebuild = 1`` in the last digits.

The default is ``ngravrebuild = 1``, which builds the structure at every step.  A larger value
helps when a GPU walks the tree and there are few CPU threads for each GPU, because the GPU
then waits for the CPUs to build the tree.  With many threads there is little to gain.  With
``ngravrebuild = -1`` the code uses 16 if ``ngravtree = 2`` and there are at most 32 threads for
each GPU, and 1 otherwise, and writes the choice to ``log0.sph``.

The structure is also rebuilt after each ``restartrad.sph`` is written, so that a run restarted
from that file gives the same results as one that continued, and whenever the number of
particles changes.  The setting has no effect with block time steps or with the direct sum.

Building the tree on the GPU
----------------------------

With ``ngravtree = 2`` the CPUs build the tree and the GPU walks it.  With
``ngravdevtree = 1`` the GPU builds the tree as well, so the time for the gravity no longer
depends on the number of threads.  This requires that the SPH is done on the GPU (``ngpusph``
above 0), with one rank, one GPU (``ngpuperrank = 1``) and shared time steps, and that
``ngravoverlap`` is not 0.  Otherwise the CPUs build the tree, and ``log0.sph`` says so.  They
also build it at the first step of every run.

* The tree is a different one: its nodes are cells of the space-filling curve along which the
  GPU sorts the particles.  The accuracy is similar to that of the other tree for the same
  ``treeacc``, but the results are not bit-for-bit the same.
* With ``ngravorder = 4`` the opening criterion is based on the size of the first neglected
  term, and ``treeacc`` sets the tolerance.  Light nodes are accepted at a wider angle than
  heavy ones.
* With ``ngravrebuild = k`` the GPU sorts the particles once every ``k`` steps.
  ``ngravrebuild = -1`` is then 16, whatever the number of threads.

The results do not depend on the number of threads, and a restarted run gives the same
results as one that was not interrupted.

Calculating the gravity less often
----------------------------------

The gravitational acceleration of a particle usually changes little from one step to the
next.  With ``ngravevery = k`` (2 to 16) the code calculates the gravity at most once every
``k`` steps.  In between, it predicts the acceleration and the potential of each particle by
linear extrapolation from the last two calculated values.  The other forces are still
calculated at every step.

* At each calculation the code measures the error that the prediction would have had.  It
  calculates the gravity again as soon as it expects the relative error to exceed
  ``gravevtol`` (``1.d-3`` by default).  With ``gravevtol = 0`` only ``ngravevery`` counts.
* The same calculation also gives back the velocity that the particles did not receive because
  of that error.  Without this, the errors of successive predictions would add up.
* The product of ``ngravevery`` and ``cn1`` is limited to 1.25, or four steps for
  ``cn1 = 0.3``, because a star at rest slowly gains energy when the same prediction is used
  for longer.  A larger value is reduced, and ``log0.sph`` says so.
* The stored values are discarded at each checkpoint, so a restarted run gives the same
  results as one that was not interrupted.
* The parameter has no effect with block time steps, in a corotating relaxation (``nrelax``
  of 2 or more), or without gravity.

The numbers of calculated and predicted steps, and the largest error, are written to
``log0.sph`` at the end of the run.

Letting the code choose
-----------------------

``ngravtree = -1`` chooses the solver once, when the number of particles N is known,
and writes the choice in the log of rank 0, for example::

   gravity: ngravtree=-1 (auto): N=499770 >= ngravtreeauto=5000 and a GPU -> ngravtree=2 (tree walked on the GPU)

.. warning::

   With ``ngravtree = -1`` the code can take the tree, which does not conserve the angular momentum as the direct sum does.
   How well it does depends on the opening angle ``treeacc``: a smaller angle conserves it better and takes more time,
   above all when the CPUs walk the tree.  A small change of the total energy does not show that the angular momentum is
   conserved, so check both.  ``ngravbal = 1`` removes most of the drift (see below).  Where the angular
   momentum must be conserved exactly, keep ``ngravtree = 0``, the default: ``ngpusph = -1`` still chooses the part of the
   SPH done on the GPU then.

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

The choice does not involve any timing, so a run and its restart choose the same solver on
the same hardware, and the results are identical to those obtained by setting that value by
hand.  The part of the SPH done on the GPUs can be chosen in the same way with
``ngpusph = -1`` (see :doc:`gpu_sph`).  The best value of ``ngravtreeauto`` depends on the
hardware, and the script described in :doc:`autotune` can be used to compare the solvers on
your machine.

With ``ngravoverlap = -1``, the default, the overlap of the CPU and GPU work is set to suit
the solver that is chosen.  Because each MPI process builds its own copy of the tree, we
recommend using one process with the tree.  The default remains ``ngravtree = 0``.

Momentum and angular momentum with the tree
-------------------------------------------

In a direct sum the forces between two particles are equal and opposite, so the total momentum
and angular momentum are conserved.  This is not true with a tree, which leaves a small net
force and a small net torque on the system.  The center of mass then moves, and the angular
momentum drifts during a long run.

With ``ngravbal = 1`` the code removes the net force and the net torque at every step.  The
correction of each particle is in proportion to the square of its own gravity, because the error
of the tree is larger where the gravity is strong.  It is always a very small part of the gravity
of the particle, and it hardly touches the gas that is far from the stars.  The drift of the
angular momentum becomes much smaller, and the energy is conserved as well as before.

* It is used with ``ngravtree`` of 1 or 2 and shared time steps.
* It is not used in the relaxation of a star whose core particle is held in place.

In the cases where it is not used the code turns it off, and ``log0.sph`` says so.
