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
well as with the direct sum.  ``ngravbal = 1`` takes this drift away (see "The momentum
and the angular momentum" below).

The force on a point particle (``u = 0``: a black hole, a compact object, the core
of a giant) and its potential are always a direct sum over all the particles, with
``ngravtree = 1`` and 2, as long as there are at most 64 of them.  The error of the
tree in that potential is small, but in the total energy it is multiplied by the
mass of the point particle.  A star of 20000 particles that passes a black hole of
:math:`10^6` solar masses (``rp = 80``, ``treeacc = 0.45``) moved the energy of the
run by 2.6 times that of the star; with the direct sum for the black hole it moves
by 0.006, as with ``ngravtree = 0``, and the step takes the same time.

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
otherwise.  The visit of the tree is made once: it leaves the list of such a leaf on
the GPU, and the warps that have no more leaves to visit take its chunks while the last
leaves are still being done (with one GPU for each process; with several, the chunks are
done after the leaves).  With one GPU the step of the collision of two Suns (two stars of 99954
particles) goes from 7.43 to 6.88 ms at the pericentre (-7%) and from 7.96 to 7.48 ms late
(-6%) on an H100 with 28 threads, the whole collision from 53.0 to 49.8 s; on an L40S with 8
threads from 9.24 to 9.00 ms (-3%) and from 10.08 to 9.78 ms (-3%).  A star of 499860 particles,
which has few such leaves, takes the same time.  With several GPUs for one process the leaves are divided among the GPUs in
proportion to the speed each showed in its first pass.

``ngravoverlap = 1`` with ``ngravtree = 2`` makes the tree and queues the visit on the
GPUs as soon as the smoothing lengths are solved (before the pressure is computed, which
the CPUs do while the GPUs visit the tree), and collects the forces after the
loop over the pairs, so that the CPUs and the GPUs work together.  Everything of the
tree and of the buffers of the visit but the smoothing lengths (the nodes, the order of the particles, the
moments of the nodes) depends on the positions and the masses only, so the CPUs make it while the GPUs solve the
smoothing lengths (see :doc:`gpu_sph`); when the lengths are final the CPUs add the smoothing lengths of the particles
and the largest one of each node.  When the pressure is made on the GPU too (one GPU, ``ngpusph = 7``) the CPUs make only the nodes and the order of the particles in that time, and the rest when the GPU has the pair sums of
the forces to do.  The bits are those of ``ngravoverlap = 0``.

With one GPU and few threads the smoothing lengths can be ready before the nodes of the tree are.  The CPUs look for them between one
subtree and the next: if they have arrived, the CPUs first give the GPU the forces and then make the subtrees that are left.  The tree
is the same (``SPHGPU_TREESPLIT``, a test of the code, makes this happen never, 0, or always, 1).  With 8 threads the pericentre of the
collision of two Suns goes from 13.4 to 12.1 ms (-9%) on an L40S, the star of 499860 particles
from 26.1 to 22.7 ms (-13%); on an H100 the change is within the noise of the runs (1 to 2%).

The top of the tree is found with the order of the particles in the tree of the step before: 32 particles that follow each other in
it are near in space, and at most levels they are on one side of the cut together, so the CPUs look at their box instead of at each
particle; the particles are then moved once, to the place of their subtree.  The nodes and the order of the particles are, bit for
bit, those of the construction by levels.  With 8 threads the pericentre of the collision goes
from 12.1 to 11.1 ms (-9%) on an L40S and from 14.5 to 12.7 ms (-12%) on an H100, the star of 499860
particles from 22.7 to 21.3 ms (-6%) on an L40S.

With one GPU that has the SPH too, the particles that the visit reads (positions, masses and smoothing lengths, in the order of the tree) are put together by the GPU, which holds them, and the CPUs give it only the order
and the nodes.  The bits are the same (``SPHGPU_NOTREESRC=1`` gives back the way through the CPUs, for comparisons).

As the tree on the CPUs, the tree on the GPUs does not conserve the momentum and the
angular momentum exactly unless ``ngravbal = 1``, and conserves the energy as well as the
direct sum does.  Use one process with the OpenMP build: every process builds the whole
tree, so one process for each GPU repeats the work.

The opening angle against time and accuracy
-------------------------------------------

The default opening angle is ``treeacc = 0.45``.  A larger angle opens fewer nodes: the step is shorter and the forces are less accurate.  The measure, on the collision of two Suns (two relaxed
Suns, 199908 particles, parabolic orbit, ``sep0 = 15``, ``rp = 1``, to t = 30; ``ngravtree = 2``, ``nleafgrav = 24``, ``ngpusph = 7``, one H100, 63 threads, two runs of each):

=========== ======= ====================== ================= ==================================
``treeacc`` steps   time of the steps (s)  dE/E at t = 30    force error at the pericentre
=========== ======= ====================== ================= ==================================
0.45        6837    55.5, 55.8             5.4e-5            3.3e-4, 2.3e-3
0.55        6758    51.3, 51.6             5.3e-5            4.5e-4, 2.8e-3
0.65        6823    50.1, 50.3             8.1e-5            6.4e-4, 3.5e-3
0.8         6842    50.2, 50.2             1.3e-4            1.1e-3, 4.4e-3
=========== ======= ====================== ================= ==================================

The error of the force is the relative error of the acceleration of a particle against the sum over all the pairs: the median and the 99th percentile of about 1000 particles, averaged over a probe every three steps
of the window at the pericentre (measured with ``ngravtree = 1``, which gives the forces of ``ngravtree = 2`` but for the rounding).  In the other windows of the collision (the start, t = 8, late) the
median goes from 3.5e-4 to 5.4e-4 with 0.45, from 5.2e-4 to 6.9e-4 with 0.55, from 7.4e-4 to 8.7e-4 with 0.65 and from 1.1e-3 to 1.3e-3 with 0.8.

With 0.55 the run is 7.7% shorter, the energy is conserved as well, the median error of the force is 1.25 to 1.5 times larger, and the final state agrees with that of 0.45 as closely as two runs with different
Courant numbers agree with each other (the distance of the two centres of mass to 6e-4, their orbital energy to 3e-3, the largest density to 1.3e-3).  With 0.65 the run is 10% shorter and the energy starts to
move (8.1e-5).  With 0.8 nothing more is gained, and the orbital energy of the two centres of mass is shifted by 2e-3 to 3.6e-3, with the same sign for two pairs of Courant numbers.  The default stays 0.45, the more accurate
value: the 4 s it costs in this run were not thought worth forces that are less accurate.  ``treeacc = 0.55`` in ``sph.input`` is the value to try where the time matters more.  This is one collision at one
resolution; the error of a tree depends on the model.

A far field of higher order
---------------------------

``ngravorder = 4`` adds one term to the far field of the tree (``ngravtree = 1`` and ``2``): a node is replaced by its mass, quadrupole and octupole, and the force at the particles of a leaf is a series with
one more derivative.  At the same opening angle the error of the force is several times smaller, so a larger angle can be used, with fewer particles summed one by one.  The default, ``ngravorder = 3``, gives
the bits of the code before the option existed.

Relative error of the acceleration of all the particles against the direct sum, median and 99th percentile (the collision of two Suns above, near the pericentre and late, and a star of 500000 particles;
``ngravtree = 2``, ``nleafgrav = 24``):

=================================== ================= ================= =================
setting                             pericentre        late              star 500k
=================================== ================= ================= =================
``treeacc = 0.45`` (the default)    8.9e-4, 6.3e-3    8.6e-4, 7.8e-3    5.4e-4, 4.5e-3
``ngravorder = 4, treeacc = 0.45``  1.3e-4, 1.2e-3    1.1e-4, 1.4e-3    6.4e-5, 8.7e-4
``ngravorder = 4, treeacc = 0.55``  2.5e-4, 2.6e-3    1.9e-4, 2.8e-3    1.2e-4, 2.0e-3
``ngravorder = 4, treeacc = 0.60``  3.3e-4, 4.0e-3    2.3e-4, 4.0e-3    1.4e-4, 2.8e-3
``ngravorder = 4, treeacc = 0.70``  5.2e-4, 6.5e-3    3.4e-4, 6.1e-3    2.1e-4, 4.5e-3
=================================== ================= ================= =================

(These errors are those of all the particles of one step; the table above has the means of a probe of 1000 particles over a window.)

``ngravorder = 4, treeacc = 0.60`` is the setting to try: every column is better than the default, and the tree takes about a third less time on the GPU.  With a larger angle the time hardly falls,
because the softening lengths decide what is near.

Time of a step, one L40S with 8 threads, ``ngpusph = 7`` (two runs of each, which agree to 1%):

=================================== ================= ================= ================= =================
setting                             pericentre        between the two   late              star 2 million
=================================== ================= ================= ================= =================
``treeacc = 0.45`` (the default)    9.0 ms            9.4 ms            9.8 ms            77.4 ms
``ngravorder = 4, treeacc = 0.45``  9.1 ms            9.4 ms            9.9 ms            78.3 ms
``ngravorder = 4, treeacc = 0.55``  8.5 ms            9.1 ms            9.2 ms            70.7 ms
``ngravorder = 4, treeacc = 0.60``  8.3 ms            9.0 ms            8.8 ms            68.2 ms
=================================== ================= ================= ================= =================

With ``treeacc`` from 0.57 up (and the usual number of neighbours) a leaf that has more than 224 leaves near it is divided in groups of particles, each with a visit of its own.  Such a leaf is made of particles
that are far apart or have a very large softening length, as those thrown out by a collision, and without the division it would be summed with nearly the whole system: at the pericentre 38 leaves of 11865 held 9%
of all the pairs.

Making the structure of the tree less often
-------------------------------------------

The tree of ``ngravtree = 1`` and ``2`` has two parts.  The structure says which particles share a node, in what order the particles are, and which node is the parent of which; it
depends on the positions only.  The values of a node (its centre of mass, its size, the largest softening length of its particles, its mass and quadrupole) are computed from the
positions, masses and smoothing lengths of the step.  With ``ngravrebuild = k`` (2 to 16) the structure is made in one step of every ``k`` and the other steps read the
positions again in the order of that structure; the values of every node are made again in every step.  The opening criterion therefore always uses the true size of a node, as
it is now: an old structure only makes the nodes less compact (a few more of them are opened), it never makes a force wrong.  The steps of a cycle use the structure made in
the first one, so the oldest is ``k - 1`` steps old; ``k`` is at most 16 because the nodes lose their compactness with the age (a structure of 1000 steps costs 4 ms more at the
pericentre of the collision on an H100) and the error of the forces was measured only up to 15 steps (the median and the 99th percentile of the relative error against the sum over all the pairs are the
same as for a new structure).

``ngravrebuild = 1`` (the default) makes the structure in every step, and gives the bits of the code before the option existed.  With ``k > 1``:

* the forces differ from those of ``k = 1`` in the last digits, and the energy of the collision of two Suns (two relaxed Suns, 199908 particles, to t = 30) is conserved as well as with ``k = 1``:
  dE/E at t = 30 is 5.5e-5 with ``k = 1`` and 1.7e-5 with ``k = 16`` with the default Courant numbers, and 3.9e-4 and 3.7e-4 with ``cn1 = 0.45``, ``cn3 = 0.2``; the distance between the
  two stars and the largest density at t = 20.68 (the pericentre) and 30 agree with those of ``k = 1`` to 6e-4 and 4e-4 (``k = 16``);
* the result does not depend on the number of threads, the devices, ``ngravoverlap``, or on the integration on the device (the bits are the same with 4, 8 and 63 threads, on an
  H100 and on an L40S, with ``ngravoverlap`` 0 and 1 and with ``SPHGPU_NOINT=1``);
* the structure is also made at the first step after the checkpoint ``restartrad.sph`` is written (every 1000 steps), so that a run that goes on and one that starts from the checkpoint make it at the same step
  and give the same bits (the dump ``tjumpahead`` header field apart, which differs even with ``k = 1``).  The result does not depend on how often ``out*.sph`` are written; a run started from a copy of an ``out*.sph``
  dump makes the structure at its first step, which is not where the run that went on made it, so its result differs from that run in the last digits;
* a force computed outside a step (the first one of a run, those of ``eatem`` and of a jump ahead) always makes the structure, and a change of the number of particles makes it too;
* it works with ``ngravtree = 1`` as well as ``2`` (the mean step of the star of 500000 particles on an H100 with 63 threads is 2.9% shorter with ``k = 16``, three repetitions, the intervals apart), and has no effect with block steps (``nblock = 1``) or the direct sum (``ngravtree = 0``), where the value is 1 and the log says so.

The gain is the work of the CPUs that the GPU waits for.  Mean step of the collision with ``k = 16`` against ``k = 1`` (the four windows of the collision of two Suns of 199908
particles, one rank, one device, ``ngravtree = 2``, ``treeacc = 0.45``, ``nleafgrav = 24``, ``ngpusph = 7``; five repetitions on an H100, three on an L40S; the windows are at the
start, at t = 8, at the pericentre and late in the collision):

====================== ========= ========= ========== ========= ========== =========
                       start     t = 8     pericentre late      star 500k  star 2M
====================== ========= ========= ========== ========= ========== =========
H100, 8 threads        -17.8%    -14.3%    -17.1%     -20.5%    -13.6%     -17.7%
H100, 16 threads       -22.2%    n.m.      -13.9%     -13.7%    -12.0%     n.m.
H100, 32 threads       -2.6%     n.m.      -7.5%      -0.6%     -3.9%      n.m.
H100, 63 threads       -5.5%     -2.2%     -9.1%      -3.7%     -2.9%      +0.2%
L40S, 8 threads        -21.6%    -19.7%    -18.0%     -25.1%    -7.1%      -12.1%
====================== ========= ========= ========== ========= ========== =========

``n.m.``: not measured.  The two last columns are single relaxed stars (500000 and 2000000 particles).

With 63 threads the host makes the tree in 1.2 to 1.7 ms of a step of 6 to 8 ms, most of it hidden behind the work of the GPU; with 8 threads the host needs 4 to 5 ms and the GPU waits for it.  No cell of the
table was slower with ``k = 16`` than with ``k = 1`` beyond the spread of the repetitions.  The spread of the step with 63 threads on the shared node is as large as the gain: a second job of five repetitions with the same
builds gave -1.8% (start), -1.2% (t = 8), -4.0% (pericentre), +1.0% (late) and -3.1% (star 500k), with the intervals touching, where the table has -5.5%, -2.2%, -9.1%, -3.7% and -2.9%.  The whole collision of two Suns to t = 30
(6837 steps): the time of the steps goes from 54.7 s to 54.2 s (-0.9%) on an H100 with 63 threads, from 82.4 s to 66.5 s (-19.3%) with 8 threads, and from 121.4 s to 97.3 s (-19.9%) on an L40S with 8 threads
(two repetitions on the H100, one on the L40S).  ``k = 8`` gives nearly the same (-1.1%, -18.7%, -19.0%); ``k = 16`` was a little faster in most cells and is within the energy limit as well.

``ngravrebuild = -1`` chooses 16 for the tree on the GPUs (``ngravtree = 2``) with at most 32 threads of the gravity process for each GPU (the number of threads of the rank divided by ``ngpuperrank``), and 1 otherwise (more
threads, where the gain is small and not reproducible, the tree on the CPUs, block steps, the direct sum), from nothing but the threads, the GPUs and the options (never from a time measured), and writes the choice in the log of rank 0.
The result with the automatic value depends on the number of threads only through that limit.

The default is ``ngravrebuild = 1``: the option is off unless ``sph.input`` writes it.  It is faster only with few CPU threads for each GPU (the rows of 8 and 16 threads above); with
all the cores of a node for one GPU it gains nothing that can be told from the spread, and it changes the last digits of the result.  With the wider nodes of ``ngravorder = 4`` at 0.60 there is less to gain: with 8 threads on an
L40S ``k = 8`` made the runs of two stars 2 to 6% shorter, and that of three stars longer.

The tree made on the GPU
------------------------

``ngravdevtree = 1`` (0, the default, leaves it off) lets the GPU make the tree of ``ngravtree = 2`` as well.  The CPUs then have nothing to do for the gravity, and the time of a step does not depend on how many
of them there are.  It works where one GPU holds everything: one process, one GPU, ``ngpusph`` 3 or 7, shared steps (``nblock = 0``), ``ngravoverlap = 1`` (what the automatic value gives), in the steps of the
integration.  Elsewhere the CPUs make the tree as without the option, and a line of ``log0.sph`` says so; they make it in the first evaluation of a run too.

It is another tree.  The SPH on the GPU holds the particles in the order of a space-filling curve (Hilbert's), and the nodes are the cells of that curve: a cube, a half of it or a quarter, each divided in two until it
has few enough particles (at most 4/3 of ``nleafgrav`` for a cube, ``nleafgrav`` for a half and 2/3 for a quarter, and never more than 32).  The moments of the nodes, the series of the far field and the pairs of the
leaves are those of the other tree.

What decides whether a node is taken whole depends on ``ngravorder``:

* with 3 it is the opening angle, as in the other trees;
* with 4 ``treeacc`` says how large the errors may be instead.  The first term that the series leaves out must be less, in the force and in the potential, than the one that a node with 1/256 of the whole attraction would have
  under the angle ``treeacc``.  Most nodes weigh less than that and are taken under a wider angle (up to 0.9), the few that weigh more under a narrower one.

The last digits are therefore not those of ``ngravdevtree = 0``.  They depend on nothing else: the same bits with any number of threads, and in a run that goes on from its checkpoint.  Relative error of the accelerations of the
gravity against the sum over all the pairs (median, 99th percentile), in the collision of two Suns (199908 particles) and in a star of 499860:

===================================  ==================  ==================  ==================  ==================
setting, and who makes the tree      pericentre          between the two     late                star 500k
===================================  ==================  ==================  ==================  ==================
``ngravorder=3``, 0.45: the CPUs     8.9e-4, 6.3e-3      8.7e-4, 5.0e-3      8.6e-4, 7.8e-3      5.5e-4, 4.5e-3
``ngravorder=3``, 0.45: the GPU      1.2e-3, 7.3e-3      1.3e-3, 7.3e-3      1.0e-3, 7.7e-3      5.7e-4, 7.2e-3
``ngravorder=4``, 0.60: the CPUs     3.3e-4, 4.0e-3      2.9e-4, 3.2e-3      2.3e-4, 4.0e-3      1.4e-4, 2.9e-3
``ngravorder=4``, 0.60: the GPU      3.0e-4, 2.7e-3      2.2e-4, 3.1e-3      1.8e-4, 2.3e-3      1.1e-4, 3.1e-3
===================================  ==================  ==================  ==================  ==================

With ``ngravrebuild = k`` the order of the curve, and with it the nodes of this tree, is made every ``k`` steps, and the steps in between use it with the positions of their own time: the boxes in which the GPU looks for the
neighbours, the sizes and the moments of the nodes are always those of now.  Here it saves the time of the GPU that goes in sorting the particles, so it does not matter how many threads there are, and ``ngravrebuild = -1`` is
16 whatever their number.  As with the other tree the order is made again after each checkpoint, so that a run that goes on and one that starts from the file give the same bits.  On an L40S a whole collision takes
4% less time with it, and 10% less with ``ngravevery = 4``; ``k = 8`` and 16 are the same within the noise.
The errors of the tree have the same sign as long as the order is held, and what they leave of the angular momentum adds up: its drift grows with the square root of ``k``.  Write ``ngravbal = 1`` too, which takes it away (below).

``log0.sph`` counts, at the end of a run, the visits of trees made by the GPU, and the steps that made or kept the order.

Finding the gravity less often
------------------------------

The acceleration that the gravity gives a particle changes over the dynamical time of the star, and the step is some hundred times shorter.  With ``ngravevery = k`` (2 to 16) the gravity is found in
one step of every ``k`` at most; in the other steps the acceleration and the potential of each particle are the straight line in time through its last two calculated values.  The pressure and
viscosity forces are found in every step, as always.  ``ngravevery = 1`` (the default) finds the gravity in every step and gives the bits of the code before the option existed.

``k`` is a limit.  Every calculation is compared with what the line through the two values before it would have given (the root of the sum of the squared differences over that of the squared
accelerations), and the next prediction stops where its error would pass ``gravevtol`` (default ``1.d-3``; 0 turns this off, and ``k`` is then the rule).

``ngravevery`` times ``cn1`` is at most 1.25, which is 4 steps with ``cn1 = 0.3``: a larger value is made smaller, and ``log0.sph`` says so.  Particles that are close to each other bounce, in a few times the
time :math:`h/c` in which the sound crosses a smoothing length, and a step is at most ``cn1`` of those times.  A line that is followed for more than about half of a bounce pushes them at the wrong moment and
feeds it.  A collision of some thousand steps does not show it, but a star at rest gains energy without end: with a gravity found every 16 steps a Sun of 99954 particles gained 8.9e-4 of its energy in 16,700
steps (150 units of time), with 6 it gained 8.4e-5, and with 4 it gained 8e-6, against 3e-6 with ``k = 1``.  The viscosity damps the bounces: a star of 3000 particles showed nothing up to ``k cn1 = 2.1`` with
``alpha = 1``, up to 1.5 with 0.5 and up to 1.2 with 0.1 (steps with ``cn1`` from 0.15 to 0.45, and the three kernels).  What is left of the nearly head-on collision of the table below, followed for 255 units of time
(39,000 steps) with 4 steps, keeps its energy to 8e-5.

What a line gets wrong does not add up from one to the next.  As long as the gravity of a particle bends the same way, all its lines miss it on the same side, and the velocity that the particle has not got would grow
with every predicted step.  The next calculation measures that error, and the step that makes it gives the velocity back: its acceleration is the gravity just found plus a part of the difference from the line, which follows from the
times of the steps alone.  For how long that acceleration will move the velocities is known only when the next step is: the longest step since the calculation before stands for it, and what was given too little or too much goes to the
next calculation.  So a step that becomes a hundred times shorter for a moment, where two stars begin to touch, does no harm.  Two stars that pass each other, with a calculation every 4 steps, end 1.5e-5 from where they end with
``k = 1``; without the return it was 6e-4.

Largest relative change of the energy over the whole run, and the one at its end, with the settings for one GPU of :doc:`faster_settings`:

============================== ================== ==================== ====================
run                            ``k = 1``          ``ngravevery = 4``   steps with gravity
============================== ================== ==================== ====================
parabolic, to t = 30           2.0e-5, -4.5e-6    3.7e-5, 1.9e-6       1123 of 4248
nearly head on, to t = 45      4.7e-4, 8.5e-5     4.9e-4, 4.5e-6       2386 of 8192
hyperbolic, to t = 40          5.0e-5, 4.0e-5     4.6e-5, 2.8e-5       1391 of 5380
three Suns, to t = 30          4.6e-4, 9.4e-5     4.0e-4, 7.5e-5       2603 of 9392
two stars of 50160, to t = 30  3.4e-5, -1.7e-5    3.3e-5, 3.8e-6       877 of 3150
two stars of 19938, to t = 30  7.6e-5, 2.2e-5     4.7e-5, -4.4e-6      682 of 2232
============================== ================== ==================== ====================

With so few predicted steps ``gravevtol`` matters little: with 0, ``5.d-4`` and ``2.d-3`` the largest change of the energy is 3.7e-5 to 4.2e-5 in the parabolic collision, 4.9e-4 to 5.4e-4 in the nearly head-on one and 4.7e-5
to 6.2e-5 with two stars of 19938, and the times are the same within the noise.

The potential energy in ``energy*.sph`` is found by the gravity too.  For a step that predicts it, the row gives the value at its time of the polynomial through the last four calculated ones.  It is less exact than the others: the
largest change of the total energy of a run is that of these rows, not of the particles.

The gain is that of the steps without a tree and without its visit on the GPU.  With the settings for one GPU, on an L40S with 8 threads, the whole parabolic collision takes 6.1 s instead of 8.0 s (-24%) and the run with three
Suns 17.1 s instead of 23.6 s (-28%).  With the tree made by the CPUs and the forces in double precision it is 27.7 s instead of 31.8 s (-13%) and 91.1 s instead of 100 s (-9%).

* The result differs from that of ``k = 1`` from the first predicted step on; it does not depend on the number of threads, and is the same with and without the integration on the device.
* The two values are forgotten when the checkpoint ``restartrad.sph`` is written (every 1000 steps) and when the number of particles changes, so that a run that goes on and one that starts from the
  checkpoint give the same bits.  The step that ends with a checkpoint always finds the gravity, so that what the steps before it have lost is given back.
* It is not used with block steps (``nblock = 1``), in a corotating relaxation (``nrelax`` 2 or more) and without gravity: the value is 1 there, and the log says so.
* At the end ``log0.sph`` counts the steps of each kind and gives the largest error measured.

The momentum and the angular momentum
-------------------------------------

The particles attract each other with forces that are equal, opposite and along the line between the two.  All together they give the system neither a force nor a torque, and its momentum and angular momentum stay the
same.  With a tree a node acts on a leaf in another way than the leaf on the node, and a small net force and torque are left (1e-5 to 1e-4 of the sum of the absolute values).  They move the centre of mass, and in a long run
the angular momentum drifts.

``ngravbal = 1`` (0, the default, leaves it off) takes the two away in every step.  Of all the corrections of the accelerations that do it, the code uses the smallest one, in the sum of the squares weighted with the masses: the
acceleration of a rigid body, :math:`\delta\mathbf{g} = \mathbf{c} + \mathbf{w}\times\mathbf{r}`, with the same :math:`\mathbf{c}` and :math:`\mathbf{w}` for all the particles.  It moves and turns the whole system together, so it does not
press, stretch or shear a star, and the error of the accelerations can only become smaller, because the exact gravity is one of the fields without a net force and torque.  The potential is not changed.
When all the particles are almost on a line (nothing but two stars some hundreds of radii from each other) no such field takes the torque about that line away, and only the net force is.

Largest relative change of the total angular momentum over the whole run, without and with the option, for the defaults (with the tree of the gravity on the GPU) and for the settings for one GPU of :doc:`faster_settings` with the gravity found in every step:

============================== ============== ============== ================ ==============
run                            defaults       with ngravbal  for one GPU      with ngravbal
============================== ============== ============== ================ ==============
parabolic, to t = 30           8.1e-5         5.9e-6         2.9e-4           5.0e-6
nearly head on, to t = 45      2.0e-4         2.8e-5         3.2e-4           2.4e-5
hyperbolic, to t = 40          1.1e-4         3.5e-6         3.0e-4           4.4e-6
three Suns, to t = 30          4.1e-3         5.4e-6         3.8e-4           6.8e-6
two stars of 19938, to t = 30  7.5e-5         3.7e-5         6.5e-4           2.3e-5
============================== ============== ============== ================ ==============

The energy is conserved as without the option, and the sums over the particles take 1% of a step at most.  The result does not depend on the number of threads, nor on where the step is integrated.  The option needs a tree
(``ngravtree`` 1 or 2; the direct sum has nothing to take away), one process and shared steps, and it is not used in the relaxation of a star with a core particle that is held in its place (``nrelax = 1``); there the code turns it off
and ``log0.sph`` says so.

Letting the code choose
-----------------------

``ngravtree = -1`` chooses the solver once, when the number of particles N is known, as the fastest one, and writes the choice in the log of rank 0, for example::

   gravity: ngravtree=-1 (auto): N=499770 >= 9966 (the limit measured with ngpusph=-1 and 63 threads per rank) and a GPU -> ngravtree=2 (tree walked on the GPU)

The rule is:

* no GPU (the CPU build, or no GPU on the node): the tree on the CPUs (1);
* no gravity (``ngr = 0``), no self-gravity or an invalid tree setting: the direct sum, with the reason in the log, rather than a stop;
* a GPU that cannot walk the tree (the Metal build), or ``nleafgrav`` above 32: the direct sum;
* a GPU and ``ngravtreeauto`` written (0 or more): the direct sum below ``ngravtreeauto`` particles and the tree walked on the GPU (2) from it up, whatever the SPH;
* a GPU and ``ngravtreeauto = -1`` (the default): the tree walked on the GPU (2) from the number of particles at which it is faster than the direct sum, and the direct
  sum below it.  The limit depends on where the SPH is done (:doc:`gpu_sph`), because the CPUs and the GPU share the step:

  ================================================== ======================================
  the SPH                                            the tree from N =
  ================================================== ======================================
  ``ngpusph = -1`` as well, or 3 or 7                9966
  ``ngpusph = 1``                                    25000
  ``ngpusph = 0`` (or forced to 0)                   75000 with 48 threads or more per rank, 450000 with fewer
  ================================================== ======================================

  With ``ngpusph = -1`` as well the two are chosen together, as the fastest pair: the tree on the GPU with the SPH on the GPU (``ngpusph = 7``) wins from 9966 particles on, with
  7 to 63 threads per rank, by 5% to 16% at 9966 particles, 12% to 58% at 99954 and 2.9 to 4.7 times at 499860 (the best direct sum against the tree with the SPH on the GPU).  With two GPUs (two ranks, or one rank with ``ngpuperrank = 2``) the tree
  wins from about 15000 particles with the SPH on the GPU (10% at 19938, 2 ranks of 8 threads) and from 450000 with ``ngpusph`` 0 or 1; with three or more GPUs (ranks times ``ngpuperrank``) the tree wins from 9966 particles with one rank and
  from 99954 with several ranks, with every ``ngpusph`` (each rank builds the whole tree, which is why it wins later with several ranks); with ``ngpuperrank = 0`` (not measured) the limit stays 299000.  Below 9966 particles, the smallest star measured, the choice stays what it was in the earlier versions: the direct sum.

The limits come from the step times of the direct sum and of the tree on a GPU, with ``ngpusph`` 0, 1 and 7, for relaxed Suns of 9966 to 499860 particles, 7, 16, 32 and 63 threads
per rank, one rank and one GPU, measured on two kinds of node: a Threadripper 7980X with a RTX 4070 Ti SUPER, and an EPYC 9335 with a RTX PRO 6000; the limits
of the SPH with the direct sum were then moved after a check on a third node, a Xeon 8480C with a H100 (see :doc:`gpu_sph`).  The limits of the tree above do not depend on how
fast the GPU is; the limits of the SPH with the direct sum on one GPU, with 32 threads or more, do, through the class of the GPU (mid or strong, from its number of multiprocessors, ``ngpuclass``: see :doc:`gpu_sph`),
because the nodes do not agree (with 32 threads and 100000 particles the direct sum and the CPUs for the SPH win on the first, the GPU for the SPH on the second and the third).  Each limit is
the number that gives the smallest loss in the worst cell of the machines it was measured on, and the number of multiprocessors is only a coarse hint of the speed of a GPU.  On other hardware another value may be better:
write ``ngravtreeauto`` then (and ``ngpuclass``, or ``ngpusph``, for the SPH), or measure the pairs of ``ngravtree`` and ``ngpusph`` on your machine and your input with
:doc:`autotune`, which says which values to write.

With three or more GPUs the limits come from relaxed Suns of 9966 to 499860 particles and the collision of two Suns (199908 particles) at four moments, with 7 to 63 threads per rank, on 4 H100 (a node with two
Xeon 8480C: one rank with ``ngpuperrank = 4``, 4 ranks with a GPU each, 2 ranks with two) and on 8 RTX PRO 6000 (a node with an EPYC 9335: one rank with ``ngpuperrank = 8``, 8 ranks with one GPU each, 4 ranks with two, 2 ranks
with four), mean step of the window, one repetition (three in some cells).  With one rank and 63 threads the tree with ``ngpusph = 7`` takes 6.34 ms at 99954 particles on 4 H100 against 11.25 for the direct sum with 7
(and 11.41 with 1, the choice of the earlier versions), and 17.34 against 53.57 at 499860 (8 RTX PRO 6000: 16.91 against 27.06).  With 4 ranks of 15 threads the direct sum is ahead at 30090 particles (3.22 ms against 3.51 for the tree) and the tree from
99954 (8.72 against 9.11), and with 8 ranks of 7 threads the direct sum is ahead up to 199908 (12.86 against 14.01), because every rank builds the whole tree.  The limits are numbers of measured stars, not interpolated: 9966 and 99954.
Cells where the choice of the new limits still takes more than 10% longer than the fastest pair the mode leaves free (4 or 8 GPUs, one repetition unless said): one rank, 16 threads, 4 GPUs, 9966 particles, the tree with 7
takes 4.25 ms against 3.54 for the direct sum with 7 (three repetitions); 8 GPUs, 32 or 63 threads, 9966 particles, the SPH on the CPUs is faster (the tree with ``ngpusph = 0``: 2.46 and 2.71 ms against 3.27 and 3.99 with 7), and at 30090
particles with 63 threads ``ngpusph = 1`` is faster (the tree: 3.90 ms against 4.33 with 7); 8 ranks of 7 threads, 99954 particles, the direct sum takes 5.96 ms against 7.29 for the tree (three repetitions); 2 ranks of 2 GPUs with 31 threads,
30090 particles, the tree takes 3.23 ms against 3.61 for the direct sum, and at 99954 the direct sum takes 10.29 ms with 1 against 11.89 with 7.  With three GPUs, or with ``ngpuperrank = 0``, nothing was measured: three GPUs take the numbers
of the measured ones.

The choice depends on nothing but N, the threads per rank, the ranks, the GPUs and the options, never on a time measured during the run, so a run and its restart choose the same, and the
results are bit for bit those of the value chosen, set by hand.  The part of the SPH done on the GPUs is chosen the same way by ``ngpusph = -1`` from the gravity chosen here and the
threads per rank (see :doc:`gpu_sph`).  ``ngravoverlap = -1`` (the default) then takes the value that suits the choice, 1 for the tree on the GPU.  With several MPI processes the rule is the
same, but the tree is built by each of them, so one process is advised.  The default stays ``ngravtree = 0``, which keeps the results of earlier versions.
