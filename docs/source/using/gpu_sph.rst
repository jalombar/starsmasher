SPH on the GPUs
===============

The parameter ``ngpusph`` in ``sph.input`` determines which parts of the SPH
calculation are done on the GPUs.  It requires a CUDA build.

.. list-table::
   :header-rows: 1
   :widths: 12 88

   * - ``ngpusph``
     - Done on the GPUs
   * - 0
     - Nothing.  This is the default.
   * - 1
     - The smoothing lengths, the densities and the other sums over neighbors in
       ``rho_and_h``, and the neighbor lists.
   * - 3
     - The above and the pair forces.
   * - 7
     - The above, with the candidate neighbors kept on the GPU from one step to the
       next (Verlet lists).
   * - -1
     - The code chooses 0, 1 or 7 at the start of the run.

The time integration is done on the CPUs, and so is the pressure, except as described
below.  Gravity is controlled separately by ``ngravtree`` (see :doc:`gravity`).

For a given number of MPI ranks, ``ngpusph = 1`` gives results identical to those of
``ngpusph = 0``, down to the last bit, regardless of the number of threads and GPUs.
The pair forces calculated on the GPUs differ from those of the CPUs at the level of
roundoff, so runs with ``ngpusph = 3`` or 7 are not bit-for-bit the same as a CPU run.
The values 3 and 7 give the same results as each other.

The automatic choice
--------------------

With ``ngpusph = -1`` the choice is based only on the build, the input parameters, the
number of particles and the available hardware.  Because no timing is involved, a run
and its restart make the same choice on the same hardware.  The choice and the reason
for it are written to ``log0.sph``.  The rules are applied in this order:

* If the GPUs cannot be used for the smoothing lengths, we use 0.  This is the case for a
  build without CUDA, a node without a GPU, a build in which the CPU code fuses
  multiplications and additions (``MARCH``), a periodic box, or ``dynhco`` greater than 0.
* If ``nav = 4`` or ``nintvar = 3``, we use 1, because the pair forces of these options
  are available only on the CPUs.
* If gravity is a direct sum and there is more than one rank, or ``ngpuperrank`` is not 1,
  we use 1.
* If gravity is a direct sum on one GPU, the choice depends on the number of threads per
  rank, because the gravity kernels keep the GPU busy while the CPUs could be doing the
  SPH.  We use 7 with at most 8 threads and 0 with 32 or more.  In between, we use 7 for
  fewer than 300000 particles and 0 otherwise.
* If gravity is done with a tree, or if there is no gravity, we use 7.

These rules do not account for the speed of a particular GPU, so another value can be
faster on your machine.  The script described in :doc:`autotune` times the options for
your own run.

When the CPUs do the work
-------------------------

The GPUs solve for the smoothing lengths only if all of the following hold.  Otherwise
the CPUs do so, and the reason is written to ``log0.sph``.

* The executable is a CUDA build whose CPU code does not fuse multiplications and
  additions.  Fused operations round differently, so the CPU and GPU results would no
  longer be identical.
* The box is not periodic.
* ``dynhco`` is 0.
* The time steps are shared (``nblock = 0``).
* It is not the first step of the run.
* The process has a GPU, and the neighbor lists fit in memory.

The conditions for the pair forces are the same, except that the GPUs can calculate them
in the first step and with block time steps, but not with the Riemann solver
(``nav = 4``) or with ``nintvar = 3``.  If CUDA reports an error, the run continues on
the CPUs.  The exception is an error in the pair forces after the GPU has already begun the
next step: the neighbor lists are then lost, and the run stops.  It can be restarted from the
last checkpoint.

It is best to use one MPI rank for each GPU, with several threads per rank.  A rank
without a GPU does its part of the SPH on the CPUs, and the other ranks wait for it at
every step.  When this happens, the code says so at the start of the run, both on the
screen and in ``log0.sph``.

With ``ngpusph = 1``, a direct sum for gravity on one GPU and ``ngravoverlap = 1``, the
gravity and the smoothing lengths compete for the same GPU.  This combination can
therefore be slower than ``ngpusph = 0`` when there are many particles.

Smoothing lengths and neighbor lists
------------------------------------

The GPU builds a tree of boxes that contains all of the particles, and it uses this tree
to find the candidate neighbors of each particle.  The candidates are first selected in
single precision with a safety margin, and then tested in double precision.  The
smoothing length is solved for with the same root finder as on the CPUs, and the sums
are done in the same order and with the same operations.  This is why the results are
identical.

Most particles need only a few evaluations of the sums to converge, although particles
that have just been shocked can need many more.  When only a few particles in a group of
32 threads have not converged, the whole group works on them together.

With several GPUs per rank (``ngpuperrank``), the particles of the rank are divided among
the GPUs.

The maximum number of candidates
--------------------------------

The GPU has room for 416 candidate neighbors per particle.  The candidates are the
particles within a radius slightly larger than :math:`2h`, so there are somewhat more of
them than there are neighbors.  A particle with more than 416 is done by 32 threads of the
GPU together, which have room for 2048 candidates.  If it has even more, or if its neighbors
do not fit in the lists, it is done by the CPUs.  The results are the same either way, but
the run slows down if particles are left to the CPUs, as can happen for material ejected in a
collision that has thousands of neighbors.  The number of such particles is written to
``log0.sph`` at the end of the run.

The limit of 416 is sufficient for ``nnopt`` up to about 80 with ``gflag = 2``, which
gives about three neighbors for each unit of ``nnopt``, and for larger values with the
default ``gflag = 1``.  It can be changed when the code is built, to any multiple of 32
up to 512::

   make gpu SPHCAP=512

The lists use 4 bytes per candidate for each particle of the rank, and the Verlet lists
use the same amount again.  A rank with one million particles therefore needs 3.3 GB for
its lists with ``ngpusph = 7``, in addition to the memory for the forces.  If a GPU has
too many particles for its lists (more than about 5 million), the CPUs do the work.

On the CPU side, the neighbor lists of a rank have room for ``NNMAX`` times ``NMAX``
entries.  If they run out of room, use more ranks or build with a larger ``NNMAX``.

Pair forces
-----------

With ``ngpusph = 3`` or 7 the GPUs calculate the hydrodynamic accelerations, ``du/dt``,
the divergence and curl of the velocity, and the quantity ``uijmax`` used in the time
step.  They do so for the same particles as the CPUs would, which with block time steps
are the active particles and those that must be updated along with them.

Each thread calculates the pair terms of one particle in double precision.  The terms are
then sorted by the particle on which they act, and added in the same order as on the
CPUs.  The order never depends on the timing of the threads, so a run gives the same
results every time.  Momentum and angular momentum are conserved as well as on the CPUs,
because the two particles of a pair still receive equal and opposite terms.

The one difference from the CPUs is in the artificial viscosity, where the CPU code obtains
a square root with a power function that rounds some results differently.  The resulting accelerations differ by a relative amount
of order :math:`10^{-16}`, and this difference grows as a run proceeds, as it does for any
change at the level of roundoff.

If a rank uses several GPUs, the sums are grouped differently than with one GPU, and the
results again differ at the level of roundoff.

Verlet lists
------------

Finding the candidates is the most expensive part of solving for the smoothing lengths.
With ``ngpusph = 7`` we therefore search a radius that is larger by a fraction
``ngpusphskin`` (0.3 by default), and keep the candidates on the GPU for later steps.  A
list remains valid as long as the particles have not moved too far, which is checked at
every step.  A particle whose list is no longer valid is searched for again, and once
more than 2% of the lists are invalid, all of them are rebuilt.  The value of
``ngpusphskin`` affects the speed and the memory, but not the results.

Verlet lists are used only when the rank has one GPU.  With several GPUs per rank,
``ngpusph = 7`` runs without them.

Advancing the particles on the GPU
----------------------------------

At the end of a step the CPUs update the positions and velocities, and the GPU would
normally wait for them.  When possible, the GPU instead makes its own copy of this update
and begins to solve for the smoothing lengths of the next step.  The CPU arrays remain the
reference: the code compares a checksum of the two updates, and if they are not identical
the GPU result is discarded and the step proceeds as usual.  The results are therefore the
same with and without this option.  If nothing needs the particles between two steps (no
snapshot and no checkpoint, for example), the CPUs do not repeat the update, and take the
positions, the velocities and the internal energies from the GPU.

The GPU advances the particles only if all of the following hold:

* ``ngpusph`` is 3 or 7, and there is one rank with one GPU.
* Gravity is done with the tree on the GPU (``ngravtree = 2``), or there is no gravity.
* The time steps are shared (``nblock = 0``), ``nrelax`` is 0 or 1, and ``nintvar = 2``.
* The box is not periodic, and there is no radiative cooling.

The pressure
------------

The pair forces need the pressure of every particle.  With ``ngpusph = 7``, one rank and one
GPU, the GPU calculates it instead of waiting for the CPUs, if the time steps are shared
(``nblock = 0``), ``neos = 1`` and ``nintvar = 2``.  The results are identical to those of
the CPUs.  For a few particles the GPU cannot be sure of the last bit of the temperature, and
it leaves those to the CPUs.

Single precision
----------------

Most GPUs are much slower in double precision than in single precision.  ``ngpusphprec``
determines which sums over neighbors are done in single precision:

* With ``ngpusphprec = 1`` the pair forces and the divergence and curl of the velocity are
  calculated in single precision.
* With ``ngpusphprec = 2`` the smoothing lengths and the densities are calculated in single
  precision as well.

Each position is stored as the sum of two single-precision numbers, so that the separation of
two particles is accurate wherever they are.  The time integration, the pressure and the
energies remain in double precision.  The accelerations differ from those of the default by a
relative amount of order :math:`10^{-6}`.  The results are still the same every time, with any
number of threads.

The GPU finds the temperature of the gas with fewer operations, and the CPUs then do the same.
The last digits therefore change in a run without a GPU as well.

This option is never chosen automatically.  The tolerances that it is tested against are those
of the test ``gpu_mixed`` (see :doc:`../test_suite`).  If the neighbor lists do not fit in the
memory set aside for them, the smoothing lengths are solved for again with more memory, and a
message is written to the standard error.

Keeping the particles on the GPU
--------------------------------

If the sums over neighbors are in single precision (``ngpusphprec`` of 1 or 2) and the GPU
builds the gravity tree (``ngravdevtree = 1``, see :doc:`gravity`), nothing on the CPUs needs
the particles at most steps.  They then stay on the GPU, which sends only the quantities that
are written to ``log0.sph`` and ``energy0.sph`` and the limits on the time step.  The number of
threads hardly matters in such a run.

The CPUs receive the particles when they are needed: for a snapshot or a checkpoint, at the
end of the run, and when a particle must be done by the CPUs.  This also requires:

* that the GPU advances the particles (see above), with ``ngpusph = 7``;
* ``neos = 1``, and no point particles;
* ``cn2``, ``cn4`` and ``reat`` left at their defaults.

The snapshots are identical to those of a run in which the particles return to the CPUs at
every step.  In ``energy0.sph`` the last digit of a sum can differ.

Waiting threads
---------------

The CPU threads often wait for a GPU for a short time.  The code can run much more slowly
if the threads go to sleep while they wait, so ``OMP_WAIT_POLICY=passive`` should be
avoided.  ``OMP_WAIT_POLICY=active`` keeps them awake, provided that each thread has a
core of its own.

Checks and diagnostics
----------------------

The following parameters in ``sph.input`` compare the GPU results with those of the CPUs.
Both calculations are done, so these runs are slow.

* ``ngpusphcheck = 1`` checks the smoothing lengths, densities, sums and neighbor lists,
  and stops the run at the first value that is not identical.  It cannot be used with
  ``ngpusphprec = 2``.
* ``ngpusphcheck = 2`` checks the pair forces, and writes the size of the differences to
  ``log0.sph`` at each evaluation.  The run continues with the CPU results.
* ``ngpusphcheck = 3`` does both.

The following environment variables are for timing and testing the code.

* ``SPHGPU_PROF=1`` writes the time spent in each part of the GPU work to the standard
  error of every rank, along with whether the Verlet lists were rebuilt.
  ``SPHGPU_PROF=2`` also gives the time of each kernel.
* ``SPHGPU_CHUNK`` is the number of particles that the GPU treats at a time (262144 by
  default).
* ``SPHGPU_NDEV=K`` divides the SPH among K logical GPUs, whatever the number of real
  ones.  It tests the code for several GPUs on a machine with only one.
* ``SPHGPU_FLAGMOD=K`` gives every Kth particle to the CPUs, as if it had too many
  candidates.
* ``SPHGPU_NOMANY=1`` gives all of the particles with too many candidates for one thread to
  the CPUs.  ``SPHGPU_MANYROOM=K`` limits the room for their neighbors to K for each particle.
  ``SPHGPU_MANYCAP=K`` makes the GPU search again, in a radius closer to :math:`2h`, for every
  particle with more than K candidates.
* ``SPHGPU_SLOWDRAIN=1`` and ``SPHGPU_NOEARLY=1`` turn off two of the ways in which the
  copies between the CPU and the GPU overlap with other work.  The results do not change.
* ``SPHGPU_NOINT=1`` keeps the GPU from advancing the particles, and ``SPHGPU_INTCHECK=1``
  compares its update with that of the CPUs at every step.
* ``SPHGPU_NOEOS=1`` keeps the GPU from calculating the pressure.  ``SPHGPU_INTCHECK=1``
  compares the pressure too.
* ``SPHGPU_GRAVFIRST=1`` sends the gravity to the GPU before the pair forces.  Otherwise the
  forces go first if the GPU calculates the pressure, and the CPUs finish the gravity tree
  in the meantime.
* ``SPHGPU_TREESPLIT=0`` keeps the CPUs from interrupting the construction of the gravity tree
  to send the pair forces to the GPU, and ``SPHGPU_TREESPLIT=1`` makes them do so at every
  step.
* ``SPHGPU_NOAHEAD=1`` keeps the GPU from starting the pair forces as soon as it has the
  smoothing lengths.  ``SPHGPU_NODTDEV=1`` makes it wait for the time step of the CPUs before
  it advances the particles, and ``SPHGPU_DTWRONG=K`` makes every Kth time step of the GPU
  wrong in the last bit, to test that it is then discarded.
* ``SPHGPU_FASTDP=0`` and ``1`` select the method that is used on GPUs with slow or fast
  double precision, whatever the GPU is.
* ``SPHGPU_NOTREESRC=1`` makes the CPUs prepare the particles for the gravity tree, even if the
  GPU already has them.
* ``SPHGPU_NODIRECT=1`` keeps the GPU from writing its results directly into the arrays of the
  CPU code.  The CPU threads then copy them into place.  ``SPHGPU_NOSORTAHEAD=1`` makes the GPU
  wait for the CPUs before it sorts the pair terms.
* ``SPHGPU_NOSTATE=1`` makes the CPUs advance the particles at every step.  Otherwise, if the
  GPU has already advanced them and nothing else needs them, the CPUs take the result of the
  GPU.
* ``SPHGPU_NOGRAVAHEAD=1`` keeps the GPU from building and walking the gravity tree as soon as
  it has the smoothing lengths.  ``STARSMASHER_TREE_NODES``, ``STARSMASHER_TREE_POOL`` and
  ``STARSMASHER_TREE_STACK`` limit the memory for the tree, to test what happens when it is
  not sufficient.
* With ``ngpusphprec = 2``, ``SPHGPU_NOROOM=K`` makes the Kth solution for the smoothing lengths
  run out of memory for the neighbor lists.  ``SPHGPU_NOOWNEARLY=1`` calculates the divergence
  and curl of the velocity after the smoothing lengths instead of along with them, and
  ``SPHGPU_NOFORM=1`` takes the kernel from its tables instead of from its formula.
* ``SPHGPU_NOKEEP=1`` returns the particles to the CPUs at every step.  ``SPHGPU_KEEPCHECK=1``
  fills the arrays that the CPUs should not be reading with NaN, and ``SPHGPU_KEEPCHECK=2``
  compares the sums of the GPU with those of the CPUs.
* ``SPHGPU_NORATE=1`` returns the particles to the CPUs at every step if ``ngravevery`` is above
  1.  ``SPHGPU_NOSTART=1`` and ``SPHGPU_NOENDONE=1`` use several kernels instead of one at the
  start and at the end of a step.
* ``SPHGPU_ERROR=K`` makes the Kth calculation of the pair forces end with an error, or the Kth
  solution for the smoothing lengths if K is negative.  ``SPHGPU_LATEERROR=K`` does so after the
  GPU has begun the next step.
* ``SPHGPU_FECHECK=1`` stops the run if the velocities and internal energies sent early to
  the GPU are not those that the forces need.
