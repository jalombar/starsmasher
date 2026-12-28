SPH on the GPUs
===============

``ngpusph`` in ``sph.input`` puts parts of the SPH on the GPUs.  Its value is a bit mask: 0 (the code as it was, which is the default), 1, 3 or 7;
-1 chooses one of 0, 1 and 7 from the configuration (below).  The SPH on the GPUs is off unless it is asked for; with a CUDA build
``ngpusph = -1``, together with ``ngravtree = -1``, is the value recommended for speed.  Bit 1 (``ngpusph = 1``) solves the smoothing lengths on the GPU and makes the
densities, the other sums over the neighbours (``omega``, ``0mega``, ``psi`` and ``wn`` of the code) and
the neighbour lists there; everything else of the step (the pair forces, the pressure, the integrator)
stays where it was.  Bit 2 (``ngpusph = 3``, always together with bit 1) also makes the pair sums of the
forces on the GPU (below).  Bit 4 (``ngpusph = 7``) keeps the candidate lists of the
smoothing-length search between steps (Verlet lists, below).

With ``ngpusph = 1`` the results are the same bits as with ``ngpusph = 0`` (for the same number of MPI ranks, and for any number of threads and GPUs).
With ``ngpusph = 3`` and ``7`` the pair sums of the forces are made on the GPU and the results are not the bits of the CPUs: they differ at the
level of the rounding of the forces (see the paragraph on the forces below), and ``ngpusph = 7`` gives the bits of ``ngpusph = 3``.

The kernel does the arithmetic of ``rho_and_h`` one operation at a time in double precision, without fused
multiply-add, in the same order (the sums run over the neighbours in the order of their index), with the
same tables of the kernel and the same steps of the root finder: the same sequence of trial smoothing lengths
and the same final sums.  A neighbour list is every particle at a squared distance below :math:`4h^2`,
in the order of the index, which is what the CPU makes.

How it works
------------

For each call the GPU makes a tree of boxes over all the particles (in the order of a Hilbert curve, leaves of 8 particles).
The 32 threads of a warp, whose particles are neighbours, walk it together: a box is opened if one of them needs it, and each thread tests the points in single precision with a margin
(it can only let too many pass), puts those that pass in the order of the index (a merge sort in the thread) and
then tests them in double precision, in that order, so that the candidates are in the order of the index.  A rank with several GPUs (``ngpuperrank``) divides its particles among them in fixed parts.  The
particles are done in chunks and the results of a chunk are copied to the CPU while the next one is computed.

The smoothing length of a particle is found by a root finder that evaluates a sum over the candidates (a function of the trial length) once for each trial.  Most
particles need two evaluations; the few that a shock has heated need tens or hundreds, one after the other, and a warp is as slow as its slowest thread.  At the collision
of two stars the few threads that make more than 8 evaluations (one in 200) took a third to a half of the time of the kernel on a GPU with slow double precision (the RTX cards, the L40S).  A thread therefore makes its first three
evaluations by itself, and when at most three threads of its warp are not done the 32 threads of the warp make the evaluations of each of them together: every thread has some of the candidates,
the terms of the sum are made at once and added in the order of the index, so the sums and the results are the same bits.  On an L40S the kernel takes 28 to 65% less time on dumps of the code (29% at the 500000-particle star, 55% at the pericentre of the collision), on an H100 9 to 49% less (33% at the pericentre).

A particle with more than 128 candidates (one heated by the shock, with a large smoothing length, beside a dense region: some tens of them in a step while two stars collide) has 32 threads for itself: they make the terms of
its sums at once and add them in the order of the index, so the bits are those of the CPU.  There is room for 2048 candidates (4096 in single precision, where a particle with more of them has a kernel of its own: see below).
The candidates are the particles within the search radius and a margin of 4%; when they are too many for the room the search is made again with a margin of 0.2%, which leaves out the most distant ones (a particle
thrown out beside a dense star can have 1700 neighbours and more than 4096 candidates).

A particle that needs more than that is left to the CPU, which solves it with the code that always did
it; the CPU tree is then made, for those particles only.  With one rank the CPUs make that tree while the GPU solves the other
particles, if the step before left some to them (the tree is the one they would make afterwards from the same positions).  When those particles are at most 128 (one rank, shared steps, no periodic box,
``hgroup`` above 0) no tree is made: their candidates are found by reading the positions of all the particles, for the particles of the step before while the GPU solves, since they are nearly the same ones, and
for the others after it.  They come in the order of the index, as from the groups of the CPU solve, so the sums have the same bits.  This made the step 16 to 17% shorter near the pericentre of the collision of two Suns when
every particle with more than 128 candidates was left to the CPUs; now none is left there.  With several devices for the rank (``ngpuperrank``) the
neighbour lists stay on the devices in such a step too: the forces take the smoothing length, the sums and the list that the CPU made of
each of those particles to the device that owns it, so that the pair sums of a step with such particles are divided among the devices and added
in the same way as in a step without them.  A run with several devices therefore gives the same bits whichever steps have such particles
(``SPHGPU_FLAGMOD`` below changes nothing); with one device nothing changed.  The last digits of a run with several devices and such steps are not those of the
versions before this change: the sums are added in another grouping, so that they differ at the level of the rounding and the difference
grows as the run goes on.  In 200 steps of the collision of two Suns at 2 or 4 devices the dump of the new version differs from the old one by 1e-10 to 6e-9
(largest, positions) and 1e-6 to 1e-5 (largest, velocities), 3e-10 to 1e-9 in the median of the positions at the epoch with the most such steps,
and one or two of the 200 rows of ``energy0.sph`` change in the seventh digit.  Runs without such steps (no particle with more than 128 candidates:
the models of the tests, the stars at rest) and runs with one device have the bits of the old version.

When the CPU does the step
--------------------------

The criteria are fixed by the build and the input, never by how long something takes.  The CPU does the
whole step, and ``log0.sph`` says why (once, and again when the reason changes), in these cases: the build has
no GPU code (``make cpu``, the Metal build); the CPU code of the build fuses multiplications and additions
(``MARCH``, or aarch64), whose bits are not the GPU's; a periodic box; ``dynhco`` above 0; block time steps
(``nblock = 1``); a process without a GPU of its own; the first step of a run; the lists do not fit in ``list``; an error of CUDA
(the run goes on on the CPUs).  For the forces (bit 2) the reasons are the same, except that block steps and the first step
are done on the GPU, and that ``nav = 4`` (the Riemann solver) and ``nintvar = 3`` are left to the CPUs.

With the direct sum of the gravity on one GPU and ``ngravoverlap = 1`` the kernels of the gravity occupy the GPU while the smoothing
lengths are solved, which the CPUs would do meanwhile at no cost: ``ngpusph = 1`` is then slower for many particles (106 ms against
87 ms per step at 500000 particles) and faster for few (a 100000-particle star on one thread: 141 ms against 328 ms).  ``ngpusph``
is a choice, and it is made as asked.

The automatic choice (``ngpusph = -1``)
---------------------------------------

``ngpusph = -1`` chooses 0, 1 or 7 once, at the start of the run (and of every restart), from the configuration alone and never from a time measured, and writes
the choice and the reason to ``log0.sph`` (as ``ngravtree = -1`` does), as the fastest.  The rules come from measurements of the step time with ``ngpusph`` 0, 1 and 7 for
the direct sum on a GPU, the tree on a GPU and the tree on the CPUs (1, 4, 16 and 63 threads, 100000 and 500000 particles, 4 and 8 ranks and 8 GPUs;
for three or more GPUs, relaxed Suns of 9966 to 499860 particles and the collision of two Suns, 7 to 63 threads per rank, on 4 H100 and on 8 RTX PRO 6000, in the layouts of :doc:`gravity`;
relaxed Suns of 9966 to 499860 particles, 7, 16, 32 and 63 threads per rank, one rank and one GPU, on a Threadripper 7980X with a RTX 4070 Ti SUPER and on
an EPYC 9335 with a RTX PRO 6000; and, as a check, on a third node, a Xeon 8480C with a H100: 19938 to 499860 particles, 16, 32, 48 and 63 threads, mean step).  A choice is taken as the fastest if it is the fastest of the cells measured or lies within the noise of the measurement (the spread of the repetitions).

* No GPU code (CPU build, no GPU on the node), a build whose CPU code fuses multiplications and additions (``MARCH``), a periodic box, ``dynhco`` above 0: 0.
* ``nav = 4`` or ``nintvar = 3`` (their forces stay on the CPUs): 1.
* The tree walked on the GPU, the tree on the CPUs, or no gravity: 7 (tree on the GPU, 63 threads, 500000 particles: 24.5 ms against 37 with 0; 1 thread: 124
  against 1457; tree on the CPUs, 63 threads: 60 against 75).
* The direct sum on two GPUs (two ranks, or one rank with ``ngpuperrank = 2``): 7 below 450000 particles (the collision of two Suns, 199908 particles, 2 ranks of 8 threads:
  17.9 ms a step with 7, 26.1 with 1, 53.6 with 0) and 1 from there (500000 particles, one rank of 16 threads: 56.8 ms with 1, 62.9 with 7, 110.7 with 0).
* The direct sum on three or more GPUs (ranks times ``ngpuperrank``): 7 whatever the number of particles (4 H100, one rank of 63 threads: 3.77 ms a step with 7 against 4.92 with 1 at 9966 particles, 4.02 against 5.24 at 30090;
  at 499860 particles 1 is ahead by 2% with 63 threads and by 5% with 32; 8 RTX PRO 6000, 16 threads, 499860 particles: 30.34 ms with 7 against 52.01 with 1).  With ``ngpuperrank = 0`` (all the devices of the node divided among the processes),
  not measured: 1.
* The direct sum on one GPU, which the kernels of the gravity keep busy, depends on the threads per rank and on the particles, and with 32 threads or more on the class of the GPU: with at most 8 threads 7 (7 threads, 100000 particles: 25 ms against 60 with 0;
  1 thread, 500000 particles: 180 ms against 1425); with 9 to 31 threads 7 below 450000 particles (16 threads, 100000 particles: 24 ms against 30 on the Threadripper, 11 against 24 on the EPYC; 399816 particles: 70.7 ms against 91.3 on the EPYC)
  and 0 from there (499860 particles: 100 ms against 105); with 32 threads or more the limits are in the table below.  Below 9966 particles, the smallest star measured, the choice stays what it was in the earlier versions
  (at most 8 threads 7, 32 or more 0, in between 7).

**The class of the GPU.**  With 32 threads or more the CPUs take the SPH from the GPU earlier when the GPU is not a strong one, so the limits of the direct sum on one GPU depend on its class.  The class is read from the GPU: the number of multiprocessors
it says it has (``multiProcessorCount`` of CUDA; the smallest of the GPUs the process sees; rank 0 reads it and its choice is the one of every rank).  Below 100 the class is *mid*, from 100 up, or if the number cannot be
read (the CPU build, the Metal build, an error of CUDA), *strong*.  The number of multiprocessors is a coarse hint of the speed of the GPU: a RTX 4070 Ti SUPER has 66, a H100 132, a RTX PRO 6000 Blackwell 188.
``ngpuclass`` in ``sph.input`` writes the class by hand: 1 mid, 2 strong, -1 (the default) from the GPU; it serves to get the same choice on machines of different kinds, or to try the other class.  Any other value stops the run.
When the class decides the choice, the line of ``log0.sph`` says it and the number read, for example ``SPH on the GPU: ngpusph=-1 (auto): direct sum, 63 threads per rank and N=83000 >= 40000 on one GPU of class mid (66 SMs) -> ngpusph=0``,
or ``(class strong, written in ngpuclass)``.  ``ngpusph`` 7 is chosen below the number of particles of the table and 0 from there:

=================  ===================  ==============
threads per rank   strong class         mid class
=================  ===================  ==============
32 to 47           150000               75000
48 or more         75000                40000
=================  ===================  ==============

The cells that decide (step times, ms; the H100 ones are the mean step, the others the median of the repetitions).  Strong class, 32 to 47 threads: 99954 particles 10.6 with 7 against 14.3 with 0 on the EPYC, 16.1 against 20.1 on the H100;
199908 particles 37.4 with 0 against 42.0 with 7 on the H100; 499860 particles 157.6 against 171.0 on the H100 (0); any limit from 99955 to 199908 loses nothing in these cells.  Strong, 48 threads or more: 50160 particles 5.4 with 7
against 8.0 with 0 on the H100 with 63 threads, 5.35 against 9.2 with 48; 99954 particles 9.6 with 0 against 10.8 with 7 on the EPYC, 15.8 against 15.9 with 63 threads and 16.6 against 15.6 with 48 on the H100: from 50161 to 99954 the worst
cell is the H100 at 48 threads (0 chosen, 6.2% slower than 7), from 99955 on the EPYC loses 12.5%.  Mid class (the Threadripper with the RTX 4070 Ti SUPER, the only machine of this class that was measured), 32 threads: 50160 particles 7.9 with 7
against 9.3 with 0, 99954 particles 17.6 with 0 against 22.8 with 7, 199908 particles 45.8 against 65.6; 63 threads: 30090 particles 4.3 with 7 against 4.6 with 0, 50160 particles 6.8 with 0 against 8.0 with 7, 99954 particles 16.6 against 22.2;
48 threads (the mean of three repetitions): 19938 particles 3.3 with 7 against 3.7 with 0, 50160 particles 7.5 with 0 against 8.2 with 7, 99954 particles 15.9 against 23.0.  The limits of the two classes
are the numbers that lose least in the worst cell of the machines of the class, in the middle of the interval between the last cell where 7 wins and the first where 0 wins.

With ``ngravtree = -1`` as well (the default of ``ngravtreeauto`` is -1) the gravity and the SPH are chosen together, as the fastest pair: the tree walked on the GPU with the SPH on the GPU (7) from 9966 particles
on (see :doc:`gravity`).

The rule does not know how fast your GPU is, and the nodes do not always agree.  To find the fastest pair on your machine, for your input, measure it: :doc:`autotune` runs the
pairs for a few tens of steps and says which values to write.

Where the choice is 3 or 7 the results differ from the CPU's at the rounding level (the forces are formed once on the GPU, the root of the viscosity term differs), as
in the paragraph below; ``ngpusph = 0`` gives back the CPU code of earlier versions.  The measurements are for three kinds of node (a Threadripper with a RTX 4070 Ti SUPER,
an EPYC with RTX PRO 6000 Blackwell GPUs, a Xeon 8480C with a H100, on which the limits of the direct sum on one GPU were checked and moved): one is of the mid class and two of the strong one,
and the number of multiprocessors says only roughly how fast a GPU is against the CPUs of its node, so other hardware may need other rules (``ngpuclass`` to try the other class).

The forces (``ngpusph = 3``)
----------------------------

Bit 2 makes ``div v`` and ``curl v`` (``getderivs``), the accelerations and ``du/dt`` (the pair loop of ``uvdots`` with
Balsara's viscosity) and ``uijmax`` on the GPU, for every particle that takes part in the step: all of them with shared
steps, the active ones and the ones refreshed for them with block steps (``nblock = 1``), the same particles as the CPU.
The pressure, the gravity, the integrator and the sums between the ranks stay where they were.  With one rank the CPUs make, while the
GPUs do the pair sums, the sums of the energy line of the log that do not need the potential (the box, the extremes of the neighbour numbers,
density, u, h and pressure, the internal and kinetic energies); the sum of the potential is made when the gravity is collected.

One thread for each particle forms the terms of its pairs with the operations, tables and order of the CPU
(double precision, no fused multiply-add) and keeps them; the terms are then sorted by the particle they act on and
added to it in the order the CPU adds them (the part from its own list first, then the part from the other particles
chunk by chunk, as ``pairbuf.f90`` does).  There is no atomic operation on floating-point numbers, so a run gives the same
bits every time, with any number of devices.  The results go back to the host while the sums are still being made (the results of the
particles as soon as the pair terms are done, the sums in four slices of the particles as the scatter finishes each of them), and on a
GPU that makes double precision at least an eighth as fast as single (the A100, the H100 and the like, not the GeForce and RTX cards)
the sort by the particle runs beside the kernel of the pair terms, the keys being written by a light kernel before it; none of this
changes a number.  The results are the bits of the CPU, with one exception: the CPU takes
the root of the viscosity term with ``r2**0.5d0``, which the compiler turns into a call to ``pow``, and the GPU with the
exactly rounded ``sqrt``; the two differ in the last bit of some terms, so that where particles approach each other the
accelerations differ from the CPU's at the level of the rounding (about 1e-16 of the particle's), and the bits of a run
with ``ngpusph = 3`` are not those of ``ngpusph = 1``.  Momentum and angular momentum are conserved by the same
pairing of terms as on the CPU, to the rounding of the sums.

Verlet lists (``ngpusph = 7``)
------------------------------

The search of the neighbours is the dearest part of the smoothing-length kernel (the visit of the tree and the sorting of the candidates by index).
With bit 4 the candidates of the first search of each particle, which are every particle within a radius larger by ``ngpusphskin`` (0.3 by default)
than the one asked for, are kept on the GPU from the call that made them.  Later calls read them from there, in the order of the index and with the
squared distances of the CPU, as long as the lists are complete: the radius they cover from the positions of the build, less twice the largest
displacement of a particle since then, must reach the radius the search needs.  A particle whose list does not reach goes to the tree as before, and
when more than 2% of the lists do not reach the next call builds them again.  The criterion is geometric, never a time.  The candidates are the same,
in the same order, and the final filter on the squared distance is the same, so the results are the bits of ``ngpusph = 3``, for any value of
``ngpusphskin``.  It works with one GPU for the rank; with several the search is as without it.  With the forces on the GPU (``ngpusph = 7``, shared steps)
the neighbour lists then stay on the GPU, where the forces read them, and are not copied to the CPU; they are copied only if the CPU needs them (particles it
solves itself, an error of CUDA in the forces, or a time step that uses the smoothed accelerations: ``nrelax`` other than 1 with ``cn2`` or ``cn4`` below
``1d29``, the default is ``1d30``, which makes ``tstep`` sum the accelerations over the lists on the CPU).  A particle whose list would hold more than 128
candidates has none.  ``SPHGPU_PROF=1`` writes whether the lists were built or used, the largest displacement and the number of lists that did not reach.

The host side of a step (one device)
------------------------------------

The step of the collision of two Suns (199908 particles) on an H100 with 63 threads takes 9 to 12 ms, and the GPU was idle for 2.1 to 2.7 ms of it: the CPU makes the arrays the next kernel needs, and the results
of one kernel make their way back before the next can start.  The code now shortens that path, without changing a bit of any result (``tests/run_tests.py gpu_hostpath``):

* With one device and the lists kept on it (``ngpusph = 7``) the copies of the results of the smoothing-length kernel are queued behind the kernels before the CPUs start their own work
  (the tree of the gravity), and a kernel puts the records in the order of the particles first, so that what comes back is what the CPU reads (hp, rho, the number of neighbours and whether the particle was left to the CPU:
  24 bytes for each particle instead of 64) and the CPU stores it in order.  The rest of the records (omega, 0mega, psi, wn and where the lists are) is read only by the pair sums of the CPU, which are not made in such a run; it is
  brought and put in the arrays of the CPU if they are needed (``gpu_sph_getlists``, or forces made from the arrays of the CPU).  ``SPHGPU_SLOWDRAIN=1`` gives the earlier way (a test of the code, with the same bits).
* The velocities and u, which the predictor made, are sent to the device and packed with the positions while it solves the smoothing lengths, and the forces send only the pressure term (in the steps of the integration, with shared steps and ``nrelax`` 0 or 1;
  ``SPHGPU_NOEARLY=1`` gives the earlier way;
  ``SPHGPU_FECHECK=1`` makes the forces compare the arrays of the CPU with what was sent and stop at a difference, a test of the code).
* The positions are copied first and the masses, u, h and div v on a second stream while the box and the sort are made.
* The particles left to the CPU (more than 128 candidates) are listed once, by the threads, and only those are solved on the CPU; the count and the list take one parallel region, and the loop that used to scan all the particles with chunks of 64 is gone.
* The sums that come back from the forces, the results of the gravity of the tree, and the accelerations are copied and added in fewer passes and regions, each addition as it was.

Measured on the H100 of the DGX with 63 threads and one device (mean step, 5 repetitions alternated with the code before the change): the collision of two Suns at its start 9.49 -> 8.34 ms (-12.1%), at t=8 12.01 -> 10.42 (-13.2%),
at the pericentre 11.05 -> 9.57 (-13.3%) and late 11.48 -> 10.18 (-11.3%), the star of 500000 particles 23.04 -> 20.19 (-12.4%) and that of 2 million particles 95.74 -> 91.70 (-4.2%), which has 16 chunks and kept the earlier copies of the results then (see the last of these sections).
The GPU was idle 2.1 to 2.7 ms of a step of the collision, and is now idle 1.2 to 1.7 ms.  Variables of the environment
(not in the code): ``OMP_WAIT_POLICY=active`` or a large ``GOMP_SPINCOUNT`` keep the threads awake during the waits for the GPU and gave 1.4 to 1.7% on the same cells;
``OMP_WAIT_POLICY=passive`` costs 36 to 79%.  (That is for the steps of this section, which go through the CPU.  Where the particles stay on the device, see below, it costs 4% at most.)

The device goes on by itself (one device)
-----------------------------------------

With one rank, one device, shared steps, ``nrelax`` 0 or 1, ``nintvar = 2``, no cooling, no periodic box, the forces on the GPU (``ngpusph`` 3 or 7) and the gravity either off or the tree on the GPU
(``ngravtree = 2``) the device does not wait for the CPU at the end of a step.  Once the forces and the gravity are done it makes, as ``advance`` does, the sum of the accelerations (in a relaxation with ``nrelax = 1`` with the drag of ``relax.f``), the
corrector of the step and the predictor of the next one, and queues the tree of boxes and the kernel of the smoothing lengths of the next step, while the CPU finishes the step (the sums
that come back, ``enout``, ``tstep``, its own corrector and predictor).  The CPU does exactly what it did before: its arrays are the truth (dumps, ``energy0.sph``, the log, the checkpoints).
When it comes to the smoothing lengths of the next step it compares a 64-bit sum of the bits of everything the device used (the positions, the velocities of the predictor, u, the old velocities and u,
h and div v that start the solve, the masses, 14 numbers for each particle, mixed with the index of the particle and added modulo 2^64) with the sum it made of its own data in its predictor loop
(it adds 0.018 ms to the predictor loop at 63 threads); if they are the same it collects the results that are already on their way, otherwise it drops them and does the step as it did.  A wrong guess costs
the time of the device and never a bit, and a data of the CPU that something wrote in between (a jump ahead, the merging of particles, a changed ``tf``) makes the sums differ.  The counters are
in ``log0.sph`` at the end of the run ("integration on the device: steps asked, started, collected, dropped because the sums differed...").

The step dt is the one that makes this go early.  The device makes the limit of every particle (the same expression as ``tstep`` with the functions of CUDA, which are not the ``pow`` of the C library the CPU
uses), finds the smallest, and sends to the CPU the particles within a relative 1e-12 of it (one in all the steps of the collision of two Suns and of the stars, up to 12 at the first steps of the
lattice star; the device and the CPU differ by 6.4e-16 at most, measured on 2.4 million particles), with what the formula needs; the CPU makes the exact limit of those with the routine ``tstep`` uses
(``dtlimit``) and takes the smallest, which is the minimum of ``tstep``, and the device starts on the next step from there, before the sums have come back to the CPU.  ``tstep`` then makes its dt as
always and the run counts, and drops what the device did, if it is not the same (it never was in the tests).  The candidates are used only if ``cn2`` and ``cn4`` are at their default (no smoothed accelerations),
the start-up ramp (``nstartramp = 1``) is not active and no particle has u = 0; otherwise the device goes on after ``tstep``, as soon as the CPU has dt.  The device also sends the particles within a relative 1e-12 of the
smallest value of each of the four limits of ``tstep`` (the ones that the log gives with their particle), and ``tstep`` takes the limits and the step from the exact values of these candidates instead of going through all the particles;
``SPHGPU_INTCHECK=1`` does both and compares.

It changes no bit: every operation is the one of ``advance`` in the same order, in double precision and without fused multiply-add (a CPU build that fuses, ``MARCH``, does not use the SPH on the GPU at all).  ``tests/run_tests.py gpu_integ`` runs it
against ``SPHGPU_NOINT=1`` with the energies and the dumps compared byte for byte.  Environment variables:
``SPHGPU_NOINT=1`` turns it off (the step as it was); ``SPHGPU_INTNODT=1`` turns off only the start from the candidates of dt (the device starts the next step after ``tstep`` has its dt); ``SPHGPU_INTCHECK=1`` (a test of the code) compares, at every step, every array the device holds with the CPU's bit by bit and stops at the first difference, saying which array and
which particle (the run takes about twice as long); ``SPHGPU_INTFAILALLOC=1`` (a test) makes the allocation of its buffers fail, as when the memory of the device is full: it is then off for the rest of the run.  The device needs 84 bytes
more for each particle (a 200000-particle star: 17 MB) and the CPU 36 pinned.  More than one device, more than one rank, block steps, ``nrelax`` 2 or more, a negative ``trelax`` (a drag time that depends on the density), cooling, ``ngravtree`` other than 2 with gravity, a periodic box,
``nintvar`` other than 2, ``ngpusphcheck`` and ``SPHGPU_FECHECK`` leave the step as it was.
After 8 consecutive drops it turns itself off for the rest of the run, so that data of the CPU that change at every step cost nothing.

Measured on the H100 of the DGX with 63 threads and one device (mean step of 5 repetitions alternated with the code before the change, the dumps identical in all of them): the collision of two Suns at its start 7.33 -> 6.37 ms
(-13.1%), in the middle 9.27 -> 8.26 (-10.8%), at the pericentre 8.55 -> 7.80 (-8.8%) and late 9.37 -> 8.22 (-12.2%); the whole collision (6837 steps) 65.2 -> 59.5 s, with the same dump, energies and checkpoint.  The start from
the sums alone (``SPHGPU_INTNODT=1``) gives -4.6, -2.7, -3.3 and -3.3% of those; the start from the candidates of dt is the rest.  The stars of 500000 and 2 million particles (relaxation, ``nrelax = 1``) were outside it at the time:
with the drag made on the device too the one of 500000 goes from 25.8 to 23.3 ms (-10%) on an H100 with 27 threads.  With 16 threads the middle of the collision gains 9.2% and the pericentre 2.8% (the repetitions overlap).  On a card of a node with only 8 cores (an L40S) the CPU is the limit, the device waits for it in the same
places as before, and the mean step changes by -1.2 to +0.4% (the repetitions overlap in all but one window): the gap at the end of the step shrinks from 3.1 to 0.3 ms and the CPU's work after the smoothing lengths grows by as much.

The pressure of the forces on the device (one device)
-----------------------------------------------------

The pair sums of the forces need :math:`p/\rho^2` of every particle, and the device waited while the CPUs found it from the density and u.  With ``ngpusph = 7``, one rank, one device, shared steps, the ideal gas with radiation
(``neos = 1``) and u as the variable (``nintvar = 2``) the device, which holds both, makes it by itself with the formulas of the CPU.  The pressures and the temperatures are copied to the CPUs, which need them for what they write, while the
device does the forces.

The bits are those of the CPU.  The only operation that CUDA does not give with the bits of the C library is the power 0.25 that starts the iteration for the temperature.  ``sqrt(sqrt())`` is within one unit in the last
place of it, so the device iterates from that and from the two numbers next to it: where the three end at the same temperature, so does the CPU, whatever its library gives.  The particles for which they do not (one or two in a
step of the collision) are listed, and the CPUs make their pressure for the device.  ``SPHGPU_INTCHECK=1`` compares the pressures of the device with those of the CPU at every step and stops at a difference;
``SPHGPU_NOEOS=1`` turns this off.

The step of the collision of two Suns (199908 particles) at the pericentre goes from 15.5 to 14.2 ms (-8%) on an L40S with 8 threads, the
star of 499860 particles from 32.2 to 28.7 ms (-11%).  On an H100 with 8 threads this alone makes the step longer
(18.0 and 19.9 ms at the pericentre): it pays with the two sections that follow.

The forces before the gravity (one device)
------------------------------------------

With the tree of the gravity on the GPU (``ngravtree = 2`` with ``ngravoverlap = 1``) the CPUs make the tree while the device solves the smoothing lengths.  With few threads the device finished first and waited for the tree, its moments
and the buffers of the visit.  When the pressure is made on the device the forces need nothing from the CPUs: these make only the structure of the tree while the device solves, then queue the forces, and finish
the tree and queue its visit while the device does the pair sums.  The sums of ``enout`` that do not need the gravity are made when the device no longer waits for anything.  No bit changes; ``SPHGPU_GRAVFIRST=1`` gives back the order
gravity, forces.  On an H100 with 8 threads the
pericentre of the collision goes from 19.9 to 17.7 ms (-11%) and the star of 499860 particles from 42.4 to 39.2 ms (-8%); on an L40S with 8 threads the step does not get shorter
by this alone (14.2 and 14.5 ms at the pericentre), but the next section and the tree that gives way to the forces (:doc:`gravity`) need it.

The CPUs take the pressure, the temperature and the limits of the step from the device: the pericentre of the collision goes from 14.5 to 13.4 ms (-8%) (L40S, 8 threads) and
from 17.7 to 14.6 ms (-17%) (H100, 8 threads), the star of 499860 particles from 29.6 to 26.1 ms (-12%) and from 39.2 to 33.7 ms (-14%).
The three changes together (the pressure on the device, the forces first, the limits): from 15.5 to 13.4 ms (-14%) and
from 18.0 to 14.6 ms (-19%) at the pericentre, from 32.2 to 26.1 ms (-19%) and from 39.1 to 33.7 ms (-14%) for the star.

The forces queued behind the smoothing lengths (one device)
-----------------------------------------------------------

When the device goes on by itself with the next step (see above) it has all that the pair sums of the forces need as soon as its smoothing lengths are done: the lists, the velocities, u, and the pressure that it makes.  The CPUs
came to queue them 1 to 2 ms later (L40S, 8 threads), and the device waited.  Now the pressure, the counts of the entries and the pair kernel are queued together with the smoothing lengths, before these are solved.
The particles that the CPUs have to solve, and those whose pressure they have to make, are left out: a number of entries (255, or more if a particle that the CPUs solved in the step before had nearly as many neighbours) is set aside for each at its place in the order, and when the CPUs have given what was missing a second kernel makes them
beside the first.  The entries set aside and not used get no key, so the sums on the neighbours have the same terms in the same order.  If the parameters of the forces are not those of the step before, or the lists do not fit in the
buffers, what was queued is not used and the forces are made as before (and the buffers are made larger for the steps that follow).  ``SPHGPU_NOAHEAD=1`` turns this off.

The device also goes on with the step dt before the CPUs have seen the candidates of it: it makes dt from them with the formula of ``tstep`` (the root in place of the power 0.25 of the C library) and starts the next step.  The CPUs make
the exact dt of the same candidates a moment later, as they did; if its bits are others, what the device did is dropped and the step starts from the arrays of the CPUs, and the next time the device waits for them.
``SPHGPU_NODTDEV=1`` turns this off, and ``SPHGPU_DTWRONG=k`` (a test of the code) makes every k-th dt of the device wrong by its last bit.  Neither changes a bit of the results; ``log0.sph`` counts both at the end of the run.

Measured on an L40S with 8 threads (mean step of 3 repetitions alternated with the code before the change, the same dumps in all of them): the collision of two Suns (199908 particles) at its start 9.79 -> 8.54 ms (-13%), in the middle
11.67 -> 10.42 (-11%), at the pericentre 11.12 -> 9.83 (-12%) and late 11.58 -> 10.54 (-9%), the star of 499860 particles 21.24 -> 18.62 (-12%).  The star of 2 million particles does not change (105.8 and 105.9 ms).

Less work in the kernels (one device)
-------------------------------------

A card for the desktop, or an L40S, makes 32 or 64 times fewer operations in double precision than in single, and the pair sums wait for them.  Some of what was made there needs no arithmetic: the place in a table of the kernel function
(``(int)x`` and ``x - (int)x``) and the comparisons of numbers that are not negative are now made on the bits, by the integer unit; the largest viscosity term of a particle is found from the largest pressure of its pairs, with one
product at the end and not one for each pair.  The limits of the step dt are made in single precision first, and in double precision only for the particles within 1e-3 of the smallest.  On any device the scatter of the forces looks for the
entries of its particles once for each block of threads and not twice for each particle; the results come back in the order of the particles also with more than 8 chunks (more than a million particles); and the
buffers of the nodes and the leaves of the gravity tree have room to grow, because to free one the device had to end all that was queued.  No bit changes.

Measured on an L40S with 8 threads, against the code of the section before: the collision at its start 8.54 -> 8.15 ms (-5%), in the middle 10.42 -> 10.17 (-2%), at the pericentre 9.83 -> 9.50 (-3%) and late 10.54 -> 10.15 (-4%), the
star of 499860 particles 18.62 -> 17.62 (-5%), and that of 2 million particles 105.9 -> 77.1 (-27%), where the results in order are what counts: the CPUs have them sooner, and the forces can be queued behind the smoothing lengths.

Less work for the CPUs between two calls (one device)
-----------------------------------------------------

The visit of the gravity tree starts when the CPUs have made the tree and have the smoothing lengths, so what they do from one visit to the next is in the time of the step.  The buffers of the tree are copied to the device as soon as they are
filled; what comes from the smoothing lengths (2h of the particles and the largest 2h of the nodes, a tenth of the whole) is made by the CPUs in the meantime, follows by itself and is put in its place by the device.  With several devices, where the
share of each one is known only at the launch, everything goes together as before.  The candidates of the few particles that the device leaves to the CPUs (at most 128) are looked for with a grid of 24 cells a side over the box that holds the spheres of their searches:
each cell knows which spheres can touch it, and a particle takes its distance only from the centres of those.  The six sums of the pairs are no more cleared before the device writes them over, and
``enout`` takes the cube of the unit of length once and not for each particle.  No bit changes.

Measured with the same dumps, alternated with the code of the section before: on an L40S with 8 threads (3 repetitions) the collision in the middle goes from 10.08 to 9.53 ms (-5%), at the pericentre from 9.58 to 9.31 (-3%) and the star of
499860 particles from 17.56 to 17.09 (-3%); at the start and late in the collision, and with 2 million particles, it changes by 1% or less.  On an H100 with 28
threads on 28 cores (5 repetitions, medians) the CPUs are not the limit and the gain is small: the first three go from 8.56 to 8.47 ms (-1%), from
7.84 to 7.76 (-1%) and from 12.48 to 12.12 (-3%).

The results straight to the arrays of the CPU (one device)
----------------------------------------------------------

With one rank, one device, shared steps, ``ngpusph = 7`` and the tree of the gravity on the GPU (``ngravtree = 2``) the device writes its results where the CPU wants them, in the order of the particles: the smoothing lengths, the
densities, the pressures, ``div v``, ``du/dt``, the accelerations and the potential.  The threads no longer put them in place.  ``SPHGPU_NODIRECT=1`` turns it off.

When the device has gone on by itself with the right dt it has also made the corrector of the step and the predictor of the next one, which the CPU would make again.  If nothing reads the particles between the two (no output,
no checkpoint, no point particle), the CPU makes neither and takes the particles from the device.  ``SPHGPU_NOSTATE=1`` turns it off.  ``log0.sph`` counts the steps at the end of the run.  No bit changes.

The step that stays on the device (one device)
----------------------------------------------

With the forces in single precision (``ngpusphprec`` 1 or 2, below) and the tree of the gravity made by the device (``ngravdevtree = 1``, see :doc:`gravity`) nothing on the CPU reads the particles in most steps.  They then stay on the
device from one step to the next.  The CPU gets from it the numbers that it writes in the log and in the energy file (the sums, the smallest and the largest values and the particles that have them) and the limits of the step dt;
it receives the particles when they are wanted: for a checkpoint, the end of the run, a particle that the CPU has to solve, or a step that is not the one the device went on with.

No loop of the CPU needs more than one thread in such a step, and none asks for it: what is compared or counted over all the particles (the molecular weights, whether there are point particles) cannot have changed while they
did not leave the device.  So the number of threads does not matter, and other programs on the same processors cannot hold a step up at the end of a loop, where the last thread is waited for.  With eight
threads on eight processors of an EPYC 9224 a step of 150,000 particles took 1.35 ms on an L40S when they were free, 2.0 ms with another program on each of them and 3 to 4 ms with two; when each step still had four such
loops, 1.34, 20 and 46 ms.  Threads that are not pinned and sleep while they wait (:doc:`../installation`) make the difference smaller still.

It needs one rank, one device, shared steps, ``nrelax`` 0 or 1, ``neos = 1``, ``nintvar = 2`` and no point particles.  The dumps and the checkpoints have the same bytes as without it (``SPHGPU_NOKEEP=1``); in the energy file the last digit
of a sum can be another one, because the CPU adds the particles in another order, and the entropy, which is only printed, in double precision where the device uses single.  ``SPHGPU_KEEPCHECK=1`` (a test) fills with NaN the arrays that the CPU is not to read, and with 2 the CPU makes the same sums and stops at a
difference.

A snapshot does not stop this.  The device makes what the file holds besides the particles of the step (the velocities and the internal energy in the middle of the next step; for a file in double precision also the accelerations,
``du/dt`` and ``div v``) and goes on with the next step, while the CPU gets the arrays of the file, 10 or 15, and writes them.  With 1.4 million particles on an L40S this saves the run
about 30 ms a file, the time of three steps, and 40 to 85 ms with ``nfew``.  The files are the same bytes as when the CPU ends the step (``SPHGPU_NOFILE=1``).  In a relaxation the CPU still ends the step of every tenth snapshot, which comes with a ``col*.sph``.  It takes 32 bytes per
particle in the memory of the device, or 72; without room for them the CPU ends the steps of the snapshots.

Single precision (``ngpusphprec = 1`` and ``2``)
------------------------------------------------

Never the default: the results are not the bits of ``ngpusphprec = 0``, and they are as repeatable (the same bits every time, with any number of threads).  Most GPUs, all but the ones for computing centres like the A100 and the H100,
make double precision 32 or 64 times more slowly than single.

``ngpusphprec = 1`` makes the terms of the pairs of the forces in single precision.  The smoothing lengths, the densities and the lists of the neighbours keep the bits of the CPU.

``ngpusphprec = 2`` makes the smoothing lengths, the densities and all the sums over the neighbours in single precision too.  The positions stay in double precision: a position is given to the kernels as the sum of two floats, so that
the distance of two particles is right to the last bit of a float wherever they are.  The integration, the pressure and the sums of the energies are in double precision, as always.  With one device the work is
organized in another way as well:

* A warp does eight particles that follow each other on the curve.  It walks the tree of boxes once for the eight, and reads once the particles that they need (about 110, for some 38 neighbours each).
* The same kernel finds the smoothing lengths, the densities and, when the velocities are there, ``div v`` and ``curl v``.  The functions of the default kernel of the SPH (``nkernel = 2``) and of the one that defines the
  smoothing length are computed from their polynomials; with ``hfloor`` other than 0 or with another ``nkernel`` they are read from the tables, as the CPU does.
* The lists of the neighbours have room for 128 of them for each particle, on average.  If they do not fit (many neighbours, or an ``hfloor`` larger than most of the smoothing lengths) the smoothing lengths are found again with
  more room, and a line of the error output says so.  The results do not depend on the room.  (In double precision the particles that find none are left to the CPU, which gives the same bits.)
* A particle with more than 4096 candidates has 256 threads, and its candidates are in the memory of the device, where there is room for all the particles.  The gas that a collision throws out thins until the
  sphere of a particle far from everything has to reach a star to find its neighbours: at the edge, where they count for next to nothing, it then has thousands of them, in the end the whole star.  Such particles stay
  for the rest of the run.  When the CPU solved them all the particles had to come back from the device at each step.  A collision of 150114 particles in all takes 183 s on an L40S from ``t = 755`` to ``t = 2000``, and
  took 515 s when the CPU solved them: 2.1 ms a step at ``t = 1900`` instead of 8.6.  A line of ``log0.sph`` counts them.  The memory for it (up to 128 MB) is asked for when a run meets the first one.  The CPU solves them,
  in double precision, with several devices or ranks and with ``SPHGPU_NOHUGE = 1``: the last digits depend on which particles these are, and that depends on their positions only.  It also solves them from the moment
  in which their lists do not fit on the device any more, for the rest of the run (a line of the error output says so).
* Each particle makes both terms of its pairs, its own and the one that the other particle has, and no list of the reactions has to be sorted.  The few pairs that only one of the two has among its neighbours (2 to 12 in a hundred)
  give their reaction to sums in fixed point, which do not depend on the order in which the terms arrive.
* With ``ngravdevtree = 1`` a run takes about 3.3 kB of the memory of the device for each particle, 4.6 GB for 1.4 million.

What ``ngpusphprec = 2`` changes in one evaluation, against double precision on the same particles (the collision of two Suns near the pericentre and later, stars of 499860 and 1999440 particles): the smoothing lengths by
4e-6 at most, the densities by 1.2e-5 at most (2e-7 in the mean), the acceleration that the gas gives a particle by 1e-6 in the median and 4e-6 for 99 particles in a hundred, with 1.5e-4 for the worst particle of all.

The energy of whole runs is in :doc:`faster_settings`.  The tolerances of the tests are those of ``gpu_mixed``, ``gpu_devtree`` and ``gpu_keep`` (see :doc:`../test_suite`).

The correction of the forces for the smoothing length needs neighbours between 1.5 and 2 smoothing lengths.  A particle can have none, or one at the very edge: it then has no correction in single precision, as it has none in double precision when
there is no such neighbour.  This is frequent with ``nnopt`` of 15 or less.  With the default ``nnopt`` it is rare: it happened to a particle 6 times in the 21,626 steps of a collision of 1.4 million particles, and never in two others.

``SPHGPU_NOFORM=1`` (a test) reads the tables in place of the polynomials: other last digits.

Checking and measuring
----------------------

* ``ngpusphcheck = 1`` makes the CPU do the work too and compares: the run stops at the first particle whose
  smoothing length, density, sums, number of neighbours or list has other bits, saying which quantity and the
  two values.  It is a diagnostic and costs the time of both.
* ``ngpusphcheck = 2`` makes the CPUs also form the pair sums of the forces after the GPU, on the same data, and writes one
  line to ``log0.sph`` for each evaluation with the differences: the largest and rms difference of the acceleration relative
  to the particle's own, the largest difference and the reference of ``du/dt``, ``uijmax`` and ``div v``, and how many
  particles have exactly the same bits.  The run goes on with the results of the CPUs.  ``ngpusphcheck = 3`` is both checks.  A rank that has no GPU
  of its own (more ranks than GPUs) or has lost it after an error of CUDA takes part in the comparison with the sums of its CPUs on both sides.
* ``SPHGPU_PROF=1`` in the environment writes to the error output of every rank the time of the phases of
  each call (upload and tree, kernel and copies, particles left to the CPU); ``SPHGPU_PROF=2`` also the
  events between the kernels.  ``SPHGPU_CHUNK`` is the number of particles of a chunk (262144).
* ``SPHGPU_NDEV=K`` (a test of the code, not for a run): the SPH and its forces use K logical devices, dealt out round the ``ngpuperrank`` physical devices of
  the rank (logical device k is on physical device ``first + k % ngpuperrank``), each with its own stream and buffers; the gravity keeps the physical ones.  On one
  GPU it gives the code paths, the division of the work and the bits of K devices, which is what the tests and the checks of the bits need; the times are not those
  of K GPUs.
* ``SPHGPU_FLAGMOD=K`` (a test of the code, not for a run): every Kth particle is left to the CPU as if it had too many candidates, to
  check that the particles solved by the CPU and by the GPU in the same step give the same bits as the CPU alone.
* Switches that send a part of the work back to the way it was done before, to look for the cause of a difference.  With each of them the bits must stay the same (the energy file apart, for the
  step that stays on the device): ``SPHGPU_NOMANY`` (the particles with more than 128 candidates solved by the CPUs), ``SPHGPU_NODIRECT``, ``SPHGPU_NOSTATE``, ``SPHGPU_NOKEEP``, ``SPHGPU_NOFILE`` (the sections above; ``SPHGPU_NOFILE=2``: the CPU
  ends the step of a snapshot only when the GPU has gone on already),
  ``SPHGPU_NORATE`` (the gravity predicted by the CPUs with ``ngravevery``), ``SPHGPU_NOGRAVAHEAD`` (the visit of the gravity tree not queued in advance), ``SPHGPU_NOSORTAHEAD`` (nor the sort of the terms),
  ``SPHGPU_NOOWNEARLY`` (``div v`` and ``curl v`` made after the smoothing lengths and not with them), ``SPHGPU_NOSTART`` and ``SPHGPU_NOENDONE`` (more kernels at the start and at the end of a step in place of one),
  each set to 1.  ``SPHGPU_MANYROOM=K`` leaves room for the lists of few of the particles with many candidates (with ``ngpusphprec = 2`` it is the room for each particle at the start of the run, which then
  grows), ``SPHGPU_MANYCAP=K`` makes the search with the small margin for the particles with more than K candidates, ``SPHGPU_HUGE=K`` gives 256 threads to all those with more than K (with ``ngpusphprec = 2``), ``SPHGPU_NOROOM=K`` makes the K-th solve in single precision find no room, so that it is done again, ``SPHGPU_LISTMAX=K`` leaves no memory for more than K places in the lists for each particle, and ``STARSMASHER_TREE_NODES``, ``_POOL``, ``_STACK`` and ``_HEAVY`` change the room of the gravity tree on the GPU.
* ``SPHGPU_ERROR=K`` (a test of the code, not for a run): the K-th call of the forces ends with an error, like the one of a device without memory (``-K``: the K-th call of the smoothing lengths).  The CPUs make the
  smoothing lengths and the forces from there on, as after any error of CUDA.  ``SPHGPU_LATEERROR=K``: the error comes when the GPU has already begun the next step.  The neighbour lists of this one are
  lost then, and the run stops; started again in the same directory it goes on from the last checkpoint.
