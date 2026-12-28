Test suite
==========

::

   python3 tests/run_tests.py

The suite runs short calculations and checks them against things that must be
true, rather than against stored output.  A golden-file test tells you that
something changed.  These tell you whether the answer is right.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Test
     - Checks
   * - ``virial``
     - A relaxed :math:`n=1.5` polytrope satisfies
       :math:`W = -\frac{3}{5-n}\frac{GM^2}{R}`, and :math:`U = -W/2`.
   * - ``energy``
     - Total energy is conserved through the run.
   * - ``quiet``
     - A relaxed star stays put: kinetic energy remains negligible.
   * - ``ranks``
     - The answer does not depend on how many MPI ranks are used.
   * - ``cpu_gpu``
     - The CPU and GPU builds agree.
   * - ``block_cpu_gpu``
     - With block timesteps, where gravity is computed on the active particles
       only, the CPU and GPU builds agree.
   * - ``gpu_hilo``
     - GPU gravity with and without the float remainders of the positions
       (``ngravhilo``) agrees for a single star.
   * - ``gpu_tree``
     - The tree gravity on the GPU (``ngravtree = 2``) agrees with the tree on
       the CPUs (``ngravtree = 1``) for the same opening angle and leaf size:
       energies, accelerations and potentials of a relaxed star; a second GPU run
       has the threshold of the leaves with a very long list so low that most
       leaves are divided in chunks, and a third one, equal to it, gives the
       same bytes.
   * - ``gravity_auto``
     - ``ngravtree = -1`` chooses the gravity from the number of particles, the
       threads, the ranks and the SPH (with a GPU: the direct sum below
       ``ngravtreeauto`` and the tree on the GPU from it up when it is written,
       the limits measured for the SPH that goes with the gravity by default;
       the tree on the CPUs in the CPU build), writes the choice in
       ``log0.sph``, and gives exactly the energies and dumps of the value it
       chose, set by hand; with three or more GPUs it is tried with 4 ranks and with
       one rank of ``ngpuperrank = 4`` (skipped on a machine with fewer than 4 GPUs).
   * - ``gpu_sph``
     - ``ngpusph = 1`` (the smoothing lengths, densities and neighbour lists on the GPU) gives exactly the bits of
       ``ngpusph = 0``: the energies of every row and the bytes of every dump, on
       one rank and on several; a run with ``ngpusphcheck = 1`` finishes (the CPUs
       and the GPU agree particle by particle); the CPU build says in ``log0.sph``
       that it has no GPU code and gives the same bits.
   * - ``h_search``
     - The smoothing lengths are found from any guess: a star starts from a file whose smoothing lengths are up to 1e5 times too large or 1e12 times too small for some of the particles, or with a
       floor ``hfloor`` larger than some or all of them.  The first step ends (it used to go on for ever), its smoothing lengths and densities are those of the right guesses to 1e-6, and the GPU gives the bytes of
       the CPUs.  From a smoothing length of 0 (without gravity), or with fewer particles than ``nnopt``, the run stops and says why.
   * - ``gpu_search``
     - Where the particles are far from even the search of the neighbours on the GPU, which 32
       threads make together, gives the bits of the CPUs: a polytrope with one particle in 200 at 2
       to 4 radii, one with 40, 150 and 400 particles drawn into three clumps, and a star of 300
       particles, a few steps each: ``ngpusph = 1`` (and with ``ngpusphcheck = 1``) against 0, and
       7 (with the Verlet lists) against 3.
   * - ``gpu_forces``
     - ``ngpusph = 3`` (the pair sums of the forces on the GPU too) agrees with
       ``ngpusph = 1`` to the rounding of the sums, with shared and with block
       steps, on one rank and on several: the energies of every row to one unit of the last digit that
       ``energy0.sph`` prints (7 digits), and with ``ngpusphcheck = 2`` the accelerations to 1e-12 and du/dt to 1e-10 of
       the largest; the CPU build says in ``log0.sph`` that it has no GPU code and
       gives the same bits.  With ``nintvar = 1`` the dumps have the same bytes with 1, 5 and 7 threads.
   * - ``gpu_ranks``
     - ``ngpusphcheck = 2`` and ``3`` with more ranks than GPUs
       (``CUDA_VISIBLE_DEVICES=0`` with 2 and with 3 ranks): the ranks without a
       GPU of their own take part in the comparison of the forces, the run
       finishes (it used to hang) and agrees with ``ngpusph = 1`` to 1e-9.
   * - ``gpu_resident``
     - ``ngpusph = 7`` (the candidates of the smoothing-length search kept on the
       GPU between steps, with a small margin so that they are built again in the
       run) gives exactly the bits of ``ngpusph = 3``: the energies of every row
       and the bytes of every dump, on one rank and on several, also with
       ``ngpusphcheck = 3``; the CPU build says in ``log0.sph`` that it has no GPU
       code and gives the same bits.
   * - ``gpu_mixed``
     - ``ngpusphprec = 1`` (the terms of the pairs of the forces on the GPU in
       single precision, sums in double) stays within the tolerances:
       with ``ngpusphcheck = 2`` the accelerations differ from the CPU's by less
       than 1e-4 and du/dt by less than 1e-3 of the largest at every step, and the
       energies are within 1e-4 of those in double precision; the CPU build says in
       ``log0.sph`` that it has no GPU code and gives the same bits.  With ``ngpusphprec`` 1 and 2 the
       particles after one step are compared with those of double precision: smoothing lengths and
       densities to 2e-5, accelerations and du/dt to 1e-4 of the largest, for a polytrope with several settings (``hfloor``, ``nav``, ``nintvar``,
       ``nnopt``), for particles with many candidates and for two stars 1e4 apart, whose coordinates have no digits left in single precision for the
       distance of two neighbours, also with particles scattered around them.  A star with ``nnopt = 13``, where the divisor of the correction for the
       smoothing length is nearly zero, keeps its energy as well as in double precision.
   * - ``sph_auto``
     - ``ngpusph = -1`` chooses from the configuration, writes the
       choice and the reason in ``log0.sph`` (the CPU build chooses 0, a GPU build
       with the tree 7, with the direct sum by threads per rank, particles and
       ranks), and gives exactly the bits of a run with the value it chose set by
       hand, on one rank and on several; each limit of the rule is tried with a
       star below it and a star above it, for the mid and the strong class of the
       GPU (``ngpuclass``) where the limit depends on it; with ``ngpuclass = -1``
       the class that ``log0.sph`` says must agree with the number of
       multiprocessors it says it read, and ``ngpuclass = 3`` must be refused
       (in a build without OpenMP the cases that need more than one thread per rank
       are skipped; the cases with ``ngpuperrank = 4`` need 4 GPUs).
   * - ``vdotsm``
     - With ``cn2`` and ``cn4`` finite (so that ``tstep`` uses the smoothed
       accelerations of ``vdotsm``, which sums over the neighbour lists on the
       CPU) ``ngpusph = 1`` gives exactly the bits of ``ngpusph = 0`` and
       ``ngpusph = 7`` those of ``ngpusph = 3``: the energies of every row, the
       bytes of every dump and the number of steps, on one rank and on several;
       the same run with the default ``cn2`` and ``cn4`` comes out different.
   * - ``autotune``
     - ``tools/sph_autotune.py`` tries the pairs of ``ngravtree`` and ``ngpusph`` on a run folder (GPU build: 0 and 2 with 0 and 7; CPU build: 0, 1 and 2, which it refuses),
       with a star, with the same star restarted from a dump (a folder with ``restartrad.sph`` and no ``sph.init``) and with a periodic box where ``ngpusph = 7`` is not done on the GPU (a folder with neither ``sph.init`` nor ``restartrad.sph`` stops the tool with exit code 2 and a message), with ``ngpusph = 3`` written in ``sph.input`` (not among the candidates: it is added, and marked as the pair of the file) and with the pair of the file the only candidate (it is the one advised: "Nothing to change"); the advice is also tried on candidates with step times written in the test (the pair of the file is kept when it is equivalent to the fastest, it is always said how the pair of the file does, a difference below 10% with one repetition is said not to be sure) and the second measure of a candidate whose steps were not steady on runs with steps written in the test (only the second run counts when it is steady, both when it is not): the table has the expected candidates, with the status the build must give them (measured,
       died, or changed by the code with the reason from ``log0.sph``), the choice of the automatic values is read from ``log0.sph``, the advice is a pair that was measured, every
       file of the folder of the run (and the leftovers of an earlier run) is the same after, the work folder holds only the table, and no process is left.
   * - ``gpu_multidev``
     - The SPH and the forces with several devices for the rank, tried on one GPU
       with ``SPHGPU_NDEV`` (logical devices dealt out round the GPUs): with 1, 2
       and 4 logical devices the run reaches the end, with ``ngpusphcheck = 2`` the
       accelerations differ from the CPU's by less than 1e-12 and du/dt by less than
       1e-10 of the largest, and the energies are those of one device to 1e-9; with
       3 logical devices the dump and the energies do not depend on
       ``SPHGPU_FLAGMOD``.
   * - ``gpu_hostpath``
     - With one device and ``ngpusph = 7`` the host side of a step does not change a
       bit: the results of the smoothing lengths copied in one piece or by chunks
       (``SPHGPU_SLOWDRAIN``), the velocities sent while the device solves or in the
       forces (``SPHGPU_NOEARLY``), the check that the CPU still holds what was sent
       (``SPHGPU_FECHECK``), particles left to the CPU (``SPHGPU_FLAGMOD`` 7,
       2 and 100) and the particles in ten chunks (``SPHGPU_CHUNK``): the energies of every row and the bytes of every dump are those of the
       default.
   * - ``gpu_integ``
     - With one device the device goes on by itself with the integration of the step (the
       corrector, the predictor of the next step with the dt it takes from the candidates it
       sends, and the smoothing lengths of the next step) and no bit changes: an unrelaxed
       polytrope with the gravity of the tree on the GPU, ``ngpusph`` 7 and 3, by default, with
       ``SPHGPU_NOINT`` (the step as it was), with ``SPHGPU_INTCHECK`` (every array of the device is
       compared with the CPU's at every step) and with particles left to the CPU
       (``SPHGPU_FLAGMOD``); with 7, and in a relaxation (``nrelax = 1``), also with the pressure made by
       the CPU (``SPHGPU_NOEOS``), the gravity started before the forces (``SPHGPU_GRAVFIRST``), the
       construction of the tree never or always interrupted by them (``SPHGPU_TREESPLIT``), the forces not queued
       behind the smoothing lengths (``SPHGPU_NOAHEAD``), the dt of the CPU (``SPHGPU_NODTDEV``) and a dt of the
       device with a wrong last bit now and then (``SPHGPU_DTWRONG``), and with the path of the devices with
       slow and with fast double precision (``SPHGPU_FASTDP`` 0 and 1); and a relaxation with the gravity in the
       dt (``cn2``) in which every visit of the tree has to be done again (``STARSMASHER_TREE_POOL``): the energies of every row and the bytes of every dump are those of the
       step as it was, and ``log0.sph`` says that the device went on and was collected.
   * - ``gpu_rebuild``
     - ``ngravrebuild = k`` makes the structure of the gravity tree every ``k`` steps: an
       unrelaxed polytrope with the tree on the GPU gives the bytes of the default with
       ``k = 1``; with ``k = 4`` the energy stays close to that of ``k = 1``, the bytes are the
       same with 4 threads and with ``ngravoverlap`` 0 and 1, ``log0.sph`` counts the steps that
       kept the structure, a run that starts from the checkpoint of step 1000 gives the last dump
       of the run that went on (``k`` 1 and 3), ``-1`` gives the bytes of 16 and says so in ``log0.sph``, and 0 and 17 are refused.
   * - ``gpu_many``
     - The particles with more than 128 candidates, which 32 threads of the GPU solve together: two snapshots with many of them (particles far from a star, whose
       spheres reach a good part of it, and three regions drawn together) run a few tens of steps with ``ngpusph`` 1, 3 and 7, with block steps, with two devices
       (``SPHGPU_NDEV``) and with room for few of the lists or for none (``SPHGPU_MANYROOM``) and with the small margin of the search (``SPHGPU_MANYCAP``), each with ``SPHGPU_NOMANY = 1`` too, which leaves those
       particles to the CPUs: the energies and the dumps are the same bytes, and ``log0.sph`` counts the particles.  In single precision (``ngpusphprec = 2``) the room for the lists grows when they do not
       fit: the dumps are the same bytes with a small room at the start, and for a star with 140 neighbours for each particle also with one thread, with ``SPHGPU_NOKEEP = 1`` and
       when a solve in the middle of the run finds no room (``SPHGPU_NOROOM``).  Particles so far from the star that they have more than 4096 candidates are solved by 256 threads: none is left to the
       CPUs after the first step, the dumps are the same bytes with one thread, a small room, small chunks (``SPHGPU_CHUNK``), ``SPHGPU_NOKEEP = 1``, ``SPHGPU_NOOWNEARLY = 1`` and a solve that is made again, and the energies are within 2e-6 of those of the run whose CPUs solve
       them (``SPHGPU_NOHUGE = 1``; 2e-5 with the settings for shorter runs), the smoothing lengths and the densities within 1e-4 (1e-7 outside the star).  So are those of the 256 threads for all the particles with more than 200 candidates
       (``SPHGPU_HUGE``).  Without memory for their lists (``SPHGPU_LISTMAX``) the CPUs solve them, and the energies and the dumps are the bytes of ``SPHGPU_NOHUGE = 1``.
   * - ``gpu_direct``
     - With one device the results go straight to the arrays of the CPU: an unrelaxed polytrope gives the bytes of ``SPHGPU_NODIRECT = 1`` with 1 and 4 threads, with
       ``ngravorder = 4``, ``ngravrebuild``, ``nvpred`` 2 and 3 and ``hnewton``, with the forces in single precision, with particles left to the CPU, with the switches of the
       step (``SPHGPU_FASTDP``, ``_NOAHEAD``, ``_NODTDEV``, ``_DTWRONG``, ``_TREESPLIT``), in a relaxation, with visits of the gravity that are done again and with a point
       particle; ``log0.sph`` counts the steps, and there are none where it cannot be done.
   * - ``gpu_state``
     - The CPU takes the particles of the next step from the device: the energies, the dumps, the checkpoint and the lines of ``log0.sph`` about the particles are those
       of ``SPHGPU_NOSTATE = 1``, in the cases of ``gpu_direct``, with a dump every 7 steps and across a checkpoint; ``log0.sph`` counts the steps.
   * - ``gpu_devtree``
     - ``ngravdevtree = 1``, the tree of the gravity made by the GPU: its accelerations have an error less than twice the one of the tree of the CPUs, against the direct
       sum, with ``ngravorder`` 3 and 4; an unrelaxed polytrope gives the same bytes with 1 and 4 threads, whatever goes back to the CPUs (``SPHGPU_GRAVFIRST``,
       ``_NODIRECT``, ``_NOSTATE``, ``_NOINT``, ``_NOAHEAD``, ``_NOGRAVAHEAD``, ``_NOKEEP``, ``_NOSTART``, ``_DTWRONG``), with room for too few nodes (``STARSMASHER_TREE_NODES``) or for no
       heavy leaves (``STARSMASHER_TREE_POOL``), in a relaxation and with a point particle; with room for few entries in the stack of the visits (``STARSMASHER_TREE_STACK``)
       it gives those of the longer stack.  With ``ngravrebuild`` 4 and 16 the order of the particles is held between two steps
       that make it: other bytes, the same for all those paths, and the same energy; ``-1`` is 16.  A run started from the checkpoint gives the last dump of the
       one that went on, with ``ngravrebuild`` 1 and 3.  Where the CPUs make the tree the bytes are those of ``ngravdevtree = 0``, and a line of the log says it.
   * - ``gpu_keep``
     - The particles stay on the GPU from one step to the next (``ngpusphprec`` 1 or 2 with ``ngravdevtree = 1``): the dumps and the checkpoint are the bytes of ``SPHGPU_NOKEEP = 1``,
       and the numbers of the energy file the same but for the last digit of a sum; so again with NaN in the arrays that the CPU is not to read
       (``SPHGPU_KEEPCHECK = 1``) and with the sums made by the CPU too (2).  With a dump every 7 steps, across a checkpoint, in a relaxation, with particles left to
       the CPU, also when a solve is made again because its lists found no room, with a wrong dt now and then, with a tree made again, and with the gravity found every few steps
       (``ngravevery``).
   * - ``gpu_files``
     - The snapshots of a run whose particles stay on the GPU are made from what the GPU holds: all the files, the checkpoint and the energies are the bytes of ``SPHGPU_NOFILE = 1``, where the CPU ends the step of each (the total entropy,
       which the two do not add up in the same precision, to a unit of its last printed digit), and so again with NaN in the arrays that the CPU is not to read (``SPHGPU_KEEPCHECK = 1``).  With a snapshot every 2 or 3 steps, light particles tied to their neighbours, a gravity predicted in most steps, a relaxation, checkpoints, a wrong dt
       now and then, particles left to the CPU and an error of the GPU; a run that starts from such a snapshot goes on as from the other one.  With short steps for a few particles (``nfew``) the energies are those of a run
       without snapshots, and the first snapshot is that of the CPU; where the CPU has to end the step though the GPU has gone on with a long one (``SPHGPU_NOFILE = 2``) nothing of that one is left, also with each of the
       streams of the GPU late.  In a build with HDF5 also the ``out*.h5``.
   * - ``gpu_error``
     - An error of the GPU in the middle of a run (``SPHGPU_ERROR``, in the forces or in the smoothing lengths; one that comes when the GPU has begun the next step stops the run): the CPUs go on with the SPH, ``log0.sph`` says so, and the
       steps, the energies and the last positions are those of the run without the error but for the rounding; with the tree of the gravity made by the CPUs and by the GPU, and in single precision with
       the particles that stay on the GPU, with ``ngravevery`` and with a room for the lists that had to grow.
   * - ``gpu_alone``
     - A step that stays on the GPU does not call the threads of the CPU, which other programs on the same processors could hold up: a small library loaded before the program (``tests/count_teams.cpp``,
       compiled by the test) counts the parallel regions of more than one thread in a star left to itself, with and without short steps for a few particles, and in a relaxation; the steps
       that a longer run has in more must have next to none.  It needs a C++ compiler.
   * - ``gpu_late``
     - The results do not depend on which stream of the GPU is the faster: a small library loaded before the program (``tests/late_streams.cpp``, compiled by the test) makes each stream late in
       turn, and then all of them, and the dumps, the checkpoint and the energies are the bytes of the run without delays.  In double precision, as on a GPU with fast double precision, in single
       precision, with the options for one GPU, with ``ngravevery``, and with particles left to the CPU, when the sorts are made late too.  A wait that is missing between two streams, which may show once in very many runs, gives
       other bytes or an error here.  It needs a C++ compiler.
   * - ``gravity_device``
     - The device makes the particles of the visit of the gravity tree from what it holds: an
       unrelaxed polytrope gives the bytes of the run with ``SPHGPU_NOTREESRC`` (the CPUs make
       them), with 1 and 4 threads, with the construction of the tree never or always interrupted
       (``SPHGPU_TREESPLIT``), with ``ngravorder = 4``, ``ngravrebuild = 4`` and
       ``ngravevery = 4``, with particles left to the CPU, with heavy leaves and in a relaxation, and
       ``log0.sph`` counts the visits made so; with a point particle, block steps or two devices
       there are none, and the bytes are the same.
   * - ``gravity_balance``
     - ``ngravbal = 1``: a star that turns and moves keeps its momentum and its angular momentum much better than without the option, with the same energy; the bytes do not depend on the threads nor on who integrates (the CPUs or
       the GPU), with the trees of the CPUs and of the GPU, in double and single precision; a restart; where the option is off, the log says so
   * - ``gravity_every``
     - ``ngravevery = k`` finds the gravity in one step of every ``k`` at most and predicts it in
       the others: ``k = 1`` gives the bytes of the default; with ``k = 4`` the energy is kept to
       1e-3 and the bytes are the same with 4 threads, with ``SPHGPU_NOINT``, ``SPHGPU_INTCHECK``
       and ``SPHGPU_GRAVFIRST``, and when the pool of the visit is so small that the CPU takes some
       of the calculations; two stars that pass each other end at the distance and with the velocity
       of ``k = 1`` to 5e-5, with the energy of every row within 1e-4; two that meet at a high
       speed, with a step that falls by hundreds of times where they touch, keep it to 6e-4;
       ``ngravevery = 16`` is made 4, and a star at rest then keeps its energy; a smaller ``gravevtol`` finds the gravity more often; a run that
       starts from the checkpoint of step 1000 gives the last dump of the run that went on; with a
       black hole that swallows gas (``reat``) the energy and the velocity of the black hole are those
       of ``k = 1``; block steps turn the option off; 0, 17 and a negative ``gravevtol`` are refused.
   * - ``velocity_prediction``
     - Two unrelaxed polytropes collide with ``nvpred = 2`` and 3: the energy error is at least three times
       smaller than with ``nvpred = 1``, and the bytes are the same with 1 and 4 threads, with
       ``SPHGPU_NOINT`` and with ``SPHGPU_INTCHECK``; ``nvpred = 1`` gives the bytes of the default; a run
       that starts from the checkpoint of step 1000 gives the last dump of the run that went on; block
       steps turn the option off; 0 and 4 are refused.
   * - ``gravity_order``
     - ``ngravorder = 4``, one order more in the far field of the gravity tree: the accelerations
       and potentials after one step are compared with those of the direct sum.  All the runs start
       from the same snapshot of a polytrope, with the particles moved a little at random and one in
       200 put far from the star.  ``3``, written, gives the bytes of the default; the errors of
       ``4`` are at most half of those of ``3`` at ``treeacc = 0.45`` and a quarter at 0.25
       (measured: 0.26 and 0.09), and those of ``4`` at 0.60 at most 1.5 times those of ``3`` at
       0.45 (measured: 0.95); with a GPU build the tree on the GPU agrees with the one on the CPUs
       to 1% of the error of the tree; 2 and 5 are refused.
   * - ``fast_settings``
     - ``nfast = 1`` gives the bytes of the settings for shorter runs written one
       by one, also with some of them written besides it, which then win, and
       with block steps.
   * - ``heat_balance``
     - ``nheatbal = 1``.  Without gravity the sum of the kinetic and the internal energy of the half steps stays the same to
       1e-12 of itself, in a polytrope that flies apart and in a star whose particles are thrown together, with the three
       kernels, with ``cn1`` up to 0.5, with ``nvpred`` 1, 2 and 3, with ``nav = 4`` and with two ranks; on a GPU too, with
       one device and with two (to 1e-6 in single precision).  Without the option it moves by 3e-5 to 1e-3.  With the light
       hot particle of ``steep_step`` the energy holds at least three times better than without the option, and in a hot
       bubble that flies apart the internal energy stays positive.  The bytes are the same with 1 and 3 threads, for
       ``nheatbal = 0`` those of a run without the option, and a run that starts from the checkpoint of another ends as that
       one.  On a GPU a step that the device ends has the bytes of one that the CPU ends.  With block steps and with
       ``nintvar = 1`` the run is the one with ``nheatbal = 0``; 2 is refused.
   * - ``tied_particles``
     - ``ntie = 256``.  One particle of a star, or all those of a small ball, are made much lighter and hotter; the run needs
       less than two thirds of the steps of ``ntie = 0`` with the three kernels, and the energy holds within 1e-2.  Two such
       stars that fall on each other keep it within 5e-3, in no more steps than with ``ntie = 0``.  A light particle without
       heat does not hold the run, one with much more heat than its neighbours is not tied, and one that flies through
       them is stopped without a jump of the printed energy.  In a star that is stirred such a particle ends as hot as one
       that is free, within 15%.  Without gravity the momentum stays the same to 1e-13 and the sum of the kinetic and the
       internal energy to 1e-12 (on a GPU in single precision 1e-7 and 1e-6).  The bytes do not depend on the threads nor on a stop, and in a star without such
       particles, or with ``ntie = 0``, they are those of a run without the option.  On a GPU a step that the device ends has
       the bytes of one that the CPU ends, on every path of the step and in each precision.  Two and three ranks do the same,
       and so do two ranks or two devices with the SPH on the GPU.
       With block steps, with ``nheatbal = 0`` and in a relaxation the run is the one with ``ntie = 0``; values out of the
       range are refused.
   * - ``few_steps``
     - ``nfew``.  One particle of a star, or all those of a small ball, are made much lighter and hotter: with the three kernels
       the run needs less than two thirds of the steps of ``nfew = 0``, and the energy holds within 1e-2.  Two such stars that fall
       on each other, and two that are shot at each other, need fewer steps too, and their energy moves by less than 5e-3 or
       four times what it does with ``nfew = 0``.  A light particle without heat, one with ten thousand times the heat of its neighbours
       and one that flies through them do not stop the run.  Without gravity the momentum stays the same to 1e-13 and the sum of
       the kinetic and the internal energy to 1e-12.  The files are written at their times.  The bytes do not depend on the threads
       nor on a stop at a checkpoint; on a GPU they are the same on every path of the step, when the visit of the tree of the gravity
       has to be made again, and when the device leaves particles to the CPUs.  Where the lists of the short steps find no room the
       step is a usual one, and so are all the steps on a device without memory for these lists.  The CPUs end the steps that the device
       does not go on with, and after an error of the device they go on alone, with usual steps.  ``nfew = 0``, and ``nfew = -1``
       with few particles, give the bytes of a run without the option, and so does ``nfew`` where it cannot be used: with block
       steps, with ``nheatbal = 0``, in a relaxation, with ``hfloor`` and on a GPU in double precision.  Values out of the range
       are refused.
   * - ``hnewton``
     - An unrelaxed polytrope with ``hnewton = 3.d-4``: the smoothing lengths of the first step differ from
       those of the default by less than its tolerance (2e-6 of themselves), the energy moves as much, and
       the bytes are the same with 1 and 4 threads, on the CPUs and on the device; ``hnewton = 0`` gives the
       bytes of the default; values out of the range are refused.
   * - ``steep_step``
     - In a polytrope at rest one particle is made 200 times lighter and 3000 times hotter: it pushes its
       neighbours to the edge of its kernel and swings in the hole.  With ``cnsteep = 0.6`` the energy holds
       within 2e-2 with the three kernels, with ``cn1`` 0.3 and 0.4 and with ``nvpred`` 1 and 3; without it the
       energy is lost with each kernel.  A star with no such particle keeps the bytes of a run without the option;
       the bytes are the same with 1 and 3 threads.  With a GPU build the forces of the device hold the energy too,
       in double and in single precision, in as many steps.  Values that cannot be used are refused.
   * - ``point_mass``
     - With the tree (``ngravtree = 1`` and 2) the potential and the acceleration of a black
       hole at three radii from the centre of a star are the exact sums over the particles of the
       dump, with the same bytes for 1 and 4 threads; for a black hole inside the star they agree
       with ``ngravtree = 0``.
   * - ``guard_ngravprocs``
     - Asking for more gravity processes than there are GPUs is clamped rather
       than fatal.
   * - ``startfiles``
     - Bodies are read from the file names given in ``sph.input``, not from
       names compiled into the code.
   * - ``periodic``
     - A fully periodic box conserves momentum to round-off and energy closely,
       keeps every particle inside the box, and shows no density seam at its
       faces.
   * - ``periodic_block``
     - Block timesteps in a periodic box, with a hot half on shorter steps,
       give the same densities as shared timesteps to within 1% and keep
       every particle inside the box.
   * - ``guard_periodic``
     - A periodic box too small for the kernel (2h beyond half a period) stops
       the run with a message rather than missing neighbours.
   * - ``hdf5_dump``
     - With ``nhdf5=1`` the ``out*.h5`` snapshots hold exactly the numbers of
       the ``out*.sph`` ones, bit for bit, in every column and every entry of
       the header; with ``nhdf5=2`` the same files appear without
       ``out*.sph``; ``restartrad.sph`` stays native.  Skipped unless the
       build has HDF5 and ``h5py`` is installed.

Options::

   python3 tests/run_tests.py --list            # what exists
   python3 tests/run_tests.py virial energy     # named tests only
   python3 tests/run_tests.py --np 2            # fewer ranks
   python3 tests/run_tests.py --exe /path/to/..._sph   # skip the build
   python3 tests/run_tests.py --with-cpu        # also build the CPU version
   python3 tests/run_tests.py --quick           # smaller star, same assertions
   python3 tests/run_tests.py --hdf5            # build with make HDF5=1, so that hdf5_dump runs

Each build happens in a copy of the source under the suite's own scratch
directory, so a test run leaves the repository untouched.

Several tests compare runs with different numbers of OpenMP threads.  That
needs a build with ``OPENMP=1``: put it in the environment
(``OPENMP=1 python3 tests/run_tests.py``) or pass such an executable.  A build
without it, the default, has one thread per rank: those comparisons are then
between equal runs, or are skipped.

Adding a test
-------------

Write a function taking a context and returning a one-line description of what
it verified, raise ``Fail`` with the numbers when it does not hold, and add it to
the ``TESTS`` dictionary in ``tests/run_tests.py``.  Prefer an invariant that has
to be true over a value that happened to be produced.
