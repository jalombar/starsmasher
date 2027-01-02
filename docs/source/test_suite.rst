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
       :math:`W = -\frac{3}{5-n}\frac{GM^2}{R}`, and :math:`U = -W/2`, also when
       the entropy is the variable (``nintvar = 1``).
   * - ``energy``
     - Total energy is conserved through the run.
   * - ``energy_watch``
     - The line about the total energy at the end of a run has the numbers of
       ``energy0.sph``, for a star, for one that flies so fast that its total energy
       is nearly zero, and after a relaxation; and a star whose steps are much too
       long has the warning, once, at the first row beyond a percent.
   * - ``h_search``
     - The smoothing lengths are found from any guess: a star starts from a file
       whose smoothing lengths are up to 1e5 times too large or 1e12 times too
       small for some of the particles, or with a floor ``hfloor`` larger than
       some or all of them.  The first step ends (it used to go on for ever), and
       its smoothing lengths and densities are those of the right guesses to
       1e-6.  From a smoothing length of 0 (without gravity), or with fewer
       particles than ``nnopt``, the run stops and says why.
   * - ``quiet``
     - A relaxed star stays put: kinetic energy remains negligible.
   * - ``held_pair``
     - The particles of a held pair of two equal stars (``nrelax=2``) keep
       their velocities from one step to the next, in the three directions.
   * - ``binary_single``
     - ``iname='bps'`` starts the binary and the third star with the velocities
       asked for (tilted orbit, moving centres of mass), and a restart of a
       ``hyp`` run keeps its velocities: no rigid rotation is left over from the
       ``omega2`` of a start file.
   * - ``ranks``
     - The answer does not depend on how many MPI ranks are used.
   * - ``relax_ranks``
     - A relaxation gives the same star on one rank and on several where it uses
       the density outside the forces: with a negative ``trelax``, whose drag
       goes with the density, and for two equal stars held at one separation,
       whose particles are averaged in pairs.  With the negative ``trelax`` it
       is also the same bytes on 1, 5 and 7 threads.
   * - ``cpu_gpu``
     - The CPU and GPU builds agree.
   * - ``block_cpu_gpu``
     - With block timesteps, where gravity is computed on the active particles
       only, the CPU and GPU builds agree.
   * - ``block_eat``
     - With block timesteps and a black hole that swallows gas (``reat>0``), a star
       passing close to it loses the same number of particles as with shared steps,
       and the black hole's position and velocity and the total energy, with what
       was swallowed, agree.
   * - ``restart_relax``
     - A relaxation with ``trelax=0`` and ``treloff=0`` restarted before
       ``treloff`` goes on with the same drag timescale and switches the drag
       off at the same time; restarted after it, it stays without drag.
   * - ``restart_jump``
     - A restart does not repeat a jump that was made, makes one still pending or newly
       set later than ``t``, and leaves ``tjumpahead`` at its default otherwise.
   * - ``restart_nintvar``
     - With ``nintvar=12``, restarts from dumps written before and after the switch
       to ``u``, also in the step of the switch, convert it once in all.
   * - ``jump_time``
     - After a jump ahead ``t`` is again half a time step ahead of the positions.
   * - ``restart_binary``
     - A corotating binary of two equal stars, detached or in contact, is
       restarted with the particles of each star told apart as before and the
       same separation.
   * - ``gpu_hilo``
     - GPU gravity with and without the float remainders of the positions
       (``ngravhilo``) agrees for a single star.
   * - ``gpu_tree``
     - The tree gravity on the GPU (``ngravtree = 2``) agrees with the tree on
       the CPUs (``ngravtree = 1``) for the same opening angle and leaf size:
       energies, accelerations and potentials of a relaxed star; a second GPU run
       has the threshold of the leaves with a very long list so low that most
       leaves are divided in chunks.
   * - ``gravity_auto``
     - ``ngravtree = -1`` chooses the gravity from the number of particles (the
       direct sum below ``ngravtreeauto`` and the tree on the GPU from it up with
       a GPU, the direct sum at any size in the Metal build, whose library cannot
       walk the tree, the tree on the CPUs in the CPU build), writes the choice in
       ``log0.sph``, and gives exactly the energies of the value it chose, set by
       hand.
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
   * - ``notfinite``
     - A NaN or an infinity in the state stops the run at once, with a message
       and an error code, before any file is written; so do a step of zero and one that is lost
       in the last digit of the time.
   * - ``hdf5_dump``
     - With ``nhdf5=1`` the ``out*.h5`` snapshots hold exactly the numbers of
       the ``out*.sph`` ones, bit for bit, in every column and every entry of
       the header; with ``nhdf5=2`` the same files appear without
       ``out*.sph``; ``restartrad.sph`` stays native.  Skipped unless the
       build has HDF5 and ``h5py`` is installed.
   * - ``restart_dtout``
     - A run resumed with another ``dtout`` writes its next snapshot at the next
       multiple of it, with the right number, and says so when that file exists.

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

Adding a test
-------------

Write a function taking a context and returning a one-line description of what
it verified, raise ``Fail`` with the numbers when it does not hold, and add it to
the ``TESTS`` dictionary in ``tests/run_tests.py``.  Prefer an invariant that has
to be true over a value that happened to be produced.
