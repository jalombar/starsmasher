# StarSmasher test suite

Short runs that check StarSmasher against things that must be true, rather than
against stored output. A golden-file test tells you something changed; these
tell you whether the answer is *right*.

Each test states a physical or internal-consistency expectation and fails with
the numbers when it is not met.

## Running

```
python3 tests/run_tests.py                 # everything
python3 tests/run_tests.py --list          # what exists
python3 tests/run_tests.py virial energy   # named tests only
python3 tests/run_tests.py --np 2          # fewer MPI ranks
python3 tests/run_tests.py --hdf5          # build with make HDF5=1, so that hdf5_dump runs
```

By default the suite builds the code once into a scratch directory and reuses
it. Pass `--exe /path/to/..._sph` to test an executable you have already built.

Several tests compare runs with different numbers of OpenMP threads. That needs a
build with `OPENMP=1`: put it in the environment (`OPENMP=1 python3 tests/run_tests.py`)
or pass such an executable. A build without it, the default, has one thread per rank:
those comparisons are then between equal runs, or are skipped.

## The tests

| Name | Checks |
|---|---|
| `virial` | A relaxed n=1.5 polytrope satisfies `W = -3/(5-n) GM^2/R` and `U = -W/2`. |
| `energy` | Total energy is conserved over the run to within a tolerance. |
| `quiet` | A relaxed star stays put: kinetic energy stays negligible. |
| `ranks` | The answer does not depend on how many MPI ranks are used. |
| `cpu_gpu` | The CPU and GPU builds agree. |
| `block_cpu_gpu` | With block timesteps, where gravity is computed on the active particles only, the CPU and GPU builds agree. |
| `gpu_hilo` | GPU gravity with and without the float remainders of the positions (`ngravhilo`) agrees for a single star. |
| `gpu_tree` | The tree gravity on the GPU (`ngravtree=2`) agrees with the tree on the CPUs (`ngravtree=1`) for the same opening angle and leaf size: energies, accelerations and potentials of a relaxed star; a second GPU run divides most leaves in chunks (`STARSMASHER_TREE_HEAVY`, below), and a third one, equal to it, gives the same bytes. |
| `gravity_auto` | `ngravtree=-1` chooses the gravity from the number of particles, the threads, the ranks and the SPH, says so in `log0.sph`, and gives exactly the energies and dumps of the value it chose, set by hand.  GPU build: with `ngravtreeauto` written, the direct sum below it and the tree walked on the GPU from it up; with the default (`ngravtreeauto=-1`) the limits measured for the SPH that goes with the gravity (both automatic, `ngpusph` 0, 1, 3 and 7 written), with one star below and one above each limit; with three or more GPUs, 4 ranks (limit 99954 particles) and one rank with `ngpuperrank=4` (limit 9966; skipped on a machine with fewer than 4 GPUs), and `ngpuperrank=0` (not measured: the earlier limits); CPU build: the tree on the CPUs. |
| `gpu_sph` | `ngpusph=1` (the smoothing lengths, densities and neighbour lists on the GPU) gives exactly the bits of `ngpusph=0` (energies of every row, bytes of every dump), on one rank and on several; with `ngpusphcheck=1` the CPUs and the GPU agree particle by particle; the CPU build says it has no GPU code and gives the same bits. |
| `h_search` | The smoothing lengths are found from any guess: a star starts from a file whose smoothing lengths are up to 1e5 times too large or 1e12 times too small for some of the particles, or with a floor `hfloor` larger than some or all of them; the first step ends (it used to go on for ever), its smoothing lengths and densities are those of the right guesses to 1e-6, and the GPU gives the bytes of the CPUs. From a smoothing length of 0 (without gravity), or with fewer particles than `nnopt`, the run stops and says why. |
| `gpu_search` | Where the particles are far from even the search of the neighbours on the GPU, which 32 threads make together, gives the bits of the CPUs: a polytrope with one particle in 200 at 2 to 4 radii, one with 40, 150 and 400 particles drawn into three clumps, and a star of 300 particles, a few steps each: `ngpusph = 1` (and with `ngpusphcheck = 1`) against 0, and 7 (with the Verlet lists) against 3. |
| `gpu_many` | The particles with more than 128 candidates, which 32 threads of the GPU solve together: two snapshots with many of them (particles far from a star, whose spheres reach a good part of it, and three regions drawn together) run a few tens of steps with `ngpusph` 1, 3 and 7, with block steps, with two devices (`SPHGPU_NDEV`), with room for few of the lists or for none (`SPHGPU_MANYROOM`) and with the small margin of the search (`SPHGPU_MANYCAP`), each with `SPHGPU_NOMANY = 1` too, which leaves those particles to the CPUs: the energies and the dumps are the same bytes, and `log0.sph` counts the particles.  In single precision the room for the lists grows when they do not fit: the same dumps with a small room at the start, and for a star with 140 neighbours for each particle also with one thread, with `SPHGPU_NOKEEP = 1` and when a solve in the middle of the run finds no room (`SPHGPU_NOROOM`). |
| `gpu_forces` | `ngpusph=3` (the pair sums of the forces on the GPU too) agrees with `ngpusph=1` to the rounding of the sums, with shared and with block steps, on one rank and on several: energies of every row to one unit of the last digit that `energy0.sph` prints (7 digits), and with `ngpusphcheck=2` accelerations to 1e-12 and du/dt to 1e-10 of the largest; the CPU build says that it has no GPU code and gives the same bits; with `nintvar=1` the dumps have the same bytes with 1, 5 and 7 threads. |
| `gpu_ranks` | `ngpusphcheck=2` and `3` with more ranks than GPUs (`CUDA_VISIBLE_DEVICES=0`, 2 and 3 ranks): the ranks without a GPU of their own take part in the comparison of the forces, the run finishes (it used to hang) and agrees with `ngpusph=1` to 1e-9. |
| `gpu_resident` | `ngpusph=7` (the candidates of the smoothing-length search kept on the GPU between steps, Verlet lists, with a small margin so that they are built again in the run) gives exactly the bits of `ngpusph=3` (energies of every row, bytes of every dump), on one rank and on several, also with `ngpusphcheck=3`; the CPU build says that it has no GPU code and gives the same bits. |
| `gpu_mixed` | `ngpusphprec=1` (the terms of the pairs of the forces on the GPU in single precision, sums in double) stays within the tolerances: with `ngpusphcheck=2` the accelerations differ from the CPU's by less than 1e-4 and du/dt by less than 1e-3 of the largest at every step, and the energies of the run are within 1e-4 of those in double precision; the CPU build says that it has no GPU code and gives the same bits; with `ngpusphprec` 1 and 2 the particles after one step against double precision: `h` and `rho` to 2e-5, the acceleration and du/dt to 1e-4 of the largest, with several settings, particles with many candidates and two stars 1e4 apart, also with particles scattered around them; a star with `nnopt=13`, where the divisor of the correction for the smoothing length is nearly zero, keeps its energy as well as in double precision |
| `sph_auto` | `ngpusph=-1` chooses from the configuration (the CPU build 0; a GPU build with the tree on the GPU or on the CPUs 7; with the direct sum by threads per rank, particles and ranks), writes the choice and the reason in `log0.sph`, and gives exactly the bits of a run with the value it chose set by hand, on one rank and on several; the tests give each limit of the rule a star below it and a star above it, with 1, 16, 32 and 63 threads per rank (a build without OpenMP has one thread per rank: the cases that need more are skipped there), for the mid and the strong class of the GPU (`ngpuclass=1` and `2`, written, so that the cases hold on any machine) where the limit depends on it; with `ngpuclass=-1` the class that `log0.sph` says must agree with the number of multiprocessors it says it read, and `ngpuclass=3` is refused; the direct sum on three or more GPUs (4 ranks, one rank with `ngpuperrank=4`, skipped on a machine with fewer than 4 GPUs) is 7 and `ngpuperrank=0` (not measured) 1; and the cases decided by correctness: `nleafgrav>32`, `ngr=0`, a periodic box. |
| `vdotsm` | With `cn2` and `cn4` finite (so that `tstep` uses the smoothed accelerations of `vdotsm`, which sums over the neighbour lists on the CPU) `ngpusph=1` gives exactly the bits of `ngpusph=0` and `ngpusph=7` those of `ngpusph=3` (energies of every row, bytes of every dump, number of steps), on one rank and on several; the same run with the default `cn2` and `cn4` comes out different. |
| `autotune` | `tools/sph_autotune.py` tries the pairs of `ngravtree` and `ngpusph` on a run folder (GPU build: 0 and 2 with 0 and 7; CPU build: 0, 1 and 2, which it refuses), with a star, with the same star restarted from a dump (a folder with `restartrad.sph` and no `sph.init`) and with a periodic box where `ngpusph=7` is not done on the GPU (a folder with neither `sph.init` nor `restartrad.sph` stops the tool with exit code 2 and a message), with `ngpusph=3` written in `sph.input` (not among the candidates: it is added, and marked as the pair of the file) and with the pair of the file the only candidate (it is the one advised: "Nothing to change"); the advice is also tried on candidates with step times written in the test (the pair of the file is kept when it is equivalent to the fastest, it is always said how the pair of the file does, a difference below 10% with one repetition is said not to be sure) and the second measure of a candidate whose steps were not steady on runs with steps written in the test (only the second run counts when it is steady, both when it is not): the table has the expected candidates with the status the build must give them (measured, died, or changed by the code, with the reason from `log0.sph`), the choice of the automatic values is read from `log0.sph`, the advice is a pair that was measured, every file of the run folder (and the leftovers of an earlier run) is the same after, the work folder holds only the table, and no process is left. |
| `gpu_multidev` | The SPH and the forces with several devices for the rank, tried on one GPU with `SPHGPU_NDEV` (logical devices dealt out round the GPUs): with 1, 2 and 4 logical devices the run reaches the end, with `ngpusphcheck=2` accelerations to 1e-12 and du/dt to 1e-10 of the largest, and the energies of every row are those of one device to 1e-9; with 3 logical devices the dump and the energies do not depend on `SPHGPU_FLAGMOD` (the particles the CPU solves do not change how the forces are summed). |
| `guard_neighbors` | Exhausting the neighbour list stops the run with a message rather than corrupting memory. |
| `gpu_hostpath` | With one device and `ngpusph=7` the host side of a step does not change a bit: the results of the smoothing lengths copied in one piece or by chunks (`SPHGPU_SLOWDRAIN`), the velocities sent while the device solves or in the forces (`SPHGPU_NOEARLY`), the check that the CPU still holds what was sent (`SPHGPU_FECHECK`), particles left to the CPU (`SPHGPU_FLAGMOD` 7, 2 and 100) and the particles in ten chunks (`SPHGPU_CHUNK`): the energies of every row and the bytes of every dump are those of the default. |
| `gpu_integ` | With one device the device goes on by itself with the integration of the step (corrector, predictor of the next step with the dt from the candidates it sends, smoothing lengths of the next step) and no bit changes: `ngpusph` 7 and 3, by default, with `SPHGPU_NOINT`, with `SPHGPU_INTCHECK` and with particles left to the CPU (`SPHGPU_FLAGMOD`); with 7 and in a relaxation (`nrelax=1`) also with `SPHGPU_NOEOS`, `SPHGPU_GRAVFIRST`, `SPHGPU_TREESPLIT` 0 and 1, `SPHGPU_NOAHEAD`, `SPHGPU_NODTDEV`, `SPHGPU_DTWRONG` and `SPHGPU_FASTDP` 0 and 1; and with the gravity in the dt and every visit of the tree done again (`STARSMASHER_TREE_POOL`): the energies and the dumps are those of the step as it was, and `log0.sph` says that the device went on. |
| `gpu_rebuild` | `ngravrebuild = k` makes the structure of the gravity tree every `k` steps: an unrelaxed polytrope with the tree on the GPU gives the bytes of the default with `k = 1`; with `k = 4` the energy stays close to that of `k = 1`, the bytes are the same with 4 threads and with `ngravoverlap` 0 and 1, `log0.sph` counts the steps that kept the structure, a run that starts from the checkpoint of step 1000 gives the last dump of the run that went on (`k` 1 and 3), `-1` gives the bytes of 16 and says so in `log0.sph`, and 0 and 17 are refused. |
| `gravity_device` | The device makes the particles of the visit of the gravity tree from what it holds: an unrelaxed polytrope gives the bytes of the run with `SPHGPU_NOTREESRC` (the CPUs make them), with 1 and 4 threads, with the construction of the tree never or always interrupted (`SPHGPU_TREESPLIT`), with `ngravorder = 4`, `ngravrebuild = 4` and `ngravevery = 4`, with particles left to the CPU, with heavy leaves and in a relaxation, and `log0.sph` counts the visits made so; with a point particle, block steps or two devices there are none, and the bytes are the same. |
| `gpu_direct` | With one device the results go straight to the arrays of the CPU: an unrelaxed polytrope gives the bytes of `SPHGPU_NODIRECT = 1` with 1 and 4 threads, with `ngravorder = 4`, `ngravrebuild`, `nvpred` 2 and 3 and `hnewton`, with the forces in single precision, with particles left to the CPU, with the switches of the step (`SPHGPU_FASTDP`, `_NOAHEAD`, `_NODTDEV`, `_DTWRONG`, `_TREESPLIT`), in a relaxation, with visits of the gravity that are done again and with a point particle; `log0.sph` counts the steps, and there are none where it cannot be done. |
| `gpu_state` | The CPU takes the particles of the next step from the device: the energies, the dumps, the checkpoint and the lines of `log0.sph` about the particles are those of `SPHGPU_NOSTATE = 1`, in the cases of `gpu_direct`, with a dump every 7 steps and across a checkpoint; `log0.sph` counts the steps. |
| `gpu_devtree` | `ngravdevtree = 1`, the tree of the gravity made by the GPU: its accelerations have an error less than twice the one of the tree of the CPUs, against the direct sum, with `ngravorder` 3 and 4; an unrelaxed polytrope gives the same bytes with 1 and 4 threads, whatever goes back to the CPUs (`SPHGPU_GRAVFIRST`, `_NODIRECT`, `_NOSTATE`, `_NOINT`, `_NOAHEAD`, `_NOGRAVAHEAD`, `_NOKEEP`, `_NOSTART`, `_DTWRONG`), with room for too few nodes (`STARSMASHER_TREE_NODES`) or for no heavy leaves (`STARSMASHER_TREE_POOL`), in a relaxation and with a point particle; with room for few entries in the stack of the visits (`STARSMASHER_TREE_STACK`) it gives those of the longer stack.  With `ngravrebuild` 4 and 16 the order of the particles is held between two steps that make it: other bytes, the same for all those paths, and the same energy; `-1` is 16.  A run started from the checkpoint gives the last dump of the one that went on, with `ngravrebuild` 1 and 3.  Where the CPUs make the tree the bytes are those of `ngravdevtree = 0`, and a line of the log says it. |
| `gpu_keep` | The particles stay on the GPU from one step to the next (`ngpusphprec` 1 or 2 with `ngravdevtree = 1`): the dumps and the checkpoint are the bytes of `SPHGPU_NOKEEP = 1`, and the numbers of the energy file the same but for the last digit of a sum; so again with NaN in the arrays that the CPU is not to read (`SPHGPU_KEEPCHECK = 1`) and with the sums made by the CPU too (2).  With a dump every 7 steps, across a checkpoint, in a relaxation, with particles left to the CPU, also when a solve is made again because its lists found no room, with a wrong dt now and then, with a tree made again, and with the gravity found every few steps (`ngravevery`). |
| `gpu_error` | an error of the GPU in the middle of a run (`SPHGPU_ERROR`, in the forces or in the smoothing lengths): the CPUs go on, `log0.sph` says so, and the steps, the energies and the last positions are those of the run without it but for the rounding; also with the tree of the gravity made by the GPU and in single precision |
| `gpu_late` | each stream of the GPU made late in turn by a library that is loaded before the program (`late_streams.cpp`), and all of them: the same bytes |
| `gravity_every` | `ngravevery=k` finds the gravity in one step of every `k` at most and predicts it in the others: `k=1` gives the bytes of the default, `k=4` keeps the energy to 1e-3 and gives the same bytes with 4 threads and on every path of the step, two stars that pass each other end where they do with `k=1`, two that meet at a high speed keep the energy though the step falls by hundreds of times, a smaller `gravevtol` finds it more often, a restart from the checkpoint gives the last dump of the run that went on, a black hole that swallows gas keeps energy and velocity, block steps turn it off, and bad values are refused. |
| `gravity_balance` | `ngravbal=1` takes the net force and torque of a tree's gravity away: a star that turns and moves keeps its momentum and angular momentum to less than a twentieth of the change without the option, with the same energy; the bytes are the same with 1 and 3 threads and whoever integrates, with the trees of the CPUs and of the GPU, in double and single precision, with `ngravevery` and `ngravrebuild`, in a relaxation, with particles left to the CPUs and with a point particle; a restart gives the last dump of the run that went on; with the direct sum, block steps and two ranks it is off and `log0.sph` says so |
| `velocity_prediction` | `nvpred=2` and `3` predict the velocities at the half step from the last two or three accelerations: two unrelaxed polytropes collide with an energy error at least three times smaller than with `nvpred=1`, with the same bytes for 1 and 4 threads and on every path of the step, a restart from the checkpoint gives the last dump of the run that went on, block steps turn it off, and bad values are refused. |
| `gravity_order` | The accelerations and potentials of the gravity tree against the direct sum, from one snapshot with some particles far from the star: `ngravorder=3` gives the bytes of the default, the errors of `ngravorder=4` are at most half of those of 3 at `treeacc=0.45` and a quarter at 0.25, and at 0.60 they are near those of 3 at 0.45, the tree on the GPU agrees with the one on the CPUs, and other values are refused. |
| `hnewton` | `hnewton=3.d-4` ends the solve of the smoothing lengths at a longer Newton step: they differ from those of the default by less than its tolerance, with the same bytes for 1 and 4 threads, on the CPUs and on the device; `hnewton=0` gives the bytes of the default. |
| `fast_settings` | `nfast=1` gives the bytes of the settings for shorter runs written one by one, also with some of them written besides it, which then win, and with block steps. |
| `steep_step` | `cnsteep=0.6d0` keeps the energy of a run with a light particle much hotter than its neighbours, which without it is lost, with the three kernels, `cn1=0.3` and 0.4, `nvpred` 1 and 3, on the CPUs and on the device; a star with no such particle keeps its bytes. |
| `heat_balance` | `nheatbal=1`: without gravity the kinetic and the internal energy together stay the same to 1e-12, with the three kernels, `cn1` up to 0.5, `nvpred` 1 to 3, two ranks, and on the device; with a light hot particle the energy holds at least three times better than without the option; in a hot bubble that flies apart the internal energy stays positive; the bytes do not depend on the threads nor on a stop; block steps and `nintvar=1` turn it off. |
| `tied_particles` | `ntie = 256`: with light hot particles the run needs fewer steps and keeps the energy; momentum and, without gravity, K+U to the last digits; the same bytes with any number of threads, after a stop, and on every path of the device; two and three ranks; off where it cannot be used |
| `few_steps` | `nfew`: with light hot particles that make short steps of their own the run needs fewer steps and keeps the energy, also in two encounters; momentum and, without gravity, K+U to the last digits; the files at their times; the same bytes with any number of threads, after a stop, and on every path of the device; usual steps where the lists, or the memory of the device, have no room; the CPUs end the steps that the device does not go on with, and go on alone after an error of the device; off where it cannot be used |
| `point_mass` | With the tree (`ngravtree=1` and `2`) the potential and the acceleration of a black hole near a star are the exact sums over the particles, and inside the star those of `ngravtree=0`. |
| `guard_ngravprocs` | Asking for more gravity processes than there are GPUs is clamped, not fatal. |
| `startfiles` | Bodies are read from the file names given in `sph.input`, not from names compiled into the code. |
| `periodic` | A fully periodic box conserves momentum and energy and has no density seam at its faces. |
| `periodic_block` | Block timesteps in a periodic box agree with shared ones and keep every particle in the box. |
| `guard_periodic` | A periodic box too small for the kernel stops the run with a message. |
| `hdf5_dump` | `nhdf5=1` writes an `out*.h5` that equals `out*.sph` bit for bit, and `nhdf5=2` the same files without `out*.sph`. Skipped unless the build has HDF5 (`make HDF5=1`, or `--hdf5`) and `h5py` is installed. |

The last four exist because each corresponds to a real defect: results that
depended on rank count, a CPU/GPU disagreement, an unbounded write past the end
of an array, and a segfault when `ngravprocs` exceeded the GPU count.

## Running the suite with another solver

`STARSMASHER_TEST_EXTRA` adds entries to the namelist of every run, separated by
commas; the entries a test sets itself win. For example

```
STARSMASHER_TEST_EXTRA="ngravtree=1,treeacc=0.45" python3 tests/run_tests.py
```

runs the whole suite with the gravity tree on the CPUs. The reference values and
the tolerances of the tests do not change, so this checks that the other solver
passes the same physical and consistency tests as the default one. The
exceptions are `ngravtree=2` and `ngravtree=-1`: the GPU build then runs the tree on
the GPU (with `-1`, below `ngravtreeauto`, the direct sum) and the CPU build the tree on
the CPUs, and `cpu_gpu` and `block_cpu_gpu` compare the two builds with the limits 5e-6
and 2e-4 instead of 1e-6 and 1e-5 (the worst differences measured, with the star of 2000
and of 10000 particles, are 1.2e-6 and 5.6e-5).

`STARSMASHER_TEST_EXTRA="nfast=1"` runs the suite with the settings for shorter runs.
Some tests cannot be made with them: those that compare an option with the default,
those whose run without an option has to go wrong, and those that ask for what these
settings do not promise (limits of the differences of rounding that were measured with
the default steps, the exact pull on a black hole in every step). The list `ALONE` of
`run_tests.py` names them. They run as they do without it. Those of the list `DOUBLE`
compare the SPH of the GPU with that of the CPUs to the last bits and get double
precision and the tree of the CPUs too.

## Environment variables of the tests

`STARSMASHER_TEST_EXTRA` is described above. `STARSMASHER_TREE_HEAVY` is read by the
tree gravity on the GPUs (`ngravtree=2`): the number of entries of the list of near
leaves above which a leaf is divided in chunks (768 by default). The `gpu_tree` test
sets it to 24 for its second GPU run, so that most leaves of its small star take the
path of the leaves with a very long list, which an ordinary model never takes.
