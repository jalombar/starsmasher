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

## The tests

| Name | Checks |
|---|---|
| `virial` | A relaxed n=1.5 polytrope satisfies `W = -3/(5-n) GM^2/R` and `U = -W/2`. |
| `energy` | Total energy is conserved over the run to within a tolerance. |
| `h_search` | The smoothing lengths are found from any guess: a star starts from a file whose smoothing lengths are up to 1e5 times too large or 1e12 times too small for some of the particles, or with a floor `hfloor` larger than some or all of them; the first step ends (it used to go on for ever), its smoothing lengths and densities are those of the right guesses to 1e-6, and the GPU gives the bytes of the CPUs. From a smoothing length of 0 (without gravity), or with fewer particles than `nnopt`, the run stops and says why. |
| `quiet` | A relaxed star stays put: kinetic energy stays negligible. |
| `start_kernel` | A run that starts from files made with another smoothing kernel warns and names it; with the right one it says nothing. |
| `held_pair` | The particles of a held pair of two equal stars (`nrelax=2`) keep their velocities from one step to the next, in the three directions. |
| `binary_single` | `iname='bps'` starts the binary and the third star with the velocities asked for (tilted orbit, moving centres of mass; two stars made from the same model, in the xy plane, in both directions), and a restart of a `hyp` run keeps its velocities: no rigid rotation is left over from the `omega2` of a start file. |
| `ranks` | The answer does not depend on how many MPI ranks are used. |
| `thread_warning` | A run with more OpenMP threads than CPUs says so, on the standard error and in `log0.sph`, and gives the same energies. Skipped unless the build has OpenMP. |
| `relax_ranks` | A relaxation gives the same star on one rank and on several where it uses the density outside the forces: with a negative `trelax`, whose drag goes with the density, and for two equal stars held at one separation, whose particles are averaged in pairs. With the negative `trelax` it is also the same bytes on 1, 5 and 7 threads. |
| `col_file` | The text files `col*.sph` of a relaxation have a line of 16 numbers for each particle, those of the snapshot in the format `g15.7`, and the same bytes with 1, 3 and 8 threads (in a build with `OPENMP=1`: without it there is one thread). |
| `cpu_gpu` | The CPU and GPU builds agree. |
| `restart_jump` | A restart does not repeat a jump ahead that was made, makes one still to come, and leaves `tjumpahead` at its default otherwise. |
| `restart_nintvar` | With `nintvar=12`, restarts from dumps written before and after the switch to `u`, also in the step of the switch, convert it once in all. |
| `jump_time` | After a jump ahead `t` is again half a time step ahead of the positions. |
| `block_cpu_gpu` | With block timesteps, where gravity is computed on the active particles only, the CPU and GPU builds agree. |
| `block_eat` | With block timesteps and a black hole that swallows gas (`reat>0`), a star passing close to it loses the same number of particles as with shared steps, and the black hole's position and velocity and the total energy, with what was swallowed, agree. |
| `block_potential` | With block timesteps every snapshot holds the potential of every particle, also the first one of a run and the one written again after a restart. |
| `restart_relax` | A relaxation with `trelax=0` and `treloff=0` that is restarted keeps its drag schedule before `treloff`, and stays without drag after it. |
| `restart_binary` | A restarted corotating binary of two equal masses finds the particles of each star, holds the separation and goes on with the bits of the first run. |
| `gpu_hilo` | GPU gravity with and without the float remainders of the positions (`ngravhilo`) agrees for a single star. |
| `gpu_tree` | The tree gravity on the GPU (`ngravtree=2`) agrees with the tree on the CPUs (`ngravtree=1`) for the same opening angle and leaf size: energies, accelerations and potentials of a relaxed star; a second GPU run divides most leaves in chunks (`STARSMASHER_TREE_HEAVY`, below), and a third one, equal to it, gives the same bytes. |
| `gravity_auto` | `ngravtree=-1` chooses the gravity from the number of particles (GPU build: the direct sum below `ngravtreeauto`, the tree walked on the GPU from it up; Metal build: the direct sum at any size, since its library cannot walk the tree; CPU build: the tree on the CPUs), says so in `log0.sph`, and gives exactly the energies of the value it chose, set by hand. |
| `gravity_balance` | `ngravbal = 1` removes the net force and torque of the gravity tree: for a star that turns and moves, the momentum and the angular momentum change by less than a twentieth of what they change without it, and the energy is conserved as well; the bytes do not depend on the number of threads or on which of the CPUs and the GPU advances the particles, and are the same for a run started from the checkpoint; it works with two and three ranks too; with the direct sum and block steps it is off, and `log0.sph` says so. |
| `gpu_sph` | `ngpusph=1` (the smoothing lengths, densities and neighbour lists on the GPU) gives exactly the bits of `ngpusph=0` (energies of every row, bytes of every dump), on one rank and on several; with `ngpusphcheck=1` the CPUs and the GPU agree particle by particle; the CPU build says it has no GPU code and gives the same bits. |
| `gpu_search` | The search for the neighbors on the GPU gives the bits of the CPUs where the spacing of the particles is very uneven: a polytrope with some particles at 2 to 4 radii, one with four dense clumps, and a star of only 300 particles. With `ngpusph = 7` the bits are those of `ngpusph = 3`. |
| `gpu_many` | Particles with too many candidates for one thread, which 32 threads of the GPU solve together: with `ngpusph` of 1, 3 and 7, block steps, two logical GPUs, and room for few of their lists or for none (`SPHGPU_MANYROOM`), and with a second search in a smaller radius (`SPHGPU_MANYCAP`), the energies and the dumps are the same bytes as when the CPUs solve them (`SPHGPU_NOMANY = 1`). In single precision the room for the lists grows when they do not fit, and the dumps are the same. |
| `gpu_forces` | `ngpusph=3` (the pair sums of the forces on the GPU too) agrees with `ngpusph=1` to the rounding of the sums, with shared and with block steps, on one rank and on several: energies of every row to one unit of the last digit that `energy0.sph` prints (7 digits), and with `ngpusphcheck=2` accelerations to 1e-12 and du/dt to 1e-10 of the largest; the CPU build says that it has no GPU code and gives the same bits. |
| `gpu_ranks` | `ngpusphcheck=2` and `3` with more ranks than GPUs (`CUDA_VISIBLE_DEVICES=0`, 2 and 3 ranks): the ranks without a GPU of their own take part in the comparison of the forces, the run finishes (it used to hang) and agrees with `ngpusph=1` to 1e-9. |
| `gpu_resident` | `ngpusph=7` (the candidates of the smoothing-length search kept on the GPU between steps, Verlet lists, with a small margin so that they are built again in the run) gives exactly the bits of `ngpusph=3` (energies of every row, bytes of every dump), on one rank and on several, also with `ngpusphcheck=3`; the CPU build says that it has no GPU code and gives the same bits. |
| `gpu_mixed` | `ngpusphprec=1` (the forces of the SPH on the GPU in single precision) stays within the tolerances: with `ngpusphcheck=2` the accelerations differ from the CPU's by less than 1e-4 and du/dt by less than 1e-3 of the largest at every step, and the energies of the run are within 1e-4 of those in double precision; the CPU build says that it has no GPU code and gives the same energies; with `ngpusphprec` 1 and 2 the particles after one step against double precision: `h` and `rho` to 2e-5, the acceleration and du/dt to 1e-4 of the largest, with several settings, particles with many candidates and two stars 1e4 apart, also with particles scattered around them; a star with `nnopt=13`, where the divisor of the correction for the smoothing length is nearly zero, keeps its energy as well as in double precision |
| `sph_auto` | `ngpusph=-1` chooses from the configuration (the CPU build 0, a GPU build with the tree on the CPUs 7, with the direct sum by threads and particles), writes the choice and the reason in `log0.sph`, and gives exactly the bits of a run with the value it chose set by hand, on one rank and on several. |
| `vdotsm` | With `cn2` and `cn4` finite (so that `tstep` uses the smoothed accelerations of `vdotsm`, which sums over the neighbour lists on the CPU) `ngpusph=1` gives exactly the bits of `ngpusph=0` and `ngpusph=7` those of `ngpusph=3` (energies of every row, bytes of every dump, number of steps), on one rank and on several; the same run with the default `cn2` and `cn4` comes out different. |
| `autotune` | `tools/sph_autotune.py` tries the pairs of `ngravtree` and `ngpusph` on a run folder (GPU build: 0 and 2 with 0 and 7; CPU build: 0, 1 and 2, which it refuses), with a star, with the same star restarted from a dump (a folder with `restartrad.sph` and no `sph.init`) and with a periodic box where `ngpusph=7` is not done on the GPU (a folder with neither `sph.init` nor `restartrad.sph` stops the tool with exit code 2 and a message), with `ngpusph=3` written in `sph.input` (not among the candidates: it is added, and marked as the pair of the file) and with the pair of the file the only candidate (it is the one advised: "Nothing to change"); the advice is also tried on candidates with step times written in the test (the pair of the file is kept when it is equivalent to the fastest, it is always said how the pair of the file does, a difference below 10% with one repetition is said not to be sure) and the second measure of a candidate whose steps were not steady on runs with steps written in the test (only the second run counts when it is steady, both when it is not): the table has the expected candidates with the status the build must give them (measured, died, or changed by the code, with the reason from `log0.sph`), the choice of the automatic values is read from `log0.sph`, the advice is a pair that was measured, every file of the run folder (and the leftovers of an earlier run) is the same after, the work folder holds only the table, and no process is left. |
| `gpu_multidev` | The SPH and the forces with several devices for the rank, tried on one GPU with `SPHGPU_NDEV` (logical devices dealt out round the GPUs): with 1, 2 and 4 logical devices the run reaches the end, with `ngpusphcheck=2` accelerations to 1e-12 and du/dt to 1e-10 of the largest, and the energies of every row are those of one device to 1e-9; with 3 logical devices the dump and the energies do not depend on `SPHGPU_FLAGMOD` (the particles the CPU solves do not change how the forces are summed). |
| `guard_neighbors` | Exhausting the neighbour list stops the run with a message rather than corrupting memory. |
| `gpu_hostpath` | With one device and `ngpusph=7` the host side of a step does not change a bit: the results of the smoothing lengths copied in one piece or by chunks (`SPHGPU_SLOWDRAIN`), the velocities sent while the device solves or in the forces (`SPHGPU_NOEARLY`), the check that the CPU still holds what was sent (`SPHGPU_FECHECK`), particles left to the CPU (`SPHGPU_FLAGMOD` 7, 2 and 100) and the particles in ten chunks (`SPHGPU_CHUNK`): the energies of every row and the bytes of every dump are those of the default. |
| `gpu_integ` | With one device the device goes on by itself with the integration of the step (corrector, predictor of the next step with the dt from the candidates it sends, smoothing lengths of the next step) and no bit changes: `ngpusph` 7 and 3, by default, with `SPHGPU_NOINT`, with `SPHGPU_INTCHECK` and with particles left to the CPU (`SPHGPU_FLAGMOD`); with 7 and in a relaxation (`nrelax=1`) also with `SPHGPU_NOEOS`, `SPHGPU_GRAVFIRST`, `SPHGPU_TREESPLIT` 0 and 1, `SPHGPU_NOAHEAD`, `SPHGPU_NODTDEV`, `SPHGPU_DTWRONG` and `SPHGPU_FASTDP` 0 and 1; and with the gravity in the dt and every visit of the tree done again (`STARSMASHER_TREE_POOL`): the energies and the dumps are those of the step as it was, and `log0.sph` says that the device went on. |
| `gpu_rebuild` | `ngravrebuild = k` makes the structure of the gravity tree every `k` steps: an unrelaxed polytrope with the tree on the GPU gives the bytes of the default with `k = 1`; with `k = 4` the energy stays close to that of `k = 1`, the bytes are the same with 4 threads and with `ngravoverlap` 0 and 1, `log0.sph` counts the steps that kept the structure, a run that starts from the checkpoint of step 1000 gives the last dump of the run that went on (`k` 1 and 3), `-1` gives the bytes of 16 and says so in `log0.sph`, and 0 and 17 are refused. |
| `gravity_device` | The GPU prepares the particles for the gravity tree from what it already holds: the bytes are those of `SPHGPU_NOTREESRC = 1` (the CPUs prepare them), with several options of the gravity, in a relaxation and with particles left to the CPUs; with a point particle, block steps or two GPUs the CPUs do it, and `log0.sph` counts the steps. |
| `gpu_direct` | The GPU writes its results directly into the arrays of the CPU code: the bytes are those of `SPHGPU_NODIRECT = 1`, with several options of the gravity and of the time step, in a relaxation, with particles left to the CPUs and with a point particle. |
| `gpu_state` | The CPUs take the advanced particles from the GPU: the energies, the dumps, the checkpoint and the lines of `log0.sph` about the particles are those of `SPHGPU_NOSTATE = 1`, in cases like those of `gpu_direct`. |
| `gpu_devtree` | `ngravdevtree = 1`, the gravity tree built by the GPU: against the direct sum its errors are less than twice those of the tree of the CPUs, with `ngravorder` of 3 and 4; the bytes do not depend on the number of threads, on what is sent back to the CPUs, or on the memory for the tree; a run started from a checkpoint gives the last dump of the one that went on, also with `ngravrebuild = 3`; where the CPUs build the tree the bytes are those of `ngravdevtree = 0`, and `log0.sph` says so. |
| `gpu_keep` | The particles stay on the GPU from one step to the next: the dumps and the checkpoint are the bytes of `SPHGPU_NOKEEP = 1`, also when the arrays that the CPUs should not read are filled with NaN (`SPHGPU_KEEPCHECK = 1`), across a checkpoint, in a relaxation, with particles left to the CPUs, and when a step or a list has to be made again. |
| `gpu_error` | After an error of the GPU in the middle of a run (`SPHGPU_ERROR`) the CPUs go on, `log0.sph` says so, and the results are those of the run without the error except for roundoff. |
| `gpu_late` | The bytes do not change when one of the streams of the GPU, or all of them, are late: a library that is loaded before the program (`late_streams.cpp`) delays them. |
| `gravity_every` | `ngravevery = k` calculates the gravity at most once every `k` steps and predicts it in between: `k = 1` gives the bytes of the default; with a larger `k` the energy is conserved to 1e-3, and the bytes do not depend on the number of threads or on which of the CPUs and the GPU advances the particles; a smaller `gravevtol` calculates it more often; a run started from a checkpoint gives the last dump of the one that went on; the energy is conserved too when a black hole swallows gas; block steps turn it off. Two stars that pass each other end where they do with `k = 1`, and two that meet at a high speed conserve the energy, although the time step becomes hundreds of times shorter. |
| `velocity_prediction` | `nvpred` 2 and 3 predict the velocities from the last two or three accelerations: in a collision of two polytropes the energy error is at least three times smaller than with `nvpred = 1`; the bytes do not depend on the number of threads or on which of the CPUs and the GPU advances the particles; a run started from a checkpoint gives the last dump of the one that went on; block steps turn it off. |
| `gravity_order` | The accelerations and potentials of the gravity tree against the direct sum, for a star with some particles far from it: the errors with `ngravorder = 4` are at most half of those with 3 for `treeacc = 0.45` and a quarter for 0.25; the tree on the GPU agrees with the one on the CPUs; `ngravorder = 3` gives the bytes of the default. |
| `hnewton` | With `hnewton = 3.d-4` the smoothing lengths differ from those of the default by less than the tolerance of the default, with the same bytes for any number of threads, on the CPUs and on the GPU; `hnewton = 0` gives the bytes of the default. |
| `steep_step` | `cnsteep = 0.6` keeps the energy of a run with a light particle that is much hotter than its neighbors, which without it is not conserved, with the three kernels, on the CPUs and on the GPU; a star without such a particle keeps its bytes. |
| `heat_balance` | With `nheatbal = 1` and no gravity, the sum of the kinetic and internal energies is constant to 1e-12 (1e-6 on the GPU in single precision), with the three kernels, on one rank and on two; with a light hot particle the energy is conserved at least three times better than without it; the internal energy stays positive in a hot bubble that expands; block steps and `nintvar = 1` turn it off. |
| `tied_particles` | With `ntie = 256` a run with light hot particles needs fewer steps and conserves the energy; the momentum and, without gravity, the energy are constant to rounding errors; the bytes do not depend on the number of threads or on which of the CPUs and the GPU advances the particles; it works on two and three ranks, and it is off where it cannot be used. |
| `point_mass` | With the tree (`ngravtree` 1 and 2) the potential and the acceleration of a black hole near a star are the exact sums over the particles, and inside the star they are those of `ngravtree = 0`. |
| `guard_ngravprocs` | Asking for more gravity processes than there are GPUs is clamped, not fatal. |
| `startfiles` | Bodies are read from the file names given in `sph.input`, not from names compiled into the code. |
| `periodic` | A fully periodic box conserves momentum and energy and has no density seam at its faces. |
| `visible_gpus` | The GPUs counted are those `CUDA_VISIBLE_DEVICES` leaves to the run, not all those of the node. |
| `periodic_block` | Block timesteps in a periodic box agree with shared ones and keep every particle in the box. |
| `guard_periodic` | A periodic box too small for the kernel stops the run with a message. |
| `guard_room` | A checkpoint or a start file with more particles than the executable has room for (`NMAX`), or an empty one, stops the run with a message and an error code. |
| `notfinite` | A NaN or an infinity in the state stops the run at once, with a message and an error code, before any file is written; so do a step of zero and one that is lost in the last digit of the time. |
| `checkpoint` | A checkpoint or a snapshot that cannot be written, also because the disk is full, stops the run with an error, leaves the checkpoint written before and no half snapshot. |
| `hdf5_dump` | `nhdf5=1` writes an `out*.h5` that equals `out*.sph` bit for bit, and `nhdf5=2` the same files without `out*.sph`. Skipped unless the build has HDF5 (`make HDF5=1`, or `--hdf5`) and `h5py` is installed. |
| `restart_dtout` | A run resumed with another `dtout` writes its next snapshot at the next multiple of it, and warns before it writes over older files. |
| `run_numbers` | The eleventh start in a directory writes `energy10.sph` and `log10.sph`, ends, and leaves the older files as they are. |
| `eat_file` | With `reat` positive the records of the swallowed particles are in `eat0.sph` when `sph.opacity` or `sph.eos` is read too, and the table is left as it was. |

The last four exist because each corresponds to a real defect: results that
depended on rank count, a CPU/GPU disagreement, an unbounded write past the end
of an array, and a segfault when `ngravprocs` exceeded the GPU count.

## Running the suite with another solver

`STARSMASHER_TEST_EXTRA` adds entries to the namelist of every run, separated by
commas; the entries a test sets itself win. For example

```
STARSMASHER_TEST_EXTRA="ngravtree=1,treeacc=0.3" python3 tests/run_tests.py
```

runs the whole suite with the gravity tree on the CPUs. The reference values and
the tolerances of the tests do not change, so this checks that the other solver
passes the same physical and consistency tests as the default one. The
exceptions are `ngravtree=2` and `ngravtree=-1`: the GPU build then runs the tree on
the GPU (with `-1`, below `ngravtreeauto`, the direct sum) and the CPU build the tree on
the CPUs, and `cpu_gpu` and `block_cpu_gpu` compare the two builds with the limits 5e-6
and 2e-4 instead of 1e-6 and 1e-5 (the worst differences measured, with the star of 2000
and of 10000 particles, are 1.2e-6 and 5.6e-5).

## Environment variables of the tests

`STARSMASHER_TEST_EXTRA` is described above. `STARSMASHER_TREE_HEAVY` is read by the
tree gravity on the GPUs (`ngravtree=2`): the number of entries of the list of near
leaves above which a leaf is divided in chunks (768 by default). The `gpu_tree` test
sets it to 24 for its second GPU run, so that most leaves of its small star take the
path of the leaves with a very long list, which an ordinary model never takes.
