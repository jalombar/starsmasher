# A fast collision on a GPU

Two stars like the Sun, of 100,000 particles each, meet on a parabolic orbit.  With the settings of this folder the collision takes 4.5 s on one NVIDIA L40S; with the defaults of `sph.input` it takes 15 minutes.
Nothing has to be downloaded: the first run makes the star, the second one collides two copies of it.  All the commands below were run as they are written.

## 1. Build

From the top of the repository:

```bash
cd parallel_bleeding_edge/src
make -j 8 OPENMP=1
```

`OPENMP=1` matters: without it the work that is left to the CPU has one core only.  The code has room for 900,000 particles; for more add, for example, `NMAX=1500000`.
The build asks the machine which card it has.  Where there is none to ask, such as on a login node, add it yourself: `COMPUTE_CAPABILITY=89` for an L40S or an RTX 40, `90` for an H100.

## 2. Make the star

```bash
cd ../../example_input/collision_fast/star
export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close
mpirun -np 1 --bind-to none ../../../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph
```

It takes 2.3 s.  The last snapshot, `out0001.sph`, is the star at rest.  If you have your own relaxed stars, skip this step.

## 3. The collision

```bash
cd ../collision
cp ../star/out0001.sph sph.start1u
cp ../star/out0001.sph sph.start2u
mpirun -np 1 --bind-to none ../../../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph
```

Start it as **one process** (`-np 1`).  With more processes than GPUs the run works, but a hundred times more slowly.  Eight threads are enough, and two are nearly as fast.
If other programs use the same processors, start it with `OMP_NUM_THREADS=8 OMP_WAIT_POLICY=passive` and without the other two variables: threads that are pinned to a core lose their turn to the other programs.

For your own collision change `sph.start1u`, `sph.start2u` and the first lines of `sph.input` (the orbit, `tf`, `dtout`), and keep the fast settings as they are.
`cnsteep` changes little in this collision, but do not leave it out: where two stars touch, a light particle can become so hot that without it the run stops.  `ntie` changes little here too; in a long run, one such particle that has sunk into a star can otherwise make the steps of all the others four or five times shorter.
`nfew=-1` does something only from 500,000 particles on: there the few particles that ask for the shortest steps make them alone, and a violent collision takes a third of the time.
If your stars were relaxed with another kernel, add it to `sph.input`: `nkernel=0` is the cubic spline, the default until August 2024.
Use a new folder for each run: if there is a `restartrad.sph` in it, the code goes on from there.

## 4. Check it

The largest relative change of the total energy:

```bash
awk 'NR==1 {e=$5} {d=($5-e)/e; if (d<0) d=-d; if (d>m) m=d} END {print m}' energy0.sph
```

Here it is 5.98463e-05.  Below 1e-3 is good; above 5e-3 the run needs shorter steps (`cn1=0.2, cn3=0.2`) or more particles.

Whether the particles stayed on the GPU, which is what makes the run fast:

```bash
grep "stayed there" log0.sph
```

The number must be close to the number of steps.  If the line is not there or the number is small, `grep "gravity:\|ngpusph:" log0.sph` says which option was left out and why.

## The versions, from the precise one to the fastest

Copy the lines of the version you want into `sph.input`; what is not written keeps its default.  Instead of the lines, `nfast=1,` alone switches on the fastest settings that the run can use.

| version | what to write in `sph.input` | this collision, energy error |
|---|---|---|
| the defaults | nothing | 15 minutes, 8.7e-5 |
| precise, on the GPU | `ngravtree=2, nleafgrav=24, ngpusph=7,` | 56 s, 7.0e-5 |
| fast, with any number of GPUs and processes | the line above and<br>`nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0, cnsteep=0.6d0, ntie=256,`<br>`ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,`<br>`ngravevery=3, gravevtol=1.d-3, ngravbal=1,` | 16 s, 4.9e-5 |
| **the fastest, with one GPU and one process** | all the lines above and<br>`ngpusphprec=2, ngravdevtree=1, ngravrebuild=-1, nfew=-1,` | **4.5 s**, 6.0e-5 |
| fast, without a GPU (`make cpu OPENMP=1`) | those of the third line, with `ngravtree=1` and without `ngpusph` | 4.0 minutes, 5.2e-5 |

The first four were run on an L40S with 8 threads, the last one on 16 cores of an EPYC 9224.

The results of the fast versions are not the bits of the defaults, but they are as near to the right answer.  What each setting does, how that was measured and the times of other collisions are on the page
[Settings for shorter runs](../../docs/source/using/faster_settings.rst) of the documentation; the same steps with more explanations are in the tutorial [A fast collision on a GPU](../../docs/source/tutorials/a_fast_collision.rst).

Before a new kind of run, do a short one with the defaults too and compare the quantities you need.  The fast settings were tried on collisions of two and three stars and on single stars, with
shared steps (`nblock=0`); not on encounters with a black hole.
