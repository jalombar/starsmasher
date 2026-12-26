# A fast collision on a GPU

Two stars like the Sun, of 100,000 particles each, meet on a parabolic orbit.  With the settings of this folder the collision takes 30 s on one NVIDIA L40S; with the defaults of `sph.input` it takes 15 minutes.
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

It takes 12.2 s.  The last snapshot, `out0001.sph`, is the star at rest.  If you have your own relaxed stars, skip this step.

## 3. The collision

```bash
cd ../collision
cp ../star/out0001.sph sph.start1u
cp ../star/out0001.sph sph.start2u
mpirun -np 1 --bind-to none ../../../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph
```

Start it as **one process** (`-np 1`) with all the cores you can give it (`OMP_NUM_THREADS`): the CPU still makes a part of each step.  With more processes than GPUs the run works, but much more slowly.

For your own collision change `sph.start1u`, `sph.start2u` and the first lines of `sph.input` (the orbit, `tf`, `dtout`), and keep the fast settings as they are.
If your stars were relaxed with another kernel, add it to `sph.input`: `nkernel=0` is the cubic spline, the default until August 2024.
Use a new folder for each run: if there is a `restartrad.sph` in it, the code goes on from there.

## 4. Check it

The largest relative change of the total energy:

```bash
awk 'NR==1 {e=$5} {d=($5-e)/e; if (d<0) d=-d; if (d>m) m=d} END {print m}' energy0.sph
```

Here it is 7.44316e-05.  Below 1e-3 is good; above 5e-3 the run needs shorter steps (`cn3=0.1`) or more particles.

`grep "gravity:\|ngpusph:" log0.sph` says which options are in use, and why if one was left out.

## The versions, from the precise one to the fastest

Copy the lines of the version you want into `sph.input`; what is not written keeps its default.

| version | what to write in `sph.input` | this collision, energy error |
|---|---|---|
| the defaults | nothing | 15 minutes, 8.6e-5 |
| precise, on the GPU | `ngravtree=2, nleafgrav=24, ngpusph=7,` | 62 s, 7.4e-5 |
| **fast, on the GPU** | the line above and<br>`nvpred=3, cn1=0.3d0, cn3=0.3d0, cnsteep=0.6d0,`<br>`ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,`<br>`ngravevery=2, gravevtol=1.d-3,` | **30 s**, 7.4e-5 |
| fast, without a GPU (`make cpu OPENMP=1`) | those of the third line, with `ngravtree=1` and without `ngpusph` | 6 minutes, 6.6e-5 |

The first three were run on an L40S with 8 threads, the last one on 16 cores of an EPYC 9224.

The results of the fast versions are not the bits of the defaults, but they are as near to the right answer.  What each setting does, how that was measured and the times of other collisions are on the page
[Settings for shorter runs](../../docs/source/using/faster_settings.rst) of the documentation; the same steps with more explanations are in the tutorial [A fast collision on a GPU](../../docs/source/tutorials/a_fast_collision.rst).

`cnsteep` changes little in this collision, but do not leave it out: where two stars touch, a light particle can become so hot that without it the run stops.

Before a new kind of run, do a short one with the defaults too and compare the quantities you need.  The fast settings were tried on collisions of two and three stars and on single stars, with
shared steps (`nblock=0`); not on encounters with a black hole.
