# StarSmasher - a Smoothed Particle Hydrodynamics code.

Please contact Jamie Lombardi (jamie.lombardi@allegheny.edu) with any questions. 

You can also contact Francesco Radica (Francyrad.info@gmail.com) for installations and visualizing data problems. 

## Overview
StarSmasher (originally StarCrash) is a hydrodynamics code developed originally by Rasio (1991), updated and maintained as described in Lombardi et al. (1999), Faber & Rasio (2000), and Lombardi et al. (2006). 
_SPH_ is a Lagrangian particle method that approximates a continuous fluid as discrete nodes, each carrying various parameters such as mass, position, velocity, pressure, and temperature. 
In an SPH simulation the resolution scales with the particle density, and StarSmasher is able to handle both equal-mass and equal number-density particle models.

StarSmasher solves for hydro forces by calculating the pressure for each particle as a function of the particle's properties - density, internal energy, and internal properties (e.g. temperature and mean molecular weight).
The code now implements variational equations of motion and libraries to calculate the gravitational forces between particles using direct summation on NVIDIA graphics cards as described in Gaburov et al. (2010b). 
Using a direct summation instead of a tree-based algorithm for gravity increases the accuracy of the gravity calculations at the cost of speed (Gaburov et al. 2010a). 
The code uses a cubic spline (Monaghan & Lattanzio 1985) for the smoothing kernel and an artificial viscosity prescription coupled with a Balsara Switch (Balsara 1995) to prevent unphysical interparticle penetration. 
The code also implements an artificial relaxation force to the equations of motion to add a drag term to the calculated accelerations during relaxation integrations.

We are working hard to make tutorials and further documentation to make the code more user-friendly as possible. There is also documentation for Starcrash, which is a previous version of this [code](https://legacy.ciera.northwestern.edu/StarCrash/).
Although Starcrash is not the same as Starsmasher, the variable names, input files, output files, and parallelization strategy is very similar.
The Starcrash documentation is available as the file usersmanual.pdf in the misc subdirectory and may be somewhat helpful to peruse.
You will be most interested in pages 31 - 36, which talks about input and output.
Remember, however, that this Starsmasher SPH code is different in many ways.
The algorithms of Starsmasher are mostly described in [Evghenii et al. (2010)](http://adsabs.harvard.edu/abs/2010MNRAS.402..105G).
The AV scheme is described in Ponce et al. (2011).

## Installation
[Installing StarSmasher](https://github.com/jalombar/starsmasher/blob/master/documentation/installation.md)

## Fast collisions on a GPU
The defaults of `sph.input` are the precise settings, not the fast ones.  With one NVIDIA GPU a collision of 200,000 particles takes 4.5 s instead of 15 minutes (NVIDIA L40S), with the energy conserved as well:

1. build with OpenMP: `make -j 8 OPENMP=1` in `parallel_bleeding_edge/src`;
2. add these lines to `sph.input`, or only `nfast=1,`, which stands for all of them:
   ```
   ngravtree=2, nleafgrav=24, ngpusph=7,
   nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0, cnsteep=0.6d0, ntie=256,
   ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,
   ngravevery=3, gravevtol=1.d-3, ngravbal=1,
   ngpusphprec=2, ngravdevtree=1, ngravrebuild=-1, nfew=-1,
   ```
3. start the run as one process:
   ```
   OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close mpirun -np 1 --bind-to none ./parallel_bleeding_edge_gpu_sph
   ```

A complete example, from the build to the check of the energy, is in [example_input/collision_fast](example_input/collision_fast/Readme.md), with the settings for several GPUs, for no GPU and for a precise run.
What each setting does and how accurate the results are: [Settings for shorter runs](docs/source/using/faster_settings.rst).

## Tutorials
[Star-star fly-by calculation](https://github.com/jalombar/starsmasher/blob/master/documentation/walkthroughs/star_star_flyby.md)
You will also find some tutorials in the [example_imput](https://github.com/jalombar/starsmasher/tree/master/example_input) folder, for example how to create stars and use it to make collisions.

## Publications using StarSmasher
The first iteration of StarSmasher appeared in 1991, used to study the collisions of giant stars with compact objects.
Since then, StarSmasher has been used to perform a variety of hydrodynamical calculations from common-envelope evolution and collisions in  galactic clusters involving binary stars at various stages and compact objects, and more recently, planet-planet collisions in Kepler Multis.

[List of publications](https://github.com/jalombar/starsmasher/blob/master/documentation/publications.md)

## DATA VISUALIZATION
I recommend Price's SPLASH software (Price 2007).
The tutorial to visualize SPLASH is present in the StarSmasher repository in a folder called "Data_visualization".

## Citations
Balsara, D. S. 1995, Journal of Computational Physics, 121, 357

Gaburov, E., Bédorf, J., & Portegies Zwart, S. 2010, Procedia Computer Science, volume 1, p. 1119-1127

Gaburov, E., Lombardi, J. C., Jr., & Portegies Zwart, S. 2010, MNRAS, 402, 105

Faber, J. A., & Rasio, F. A. 2000, Phys. Rev. D, 62, 064012

Lombardi, J. C., Sills, A., Rasio, F. A., & Shapiro, S. L. 1999, Journal of Computational Physics, 152, 687

Lombardi, J. C., Jr., Proulx, Z. F., Dooley, K. L., et al. 2008, ApJ, 640, 44

Monaghan, J. J., & Lattanzio, J. C. 1985, A&A, 149, 135

Price, D. J. 2007, PASA, 24, 159

Rasio, F. A. 1991, Ph.D. Thesis

## Roadmap

- [ ] Link to data analysis libraries
- [ ] Improve documentation
- [ ] Update README
- [ ] Add in references to papers and algorithms
- [ ] Integrate equations of state to handle planet-planet collisions (This development is actually in stand-by; if you are interested to continue it, please contact us).

