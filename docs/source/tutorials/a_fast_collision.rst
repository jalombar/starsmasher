A fast collision on a GPU
=========================

The defaults of ``sph.input`` are the precise ones, and nothing is made faster
unless you ask for it.  This page says what to ask for: how to build the code,
what to write in ``sph.input`` and how to start the run, so that a collision of
200,000 particles takes 4.5 s on one GPU instead of the 15 minutes of the defaults,
with the energy conserved as well.

The files are in ``example_input/collision_fast``, and everything below was run
as written, on an NVIDIA L40S with 8 threads of an EPYC 9224.

Build the code
--------------

::

    $ cd parallel_bleeding_edge/src
    $ make -j 8 OPENMP=1

``OPENMP=1`` is not the default, and it matters: without it the work that is left
to the CPU has one core only.

The build asks the machine which card it has.  Where there is none to ask, such as on
a login node, add it yourself: ``COMPUTE_CAPABILITY=89`` for an L40S or an RTX 40,
``90`` for an H100 (:doc:`../installation` says how to find the number).

The code has room for 900,000 particles.  For more, say how many when you build,
for example ``make -j 8 OPENMP=1 NMAX=1500000``.  A run with the fastest settings
takes about 3.3 kB of the memory of the GPU for each particle, so a card of 16 GB
holds about four million.

Make a star
-----------

If you have two relaxed stars, go to `Collide the stars`_.  The example makes one
from nothing, a polytrope of one solar mass, one solar radius and 100,000
particles::

    $ cd ../../example_input/collision_fast/star
    $ export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close
    $ mpirun -np 1 --bind-to none ../../../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph

It takes 2.3 s.  The last snapshot, ``out0001.sph``, is the star at rest: at the
end the kinetic energy, column 3 of ``energy0.sph``, is 2.6e-5 of the internal
one.  :doc:`relaxing_a_polytrope` and :doc:`relaxing_a_star` say how to check a
star, and how to make one from a stellar-evolution profile.  The fast settings of
this page serve there too.

Collide the stars
-----------------

The collision wants the two stars as ``sph.start1u`` and ``sph.start2u``::

    $ cd ../collision
    $ cp ../star/out0001.sph sph.start1u
    $ cp ../star/out0001.sph sph.start2u

``sph.init`` is that of every collision, with ``INAME='hyp'``.  This is the whole
``sph.input``::

    &input
     nrelax=0, sep0=15, rp=1, e0=1,
     tf=30, dtout=1,

     ngravtree=2, nleafgrav=24, ngpusph=7,
     nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0,
     cnsteep=0.6d0, ntie=256,
     ngravorder=4, treeacc=0.60d0,
     hnewton=3.d-4,
     ngravevery=3, gravevtol=1.d-3,
     ngravbal=1,
     ngpusphprec=2,
     ngravdevtree=1, ngravrebuild=-1,
     nfew=-1,
    &end

The first two lines are the encounter, as in :doc:`a_collision`; change them, and
the start files, for your own.  If your stars were relaxed with another kernel, add it
here: ``nkernel=0`` is the cubic spline, the default until August 2024.  The other
lines are the fast settings, the same for every collision:

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Settings
     - What they do
   * - ``ngravtree=2, nleafgrav=24``
     - The gravity comes from a tree on the GPU, not from the direct sum.
   * - ``ngpusph=7``
     - The neighbours, the smoothing lengths and the forces of the gas are made
       on the GPU.
   * - ``nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0``
     - A better prediction of the velocities, and an internal energy that pays exactly
       for the work of the pressure and the viscosity.  Both keep the energy, so the
       steps can be longer.
   * - ``cnsteep=0.6d0``
     - Shorter steps, only while a light particle is so much hotter than its
       neighbours that it pushes them away and swings in the hole.  It happens
       where two stars touch.  Do not leave it out: without it such a particle can
       gain energy at every step until the run stops.
   * - ``ntie=256``
     - The lightest of such particles go with the gas around them, so that one of them
       cannot make the step of all the others four or five times shorter.
   * - ``ngravorder=4, treeacc=0.60d0``
     - A tree with more accurate nodes, which can be opened less.
   * - ``hnewton=3.d-4``
     - One evaluation of the smoothing lengths less in most steps.
   * - ``ngravevery=3, gravevtol=1.d-3``
     - The gravity is found in one step of three and predicted in the others, or
       sooner when the prediction is not good enough.
   * - ``ngravbal=1``
     - Takes away the net force and torque of the tree: it is there for the
       precision.
   * - ``ngpusphprec=2``
     - The sums over the neighbours in single precision; positions, integration
       and energies stay in double.
   * - ``ngravdevtree=1, ngravrebuild=-1``
     - The GPU makes the tree too, and keeps its structure for some steps.
   * - ``nfew=-1``
     - From 500,000 particles on, the few that ask for the shortest steps make them
       alone, and the others a longer one.  It changes nothing here.

With ``ngpusphprec=2`` and ``ngravdevtree=1`` the particles stay on the GPU from one step
to the next.
:doc:`../using/faster_settings` has the reasons, the times of other collisions and
how far the results are from an accurate run.

Start it as one process::

    $ mpirun -np 1 --bind-to none ../../../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph

This is the habit to change if you come from runs with one process per core.  Here
the GPU does nearly everything: eight threads are enough, two are nearly as fast,
and more processes than GPUs make the run a hundred times slower.  One GPU is enough too: if the machine has more, the
run takes the first one, and ``CUDA_VISIBLE_DEVICES=1`` before ``mpirun`` gives it the
second.

Use a new folder for each run.  If it has a ``restartrad.sph``, the code goes on
from there instead of starting from the two stars.

Check the run
-------------

The largest relative change of the total energy::

    $ awk 'NR==1 {e=$5} {d=($5-e)/e; if (d<0) d=-d; if (d>m) m=d} END {print m}' energy0.sph
    5.98463e-05

Below 1e-3 is good.  Above 5e-3, try shorter steps (``cn1=0.2, cn3=0.2``) and
compare with a run with the defaults.

Whether the particles stayed on the GPU::

    $ grep "stayed there" log0.sph
    integration on the device: steps whose particles stayed there 2566, copied to the CPU after all in 3

The number must be close to the number of steps.

Which version to choose
-----------------------

Copy the lines of the version you want into ``sph.input``.  What is not written
keeps its default, so deleting them all gives back the results of the defaults,
bit for bit.

Instead of the lines, ``nfast=1,`` alone switches on the fastest settings that the
run can use, with one GPU, with several of them or without.

The defaults
    Nothing to write.  15 minutes, energy within 8.7e-5.

Precise, on the GPU
    56 s, energy within 7.0e-5::

        ngravtree=2, nleafgrav=24, ngpusph=7,

Fast, with any number of GPUs and processes
    16 s, energy within 4.9e-5::

        ngravtree=2, nleafgrav=24, ngpusph=7,
        nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0, cnsteep=0.6d0, ntie=256,
        ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,
        ngravevery=3, gravevtol=1.d-3, ngravbal=1,

    ``ngravbal`` works with one process; with more it is left out, and ``log0.sph``
    says so.

The fastest, with one GPU and one process
    4.5 s, energy within 6.0e-5::

        ngravtree=2, nleafgrav=24, ngpusph=7,
        nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0, cnsteep=0.6d0, ntie=256,
        ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,
        ngravevery=3, gravevtol=1.d-3, ngravbal=1,
        ngpusphprec=2, ngravdevtree=1, ngravrebuild=-1, nfew=-1,

Fast, without a GPU
    Build with ``make cpu OPENMP=1`` and give the run all the cores.  4.0 minutes with
    16 cores of an EPYC 9224, energy within 5.2e-5::

        ngravtree=1, nleafgrav=24,
        nvpred=3, nheatbal=1, cn1=0.4d0, cn3=0.6d0, cnsteep=0.6d0, ntie=256,
        ngravorder=4, treeacc=0.60d0, hnewton=3.d-4,
        ngravevery=3, gravevtol=1.d-3, ngravbal=1,

When they are not for you
-------------------------

* **An encounter with a black hole**, or a star with a point mass as its core.  The
  fast settings were not tried there, and several of them turn themselves off.
* **Block steps** (``nblock=1``).  The options that make the steps longer or predict the
  gravity need shared steps, and so does the fastest version.
* **A viscosity with** ``alpha`` **above 1.5.**  Write ``cn1`` as 0.6 divided by ``alpha``.

They were tried on collisions of two and three stars and on single stars, polytropes
and stars made from the profile of a stellar-evolution code, with 50,000 to 1,000,000
particles each.  Before a new kind of run, do a short one with the defaults too and
compare the quantities you need.

If it stops, or is not fast
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - What you see
     - What to do
   * - ``no kernel image is available for execution on the device``
     - The code was built for another card.  Build it again with the
       ``COMPUTE_CAPABILITY`` of this one.
   * - Tens of milliseconds or more for each step
     - Start one process, with ``-np 1``.
   * - ``OpenMP: not compiled in`` in ``log0.sph``
     - Build again with ``OPENMP=1``.
   * - ``grep "stayed there" log0.sph`` gives nothing, or a small number
     - ``grep "gravity:\|ngpusph:" log0.sph`` says which option was left out and why.
   * - The steps are slower while other programs run
     - Leave ``OMP_PLACES`` and ``OMP_PROC_BIND`` out and set
       ``OMP_WAIT_POLICY=passive`` (see :doc:`../installation`, "Hybrid MPI x
       OpenMP").
   * - The steps are fast but the run is not
     - It waits for the disk.  Write fewer snapshots (``dtout``).
