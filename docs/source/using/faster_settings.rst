Settings for shorter runs
=========================

The defaults of ``sph.input`` are chosen for the precision and give the bits of the code before the options of this page existed.  The options are off unless they are written.  With them the
results are other ones, within the error of the method, and the energy is conserved as well as the table below says.

:doc:`../tutorials/a_fast_collision` goes through such a run step by step, from the build to the check of the energy, with the files to copy.  This page says what each setting does and what it is worth.

On a GPU, with collisions and encounters of two or three stars, the setting to try first is::

   ngravtree=2, nleafgrav=24, ngpusph=7,          ! the gravity tree and the SPH on the GPU
   nvpred=3, cn1=0.3d0, cn3=0.3d0,                ! fewer steps
   cnsteep=0.6d0,                                 ! shorter steps when a light particle becomes very hot
   ngravorder=4, treeacc=0.60d0,                  ! a gravity tree of higher order with a larger angle
   hnewton=3.d-4,                                 ! fewer evaluations of the smoothing lengths
   ngravevery=4, gravevtol=1.d-3,                 ! the gravity predicted in most steps
   ngravbal=1,                                    ! no net force and torque from the tree

* ``nvpred = 3`` predicts the velocities at the half step from the last three accelerations.  The energy error of the step is much smaller, so the step can be longer (``cn3``); ``cn1`` stays at 0.3,
  or 0.3 divided by ``alpha`` where the viscosity has ``alpha`` above 1.
  See :doc:`output`, "The prediction of the velocities (nvpred)".
* ``cnsteep = 0.6`` protects the run where two stars touch.  A light particle that the shock makes much hotter than its neighbours pushes them away and swings in the hole, faster than the usual
  step follows; it gains energy at every step until the run stops.  With ``cnsteep`` the step is short enough for it.  Nothing changes, not even the last bit, where no particle is in such a hole.
  Do not leave it out.  See :doc:`output`, "A hot particle in a hole (cnsteep)".
* ``ngravorder = 4`` adds the octupole of the nodes to the far field of the tree.  With ``treeacc = 0.60`` the forces are more accurate than those of the default and take less time.  See :doc:`gravity`.
* ``hnewton = 3.d-4`` ends the solve of the smoothing lengths at the first Newton step shorter than that fraction of the smoothing length, instead of ``2.d-6``.  What is left after a Newton step is about
  its square, 1e-7: the smoothing lengths are within the tolerance of the default, with fewer sums over the neighbours.  A larger value, ``1.d-3``, was not faster.
* ``ngravevery = 4`` finds the gravity in one step of every four at most and predicts it in the others; ``gravevtol`` says when it is found again before that.  With ``cn1 = 0.3`` a larger value is
  made 4: with a gravity that is predicted for longer a star at rest gains energy all the time.  See :doc:`gravity`, "Finding the gravity less often".
* ``ngravbal = 1`` is there for the precision: it keeps the momentum and the angular momentum of the system, which drift with a tree.  It takes 1% of the step at most, and is turned off in a run of several processes.  See
  :doc:`gravity`, "The momentum and the angular momentum".

With one GPU for the run (one process, ``nblock = 0``), add::

   ngpusphprec=2,                                 ! the sums over the neighbours in single precision
   ngravdevtree=1, ngravrebuild=-1,               ! the gravity tree made by the GPU, and its structure kept for some steps

* ``ngpusphprec = 2`` makes the sums over the neighbours in single precision; the positions, the integration, the potential and the energies stay in double.  See :doc:`gpu_sph`, "Single precision".
* ``ngravdevtree = 1`` lets the GPU make the gravity tree.  With ``ngravrebuild = -1`` the order of the particles, and the structure of the tree with it, is kept for 16 steps.  See :doc:`gravity`, "The tree made on the GPU".

The particles then stay on the GPU from one step to the next, and a few CPU threads are enough.  Start the run as one process, however many cores there are::

   $ OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close mpirun -np 1 --bind-to none ./parallel_bleeding_edge_gpu_sph

A run with several GPUs, several processes or block steps works too, but without most of what these three options save.

Time of whole runs, largest relative change of the energy and largest relative change of the angular momentum, one run each on an L40S with 8 threads (the defaults with ``ngravtree = 2``, ``nleafgrav = 24``,
``ngpusph = 7``; the stars have 99954 particles each where the table does not say otherwise):

============================== ======================== ======================== ========================
run                            defaults                 the setting above        and those for one GPU
============================== ======================== ======================== ========================
parabolic, to t = 30           60.5 s, 5.6e-5, 8.1e-5   27.7 s, 2.4e-5, 5.9e-6   6.1 s, 3.7e-5, 5.0e-6
nearly head on, to t = 45      103 s, 1.7e-3, 2.0e-4    52.0 s, 5.2e-4, 3.4e-5   10.4 s, 4.9e-4, 2.4e-5
hyperbolic, to t = 40          76.0 s, 5.3e-5, 1.1e-4   35.4 s, 2.3e-5, 4.4e-6   7.5 s, 4.6e-5, 4.4e-6
three Suns, to t = 30          203 s, 2.4e-3, 4.1e-3    91.1 s, 4.8e-4, 5.8e-6   17.1 s, 4.0e-4, 6.1e-6
two stars of 50160, to t = 30  26.8 s, 4.8e-5, 4.0e-5   11.5 s, 3.6e-5, 1.2e-5   3.1 s, 3.3e-5, 1.2e-5
two stars of 19938, to t = 30  11.7 s, 4.4e-5, 7.5e-5   4.5 s, 5.4e-5, 2.3e-5    1.8 s, 4.7e-5, 2.3e-5
stars of 1 and 0.5 Suns [1]_   73.4 s, 1.5e-4, 1.9e-4   31.6 s, 5.9e-5, 6.5e-6   6.6 s, 3.8e-5, 6.9e-6
stars of 1 and 0.3 Suns [1]_   136 s, 9.4e-5, 9.4e-5    60.1 s, 1.5e-5, 4.1e-6   13.1 s, 2.2e-5, 4.1e-6
two stars of 499860, to t = 30 506 s, 5.8e-5, 9.7e-5    196 s, 3.0e-5, 4.0e-6    45.9 s, 2.7e-5, 4.0e-6
============================== ======================== ======================== ========================

.. [1] Parabolic, to t = 40.  The second star has 50160 particles, as heavy as those of the Sun (``rp = 0.8``), or 99954 that are 3.3 times lighter (``rp = 0.7``).

On a GeForce RTX 4070 Ti SUPER, a card for PCs, the parabolic run takes 100 s with the defaults and 43 s with the setting above (63 threads), and 8.7 s with those for one GPU (8 threads).  ``energy0.sph`` has the same
bytes as on the L40S.

How far from the right answer do they end?  Four of these collisions were made with much shorter steps and a more accurate tree too: ``nvpred = 3``, ``cn1 = 0.1``, ``cn3 = 0.05``, ``ngravorder = 4``, ``treeacc = 0.25``,
``ngravbal = 1``.  The table says how far from that run they are at the end: the shift of one star as seen from the other, over their distance, and the relative
difference of the largest density of a star (the worse of the two).  Its first column is for a run made in
the same way with steps up to twice as long (``cn1 = 0.15``, ``cn3 = 0.1``, ``treeacc = 0.35``): as much as that the reference itself can be off.

============================ ================== ================== ================== ==================
run                          longer steps       defaults           the setting above  and for one GPU
============================ ================== ================== ================== ==================
parabolic, to t = 30         5.1e-4, 4e-4       2.3e-4, 1e-3       4.9e-4, 7e-4       2.3e-4, 4e-4
hyperbolic, to t = 40        9.4e-5, below 1e-4 4.4e-4, 1e-4       1.6e-4, 3e-4       2.6e-4, 2e-4
stars of 1 and 0.5 Suns [1]_ 2.2e-3, 9e-3       1.1e-2, 2e-1       1.2e-3, 3e-2       3.6e-3, 3e-2
stars of 1 and 0.3 Suns [1]_ 2.1e-3, 2e-2       9.9e-4, 2e-2       1.1e-3, 1e-2       2.6e-3, 2e-2
============================ ================== ================== ================== ==================

Where the stars merge, in the nearly head-on run and in the one with three Suns, every small difference grows: the runs agree in the energies, not in the place of each star.

A long run shows more than a collision.  What is left of the nearly head-on one was followed further: with the defaults it gained 2.7e-4 of its energy in 75 units of time, and with the settings for one GPU it stayed
within 8e-5 for 255.

A larger pair, nearer to a real one: a Sun of 999864 particles and a red dwarf of 0.57 solar masses and 400038 particles, nearly three times as dense on average, that both rotate (``nkernel = 0``, ``rp = 1.2``, ``e0 = 1.25``).  With the
settings for one GPU it takes 149 s to t = 50 (14922 steps; energy within 3.3e-5, angular momentum within 1.3e-6), and with the defaults 624 s to t = 15.2 (10609 steps, 2.3e-5,
2.2e-5).  At t = 15 the distance between the stars is the same to 1.0e-4.

Before a new kind of run, do a short one with the defaults and one with these settings, and compare the energy column of ``energy*.sph`` and the quantities you need.  The settings were tried on collisions of
stars whose particles have very different masses, as the code makes them (they follow the density: in the Sun of 99954 particles the heaviest is 1600 times the lightest, in that of 999864 particles 20000 times), with shared steps (``nblock = 0``).  A star at rest gains nothing from ``nvpred`` (its step is the one of ``cn1``); its relaxation gains from the others:
to t = 40 a Sun of 99954 particles takes 12.2 s with the defaults, 10.0 s with the setting above and 2.8 s with that for one GPU, and its density profile stays the same to 6e-4.
