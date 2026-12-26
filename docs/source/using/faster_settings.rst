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

* ``nvpred = 3`` predicts the velocities at the half step from the last three accelerations.  The energy error of the step is much smaller, so the step can be longer (``cn3``); ``cn1`` stays at 0.3,
  or 0.3 divided by ``alpha`` where the viscosity has ``alpha`` above 1.
  See :doc:`output`, "The prediction of the velocities (nvpred)".
* ``cnsteep = 0.6`` protects the run where two stars touch.  A light particle that the shock makes much hotter than its neighbours pushes them away and swings in the hole, faster than the usual
  step follows; it gains energy at every step until the run stops.  With ``cnsteep`` the step is short enough for it.  Nothing changes, not even the last bit, where no particle is in such a hole.
  Do not leave it out.  See :doc:`output`, "A hot particle in a hole (cnsteep)".
* ``ngravorder = 4`` adds the octupole of the nodes to the far field of the tree.  With ``treeacc = 0.60`` the forces are more accurate than those of the default and take less time.  See :doc:`gravity`.
* ``hnewton = 3.d-4`` ends the solve of the smoothing lengths at the first Newton step shorter than that fraction of the smoothing length, instead of ``2.d-6``.  What is left after a Newton step is about
  its square, 1e-7: the smoothing lengths are within the tolerance of the default, with fewer sums over the neighbours.  A larger value, ``1.d-3``, was not faster.

The gravity can also be found less often, with ``ngravevery=2, gravevtol=1.d-3`` (see :doc:`gravity`).  In the collisions of two stars the run is shorter by another 4 to 13%, and the energy and the angular
momentum are kept about as well.  The run of the three stars gains nothing.

Time of whole runs and the largest relative change of the energy, one run each on an L40S with 8 threads (``ngravtree = 2``, ``nleafgrav = 24``, ``ngpusph = 7``; the stars have 99954 particles each, but for the
last two rows):

================================ ================== ======================= =============================
run                              defaults           the setting above       with ``ngravevery = 2`` too
================================ ================== ======================= =============================
two Suns, parabolic, to t = 30   67.3 s, 5.6e-5     39.3 s, 2.8e-5          37.8 s, 3.1e-5
nearly head on, to t = 45        114 s, 1.7e-3      77.6 s, 5.2e-4          67.7 s, 5.9e-4
hyperbolic, to t = 40            83.8 s, 5.3e-5     51.9 s, 2.7e-5          47.5 s, 3.7e-5
three Suns, to t = 30            221 s, 2.4e-3      115 s, 5.7e-4           118 s, 5.2e-4
two stars of 50160, to t = 30    29.9 s, 4.8e-5     15.6 s, 3.3e-5          14.1 s, 3.9e-5
two stars of 19938, to t = 30    13.4 s, 4.4e-5     6.6 s, 4.2e-5           5.9 s, 4.9e-5
================================ ================== ======================= =============================

These runs were made without ``cnsteep``.  With it the two Suns, the same nearly head on and the three Suns take 0.2%, 4.2% and 1.0% more steps, and with ``ngravevery = 2`` they keep the energy to
3.1e-5, 4.6e-4 and 4.8e-4, in 36.5, 67.4 and 116 s.

At the end of the parabolic run the distance between the two stars is that of the default run to 5e-4 with the setting above and to 4e-4 with ``ngravevery = 2`` too, and the largest density to 9e-4.

Before a new kind of run, do a short one with the defaults and one with these settings, and compare the energy column of ``energy*.sph`` and the quantities you need.  The settings were tried on collisions of stars
whose particles have very different masses, as the code makes them (they follow the density: in the Sun of 99954 particles the heaviest is 1600 times the lightest), with shared steps (``nblock = 0``).  A star at rest gains nothing from ``nvpred`` (its step is the one of ``cn1``); its relaxation gains a little from ``ngravevery = 2`` (12.8 s instead of 15.0 s for
a Sun of 99954 particles to t = 40, with the same profile to 6e-4).
