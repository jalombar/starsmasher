Taking longer time steps
========================

The Courant numbers ``cn1`` to ``cn7`` in ``sph.input`` set the length of the time steps.  The
parameters on this page make it possible to take longer steps without a larger error in the
energy.  All of them are off by default.  We recommend comparing the energy of a short run
with and without them (see :doc:`output`) before using them for a new kind of calculation.

Predicting the velocities
-------------------------

The leapfrog integrator needs the velocities in the middle of a step, where the forces are
calculated, before it knows them.  By default it predicts them with the last accelerations.
With ``nvpred = 2`` or 3 it uses the accelerations of the last two or three steps.

The prediction does work on particles that oscillate about their neighbors.  With
``nvpred = 1`` this work is of first order in the time step, and it is the largest error in
the energy of many runs.  The weights of ``nvpred = 2`` cancel the first order, and those of
``nvpred = 3`` cancel the second order as well.

* The old accelerations are discarded at each checkpoint, so a restarted run gives the same
  results as one that was not interrupted.
* The viscous forces depend on the velocities and are predicted as well.  The product of
  ``cn1`` and ``alpha`` should therefore not exceed 0.36.
* The parameter has no effect with block time steps.

Hot particles among cooler ones
-------------------------------

Where two stars touch, the artificial viscosity can heat a few light particles far more than
their surroundings.  Such a particle pushes its neighbors to the edge of its kernel, where
its density changes steeply with its position.  It then oscillates faster than the usual
Courant condition assumes, and it gains energy at every step until the code stops.

With ``cnsteep > 0`` the code estimates the frequency of this oscillation from the derivative
of the density with respect to the smoothing length, and limits the time step to ``cnsteep``
divided by the frequency.  We recommend ``cnsteep = 0.6d0``, in particular with ``cn1`` above
0.3.  Values below 0.1 are refused, and ``cn4`` cannot be used with it.  If no particle is in
this situation, the results are not changed at all.

Solving for the smoothing lengths
---------------------------------

The smoothing length of each particle is the root of an equation that is solved with
Newton's method.  By default the iteration ends with a step shorter than ``2.d-6`` times the
smoothing length.  Since the error after a Newton step is about the square of the relative
size of that step, this is more than is needed.  With ``hnewton = 3.d-4`` the iteration ends
with the first step shorter than that.  The smoothing lengths keep the same accuracy with
fewer sums over the neighbors, and differ only in the last digits.  Values up to ``1.d-3``
are accepted.
