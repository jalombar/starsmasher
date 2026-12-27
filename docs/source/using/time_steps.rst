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
  ``cn1`` and ``alpha`` should therefore not exceed 0.36 (0.66 with ``nheatbal = 1``, see below).
* The parameter has no effect with block time steps.

Conserving energy exactly in the exchange of work and heat
----------------------------------------------------------

The rate of change of the internal energy is calculated with the predicted velocities, while
the work that the forces do in a step depends on the corrected ones.  The difference between
the two is an error in the energy.  For a light, hot particle that moves far in one step, this
error always has the same sign.

With ``nheatbal = 1`` the code calculates the work that the pressure and the viscosity have
done on each particle, and takes exactly this amount from its internal energy.  The sum of the
kinetic and internal energies then changes only because of gravity, whatever the length of the
step.  This makes longer steps possible: with ``nvpred = 3`` and ``cnsteep = 0.6d0`` we use
``cn1 = 0.4d0`` and ``cn3 = 0.6d0``.  A particle that would lose more than half of its internal
energy in one step loses less, so that its internal energy stays positive.

The parameter is used with ``nintvar = 2``, shared time steps and no radiative cooling.  In other
cases the code turns it off, and ``log0.sph`` says so.  In a relaxation with ``nrelax = 1`` it does
nothing before ``treloff``, because the heat of the viscosity is taken away there.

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

Light particles that set the time step
--------------------------------------

With shared time steps, the particle with the shortest time step sets the step for all of the
others.  After two stars have touched, this is often one light particle that the viscosity has
made much hotter than the gas around it.  It can carry a few billionths of the mass and still
make the step several times shorter until the end of the run.

With ``ntie > 0`` such a particle moves with the gas around it instead of oscillating within it.
At each step the code looks at the ``ntie`` particles with the shortest time steps.  Those with a
mass below ``tielight`` (0.1 by default) times the mean mass of their neighbors are tied to these
neighbors if they would need a shorter step than the others.  The neighbors receive the excess
momentum, and the energy of the motion that is lost becomes heat.  The total mass, momentum and
energy are conserved as well as before.

* A particle with more than 16 times the thermal energy of its neighbors is not tied, because it
  pushes them away.
* When the time step gets shorter, particles of up to 0.3 times the mean mass can be tied too.
  If all of the particles are heavier than that, the results are not changed at all.
* The parameter requires ``nheatbal = 1``.  It is turned off in a relaxation and in a periodic
  box, and with ``cn2``, ``cn4``, ``dtforce``, ``nstartramp = 1`` or ``nav = 4``.
* It does nothing in a run with a point mass.

We recommend ``ntie = 256``; the maximum is 1024.

Solving for the smoothing lengths
---------------------------------

The smoothing length of each particle is the root of an equation that is solved with
Newton's method.  By default the iteration ends with a step shorter than ``2.d-6`` times the
smoothing length.  Since the error after a Newton step is about the square of the relative
size of that step, this is more than is needed.  With ``hnewton = 3.d-4`` the iteration ends
with the first step shorter than that.  The smoothing lengths keep the same accuracy with
fewer sums over the neighbors, and differ only in the last digits.  Values up to ``1.d-3``
are accepted.
