Output files
============

Every run writes these:

``log*.sph``
   How the run was launched, then a summary of the system at each timestep.  The
   first place to look for clues when something goes wrong.

``energy*.sph``
   Energies and related quantities, one row per output (with block timesteps,
   one per full synchronization, which is usually many per output), with the
   time in the first column.

``out*.sph``
   The run settings and the full particle state, written every ``dtout``.
   Unformatted, so not readable in a text editor.  These are what you visualise,
   and what a collision starts from.

``restartrad.sph``
   The same format as ``out*.sph``, rewritten every 1000 iterations as a
   checkpoint (with block timesteps, at the first moment all particles are in
   step after 1000 substeps).  If it is present in the directory when a run
   starts, the code continues from it rather than beginning afresh.

A run with a negative ``tf`` or with automatic jumping on writes one more, and a run
that jumps ahead on its orbit writes two others.  The first two are numbered
like ``energy*.sph`` and ``log*.sph``, so a restart starts new ones and keeps
the old:

``ecc*.sph``
   One row per output, tracking the two most massive components of the system:
   their masses and positions, their separation, the mass that has left them,
   and the semimajor axis and eccentricity of the orbit between them.

``jumpahead*.sph``
   The same columns as ``energy*.sph``, three lines per orbital jump, from
   either side of it.

``m1m2rp.sph``
   Written by ``jumpahead``.  Two lines: the particle counts and then the
   masses of the two components, each followed by ``rp``.

A relaxation writes two more, as a convenience for checking the model:

``parent.sph``
   The profile the code was asked to reproduce, taken from the desired stellar
   model such as a MESA one.  The reference the SPH star should be judged
   against.

``col*.sph``
   Plain text, one line per particle, holding pressure, density, mass, smoothing
   length, neighbour number, and the gravitational and hydrodynamic
   accelerations, among others.  Several of these can be compared directly
   against ``parent.sph``.

All are numbered by *stage*, not by rank: a fresh run writes ``log0.sph`` and
``energy0.sph``, the first resume writes ``log1.sph`` and ``energy1.sph``, and so
on.  A resumed run does not append to the earlier file.

Written every time
------------------

``log*.sph``
~~~~~~~~~~~~

Opens with a record of how the run was set up: the settings it read, the choices
it made from them, and anything it decided for you.  It is the only place some of
those decisions are written down, so it is worth reading once at the start of a
run rather than only when something has gone wrong.

After that it settles into a per-timestep commentary.  When a run misbehaves,
this is the file that says what the code thought it was doing at the time.

.. dropdown:: The timestepping lines, and what to do when energy is not conserved
   :icon: clock

   Every step (every full synchronization with block timesteps, see below)
   writes a pair of lines::

      dts= <dt1> <dt2> <dt3> <dt4> <dt5> <dt6> <dt>
      indx <i1>  <i2>  <i3>  <i4>  <i5>  <i6>

   ``dts=`` gives the smallest timestep each criterion would have allowed, and
   then ``dt``, the step actually taken.  ``indx`` gives the particle
   responsible for each of those minima, which is what turns "the timestep
   collapsed" into "the timestep collapsed because of *this* particle".

   With block timesteps (``nblock=1``) the timesteps are evaluated at every
   substep, which can mean tens of thousands of times between full
   synchronizations.  Rather than a pair of lines for each, the pair is written
   once per full synchronization, just before the ``block sync`` line.  Each
   column then holds the smallest value that criterion reached over all the
   substeps since the previous synchronization, ``indx`` names the particle
   that set it, and ``dt`` is the smallest step any particle wanted in that
   interval.  The ``block sync`` line and bin histogram that follow say how
   many substeps there were and how the particles were spread across steps.

   Four criteria apply to SPH particles and are combined as
   :math:`dt_{sph} = 1/(1/dt_1 + 1/dt_2 + 1/dt_3 + 1/dt_4)`:

   .. list-table::
      :header-rows: 1
      :widths: 8 34 20 38

      * - 
        - Limits the step by
        - Default
        - 
      * - ``dt1``
        - :math:`cn_1 h / v_{signal}`
        - ``cn1=0.3``
        - the Courant condition: how far a signal crosses a kernel
      * - ``dt2``
        - :math:`cn_2 (h / |a - a_{sm}|)^{1/2}`
        - ``cn2=1d30``
        - acceleration across a smoothing length
      * - ``dt3``
        - :math:`cn_3 u / |du/dt|`
        - ``cn3=0.1``
        - how fast a particle's internal energy is changing
      * - ``dt4``
        - :math:`cn_4 v_{signal} / |a - a_{sm}|`
        - ``cn4=1d30``
        - acceleration against signal speed

   Two more apply to a particle that is a compact object, combined as
   :math:`dt_{co} = 1/(1/dt_5 + 1/dt_6)`, each minimised over every other
   particle *j*:

   .. list-table::
      :header-rows: 1
      :widths: 8 34 20 38

      * - 
        - Limits the step by
        - Default
        - 
      * - ``dt5``
        - :math:`cn_5 r_{ij} / v_{ij}`
        - ``cn5=0.02``
        - separation over relative velocity
      * - ``dt6``
        - :math:`cn_6 (r_{ij} / a_{ij})^{1/2}`
        - ``cn6=0.02``
        - separation over relative acceleration
      * - ``cn7``
        - :math:`r_{ij} = (x_{ij}^2 + y_{ij}^2 + z_{ij}^2 + cn_7 h_i^2)^{1/2}`
        - ``cn7=4``
        - softening inside the separation used above

   The step finally taken is the smallest of :math:`dt_{sph}` and
   :math:`dt_{co}` over all particles.

   Two things follow that are not obvious from the numbers alone.  ``cn2`` and
   ``cn4`` default to ``1d30``, which makes ``dt2`` and ``dt4`` enormous and
   their reciprocals negligible: those two criteria are effectively switched
   off unless you turn them on.  When both are ``1d29`` or more the code does
   not compute the smoothed acceleration :math:`a_{sm}` at all (it is a sum over
   the neighbours of every particle, a large part of the step of a dynamical
   run), and the ``dt2`` and ``dt4`` columns are then made with :math:`a` itself,
   that is :math:`a_{sm}=0`: they are still enormous, and the step, the dumps and
   ``energy*.sph`` are not changed.  With either of them below ``1d29`` the
   smoothed acceleration is computed as before.  And ``dt`` is smaller than every individual
   column, because reciprocals add, so do not read ``dt`` as the minimum of
   what precedes it.

   **The Courant numbers and the energy.**  In a run with shared steps (``nblock=0``)
   ``cn1`` and ``cn3`` set the step, because ``cn2`` and ``cn4`` are off by
   default: ``dt1`` is ``cn1`` times the time a signal takes to cross a
   smoothing length, and ``dt3`` is ``cn3`` times the time in which a
   particle's internal energy would change by its own value at its present
   rate.  The defaults are ``cn1=0.3`` and ``cn3=0.1``.  Larger numbers give
   longer and fewer steps and a larger change of the total energy; what follows
   is how much, as measured.

   The first measure is the collision of two Suns of 99954 particles each, on a
   parabolic orbit with ``sep0=15`` and ``rp=1`` (pericentre at t=20.7), with
   shared steps and the gravity tree on the GPU (``ngravtree=2``,
   ``treeacc=0.45``, ``nleafgrav=24``), run to ``tf=30``.  Here
   :math:`\Delta E/E = (E(t)-E(0))/|E(0)|`, with :math:`E` the fifth column
   of ``energy*.sph``:

   .. list-table::
      :header-rows: 1
      :widths: 20 20 30 30

      * - ``cn1`` / ``cn3``
        - steps
        - :math:`\Delta E/E` at ``tf=30``
        - first t with :math:`|\Delta E/E| > 10^{-3}`
      * - 0.3 / 0.1 (default)
        - 6837
        - 5.4e-5
        - never
      * - 0.45 / 0.15
        - 4513
        - 2.7e-4
        - never
      * - 0.45 / 0.2
        - 3871
        - 3.9e-4
        - never
      * - 0.5 / 0.1667
        - 4123
        - 5.7e-4
        - never
      * - 0.55 / 0.1833
        - 3773
        - 1.3e-3
        - 18.6
      * - 0.6 / 0.2
        - 3790
        - 3.4e-3
        - 0.2
      * - 0.6 / 0.06
        - 8596
        - 1.7e-3
        - 0.6

   With 0.45 and 0.2 the steps of this run take 32.4 s instead of 54.7 s on one
   H100 with 63 threads (five runs of each, alternated), and 70.2 s instead of
   121.6 s on one L40S with 8 threads (three runs of each).

   This page counts :math:`|\Delta E/E| \le 10^{-3}` as good and
   :math:`|\Delta E/E| \le 5 \times 10^{-3}` as the limit.  Published StarSmasher
   runs report the total energy conserved to 1.5e-5 at the end of a run
   (Ballone et al. 2023, arXiv:2204.03493), to 0.004% in most runs and always
   within 0.5% (Kremer et al. 2022, arXiv:2201.12368), and to about 0.2% over
   the interval shown (Gaburov, Lombardi and Portegies Zwart 2010,
   arXiv:0904.0997).  ``cn1`` should stay at 0.5 or below: with ``cn1=0.55``
   the standard collision leaves the good range, with ``cn1=0.6`` the energy
   jumps in the first steps, before the stars touch (1.5e-3 at t=0.2 for
   ``cn3=0.2``), and with 0.75 and 0.25 the run stops at t=21.8 with
   ``unreasonably small dt``.

   Other collisions of two stars, the same code and shared steps, to the ``tf``
   in the first column (the stars of 19938 and 50160 particles are relaxed
   Suns made with the same recipe as the stars of 99954; the hyperbolic orbit
   has ``rp=1`` and ``vinf2=1`` in code units):

   .. list-table::
      :header-rows: 1
      :widths: 40 20 20 20

      * - collision (``tf``)
        - 0.3 / 0.1
        - 0.45 / 0.2
        - 0.6 / 0.06
      * - standard, 99954 particles each (30)
        - 6837 steps, 5.4e-5
        - 3871 steps, 3.9e-4
        - 8596 steps, 1.7e-3
      * - 50160 particles each (30)
        - 5661 steps, 4.4e-5
        - 3174 steps, 7.3e-4
        - 7388 steps, 1.5e-2
      * - 19938 particles each (30)
        - 3863 steps, 2.5e-5
        - 2160 steps, 1.3e-3
        - 4914 steps, 1.3e-2
      * - hyperbolic, ``vinf2=1`` (40)
        - 8261 steps, 5.1e-5
        - 4760 steps, 1.6e-3
        - 11137 steps, 1.6e-3
      * - grazing, ``rp=1.6`` (60)
        - 9017 steps, 2.1e-5
        - 5414 steps, 6.7e-4
        - 9621 steps, 3.3e-3
      * - nearly head on, ``rp=0.25`` (45)
        - 12430 steps, 1.7e-3
        - stopped at t=19.7056, ``unreasonably small dt``
        - 15368 steps, 9.9e-3

   The pair 0.45 and 0.2 stays below :math:`10^{-3}` in three of the six
   collisions and between :math:`10^{-3}` and :math:`5 \times 10^{-3}` in two
   (the hyperbolic one and the one of 19938 particles); in the nearly head-on
   collision it stops the run: the internal energy diverges at the largest
   compression (t=19.70), with the SPH on the GPU and on the CPUs alike, while
   the runs started from the same checkpoint with 0.3 and 0.1, 0.45 and 0.1 or
   0.3 and 0.2 go through it.  In that collision the defaults give 1.7e-3, the first time above :math:`10^{-3}` is t=27.9, and none of the
   pairs tried keeps it below :math:`10^{-3}`: with ``cn1`` and ``cn3`` equal to
   0.3 and 0.2 it ends at 4.9e-3, with 0.45 and 0.1 at 4.3e-3, with 0.4 and 0.2
   at 7.3e-3, with 0.45 and 0.15 at 8.7e-3.  In the hyperbolic collision and in
   the one of 19938 particles 0.45 and 0.15 end at 1.2e-3 and 1.1e-3, and 0.4
   and 0.2 at 6.8e-4 and 5.3e-4.

   In every run with 0.45 and 0.2 that finished, :math:`\Delta E/E` was still
   growing at ``tf``, by 7 to 25% over the last tenth of the time, so the
   numbers belong to that ``tf``.

   With the direct sum for the gravity (``ngravtree=0``) the standard collision
   takes 6851 steps and ends at 4.6e-5 with 0.3 and 0.1, 3890 steps and 4.0e-4
   with 0.45 and 0.2, and 8660 steps and 2.5e-3 with 0.6 and 0.06.  With
   ``ngpusph=3`` instead of 7 it takes the same steps and gives the same dump.

   The relaxed polytrope of the test ``energy`` (10000 particles, ``tf=10``)
   drifts by 2.8e-5 with 0.3 and 0.1, by 2.5e-4 with 0.4 and 0.2 and by 1.4e-3
   with 0.45 and 0.2.

   The defaults therefore stay ``cn1=0.3`` and ``cn3=0.1``, the only pair of
   the table below :math:`10^{-3}` in every case but the nearly head-on
   collision.  For a parabolic or grazing collision of well resolved stars
   ``cn1=0.45d0`` and ``cn3=0.2d0`` in ``sph.input`` give the run in 0.56 to
   0.60 of the steps within :math:`10^{-3}`; it is not a pair for a nearly
   head-on or a hyperbolic encounter, nor for stars of a few tens of thousands
   of particles.  These numbers are for collisions of two stars with shared
   steps: for another problem read the energy column of ``energy*.sph`` and
   take smaller numbers if it moves by more than you accept.  The files in
   ``example_input`` write their own values (``cn1=.6d0`` or ``.4d0`` and
   ``cn3=0.06d0``) and do not use the defaults.

   **The prediction of the velocities (nvpred).**  Most of the energy error of a
   run with shared steps does not come from the gravity but from the step.  The
   forces and the rate of change of ``u`` are found at the half step, with
   velocities predicted from the acceleration of the step before; the work
   taken from ``u`` is made with these velocities and the kinetic energy
   changes with others, and the difference has always the same sign for
   particles that oscillate, as those inside a star do.  ``nvpred=2`` and
   ``nvpred=3`` predict from the last two or three accelerations, with weights
   that cancel that difference at its first order or at its first two
   (``velpred.f90`` has the derivation).  The step costs the same.
   ``nvpred=1``, the default, is the code as it was, bit for bit; with 2 and 3
   the results are other ones, within the error of the method.

   With a smaller error the step can be longer, but only by way of ``cn3``.
   ``cn1`` is a limit of stability and stays at 0.3 (see below).  The largest
   :math:`|\Delta E/E|` of whole runs, with the gravity tree on the GPU:

   .. list-table::
      :header-rows: 1
      :widths: 28 18 18 18 18

      * - run (``tf``)
        - ``nvpred=1``, 0.3 / 0.1 (default)
        - ``nvpred=3``, 0.3 / 0.1
        - ``nvpred=3``, 0.3 / 0.2
        - ``nvpred=3``, 0.3 / 0.3
      * - standard, 99954 particles each (30)
        - 6838 steps, 5.6e-5
        - 6834 steps, 3.1e-5
        - 4793 steps, 4.4e-5
        - 4294 steps, 2.2e-5
      * - nearly head on, ``rp=0.25`` (45)
        - 12431 steps, 1.7e-3
        - 12126 steps, 6.6e-5
        - 9402 steps, 2.2e-4
        - 8069 steps, 3.7e-4
      * - three stars of 99954 particles (30)
        - 16527 steps, 2.4e-3
        - 16753 steps, 1.1e-4
        - 11264 steps, 1.2e-4
        - 9622 steps, 2.9e-4
      * - hyperbolic, ``vinf2=1`` (40)
        - 8262 steps, 5.3e-5
        - 8290 steps, 3.0e-5
        - 5972 steps, 3.7e-5
        - 5363 steps, 3.8e-5
      * - grazing, ``rp=1.6`` (60)
        - 9018 steps, 2.8e-5
        - 9002 steps, 3.5e-5
        - 7323 steps, 3.2e-5
        - 6949 steps, 3.1e-5
      * - 50160 particles each (30)
        - 5662 steps, 4.8e-5
        - 5636 steps, 3.1e-5
        - 3734 steps, 2.9e-5
        - 3145 steps, 3.4e-5
      * - 19938 particles each (30)
        - 3864 steps, 4.4e-5
        - 3881 steps, 6.6e-5
        - 2607 steps, 6.2e-5
        - 2219 steps, 5.9e-5
      * - one relaxed star of 99954 (40)
        - 4547 steps, 1.3e-5
        - 4547 steps, 1.6e-5
        - 4463 steps, 1.7e-5
        - 4445 steps, 1.6e-5

   At the end of the standard collision the distance and the velocity of the
   two stars, the largest density, the radii that enclose 10, 50 and 90% of the
   mass, the distribution of the entropy and the internal energy differ from
   those of a run with ``cn1=0.15`` and ``cn3=0.05`` by a few parts in a
   thousand at most, with the default and with ``nvpred=3`` and 0.3 / 0.3 alike.
   After the merger of the three stars the radii, the entropy, the mass that is
   not bound and the internal energy agree to about 1%, as two runs with 0.15
   and 0.05 do with each other.

   So ``nvpred=3``, ``cn1=0.3d0``, ``cn3=0.3d0`` takes 0.56 to 0.77 of the
   steps of the default in these collisions and keeps the energy below 4e-4 in
   all of them.  On one H100 with 27 threads the standard collision takes 37 s
   instead of 52 to 56 s, the nearly head-on one 63 to 68 s instead of 93 to 95 s
   and the three stars 104 to 120 s instead of 170 to 205 s (two to four runs
   each, on a node with other jobs).
   A star at rest gains nothing: its step is the one of ``cn1``.

   Do not raise ``cn1`` with it, unless ``nheatbal=1`` (below) is there too.  A light
   particle of the surface of one star
   (1.9e-7 of a solar mass) that ends among particles 1500 times heavier at the
   centre of the other is heated to many times the ``u`` of the gas around it,
   and it is the particle that ``cn1`` limits.  With ``cn1=0.45`` it is at the
   edge of the stability of the scheme, and whether it stays there is chance:
   with 0.45 and 0.2 the nearly head-on collision stopped at t=19.706 with
   ``nvpred=1`` and finished with 2 and 3.  Particles at that edge are also
   where a prediction from several accelerations does harm: a polytrope of 10000
   particles that settles from its lattice drifts by 1.4e-3 with ``nvpred=1``,
   ``cn1=0.45`` and ``cn3=0.2``, and by 8.0e-3 with ``nvpred=3``; with
   ``cn1=0.3`` by 2.6e-5 and 8.3e-5, and once relaxed by less than 1e-5 with both.

   The force of the viscosity depends on the velocity, so it is predicted too,
   and the edge comes nearer with a larger ``alpha``.  A polytrope of 1313
   particles that settles from its lattice changes its energy by 7e-5 with
   ``nvpred=3`` and ``alpha=1`` (2.8e-4 with ``nvpred=1``), by 2.7e-3 with
   ``alpha=1.5`` (3e-4) and by 1.2e-2 with ``alpha=2`` (1.6e-3).  With
   ``cn1=0.3/alpha`` it is below 1e-4 again in both.  So with ``alpha`` above 1
   take that ``cn1``; ``log0.sph`` says it when ``alpha*cn1`` is above 0.36.  With
   ``nheatbal=1`` it can be twice as large.

   The accelerations of the last steps are not in the files.  They are
   forgotten at every checkpoint (``restartrad.sph``), so a run that restarts
   from it gives the same bits as the run that went on.  A run that restarts
   from a copy of an ``out*.sph`` starts without them too, and its bits are not
   those of the run that wrote it.

   Block steps (``nblock=1``) turn ``nvpred`` off.

   **A hot particle in a hole (cnsteep).**  Where the outer layers of two stars
   touch, a light particle of the smaller star can be heated by the viscosity to
   many times the ``u`` of its neighbours, which are heavier (48 times in the
   pair below).  It pushes them away until they are all near the edge of its
   kernel.  Its density then changes much faster with its place and with its
   smoothing length than in a smooth star, and it swings in the hole faster than
   the usual step follows: ``cn1`` looks at the speed of sound and at ``h``, not
   at that.  Beyond about one radian of the swing in a step the particle gains
   energy at each step.  Its ``u`` grows without limit and the step
   goes to zero: the run stops with "NaN or infinity", or goes on without getting
   anywhere.  What was written before is good.

   ``cnsteep`` limits that angle.  For each particle the code finds how steep its
   density is, :math:`s=3+d\ln\rho_i/d\ln h_i` (3 in a smooth star, 12 to 13 in a
   hole), and from it the frequency of the swing,

   .. math::

      w^2=\frac{(k+s)^2}{3}\left(\frac{k-1}{4k}-\frac{1}{2s}\right)

   in units of the signal speed over ``h``, where k is 3, 8 and 6 for
   ``nkernel`` 0, 1 and 2.  The limit ``cn1`` of that particle becomes the
   smaller of ``cn1`` and ``cnsteep/w``.  A star of one kind of particles never
   meets it, and its results have the same bits as without.

   In trials with one light hot particle in a small star the energy holds with
   ``cnsteep`` up to 0.8, for the three kernels, and is lost at 1.1; 0.6 is the
   value to use.  The table is for a pair of stars of 999,864 and 400,038
   particles (a star like the Sun and a red dwarf, ``nkernel=0``, ``nnopt=23``),
   relaxed anew in three ways, A, B and C, to t=6, when the contact is over, and
   as they came from an older relaxation, D, to t=15.2.  The settings are
   ``nvpred=3``, ``cn1=0.3d0``, ``cn3=0.3d0``, ``ngravorder=4``,
   ``treeacc=0.60d0``, ``hnewton=3.d-4`` and ``ngravevery=2``:

   .. list-table::
      :header-rows: 1

      * - ``cnsteep``
        - A
        - B
        - C
        - D
      * - 0
        - 4096 steps, 6.6e-6
        - energy lost by t=5.80
        - energy lost by t=5.09
        - energy lost by t=4.94
      * - 0.6
        - 4701 steps, 6.6e-6
        - 5131 steps, 6.6e-6
        - 4590 steps, 7.5e-6
        - 5852 steps, 8.5e-6

   (The second number is the largest :math:`|\Delta E/E|`.)  In three collisions
   that do not need it the steps are 0.2% more (two stars like the Sun),
   4.2% more (the same, nearly head on) and 1.0% more (three stars).

   ``nvpred=1`` with ``cn3=0.1`` meets the same trouble less often, because its
   steps are shorter, but is not safe from it: in the trials with one particle
   it loses the energy too.  With the Riemann solver (``nav=4``) ``cnsteep`` is
   enough with the cubic spline (``nkernel=0``) and not always with the other
   two kernels.  It cannot be used with ``cn4``.

   **The heat pays for the work (nheatbal).**  The step changes the velocity of a
   particle from :math:`v_{n-1/2}` to :math:`v_{n+1/2}`, and in it the forces
   between the neighbours (the pressure and the viscosity) do the work of their
   acceleration times the mean of the two, :math:`\bar v`.  ``du/dt`` is found
   together with that acceleration, when :math:`\bar v` is not known yet, and is made
   with a predicted velocity :math:`v^*`.  The difference between the two is energy
   that comes from nothing or is lost.  Where the flow is smooth it is small and has
   no preferred sign.  A particle that swings among its neighbours by a good part of
   a radian in a step gains it at every step: this is what heats the light particle
   of the last paragraph until the run stops.

   With ``nheatbal=1`` each particle pays for its own work, as soon as the new
   velocity is known:

   .. math::

      \frac{du_i}{dt}\;\rightarrow\;\frac{du_i}{dt}-{\bf a}_{{\rm hyd},i}\cdot(\bar{\bf v}_i-{\bf v}^*_i)

   The kinetic and the internal energy of the half steps, those in the files,
   together then change only by the work of the gravity, whatever the length of the
   step.  A star whose particles are thrown together without gravity keeps their sum
   to the last digit, where without ``nheatbal`` it moves by 1e-3.  The correction
   needs no sum over the neighbours and takes no measurable time.  It is of the
   second order in the step, so a flow that the steps resolve is the same.  (The
   scheme of `Owen (2014) <https://doi.org/10.1002/fld.3912>`_ conserves the energy
   in this way too; there the two particles of each pair share the work of the pair,
   which needs a second pass over the pairs.)

   It does not replace ``cnsteep``.  A particle that swings by more than about a
   radian in a step throws its neighbours so far that their ``u`` cannot pay for it,
   and the energy is lost again.  The two belong together.  In trials with light hot
   particles in a small star (fourteen cases for each kernel) the energy moves by
   this much, as a geometric mean:

   .. list-table::
      :header-rows: 1

      * - ``nkernel``
        - 0
        - 1
        - 2
      * - ``cnsteep=0.6d0``
        - 6.1e-3
        - 1.4e-2
        - 1.0e-2
      * - ``nheatbal=1``
        - 1.9e-3
        - 1.0e-2
        - 1.4e-2 (one run stops)
      * - both
        - 8.8e-4
        - 2.1e-3
        - 1.8e-3
      * - both, ``cn1=0.4d0``, ``cn3=0.6d0``
        - 1.2e-3
        - 2.3e-3
        - 1.9e-3

   Nor does ``u`` become negative any more.  A hot particle whose hole opens can
   lose more than all of its ``u`` in one step of the usual formula.  It then has no
   pressure, and the run stops, with "NaN or infinity" or at a step of zero.  With
   ``nheatbal=1`` a loss of more than half of ``u`` in a step is made to level off,
   so something is always left.  Where that happens a little energy comes from
   nothing.

   With both options longer steps keep the energy as well as the short ones did:
   ``cn1=0.4d0`` and ``cn3=0.6d0``.  They do not heat a star that settles either.
   A polytrope of 1313 particles with ``nvpred=3``, ``cn1=0.3d0`` and ``alpha=2``
   gains 1.0e-2 of its energy without ``nheatbal`` and loses 7e-5 with it, so the
   limit of ``alpha*cn1`` is 0.6 here, not 0.3.  The steps and the largest
   :math:`|\Delta E/E|` of some collisions, with the settings of
   :doc:`faster_settings` for one GPU (A, B and C are the pairs of the last
   paragraph, to t=6):

   .. list-table::
      :header-rows: 1

      * - collision
        - ``cnsteep=0.6d0`` alone, ``cn1`` and ``cn3`` 0.3
        - with ``nheatbal=1``, 0.4 and 0.6
      * - A, to t=6
        - 4735 steps, 1.7e-5
        - 4030 steps, 1.8e-5
      * - B
        - 5086 steps, 1.3e-5
        - 3888 steps, 1.3e-5
      * - C
        - 4498 steps, 1.8e-5
        - 3711 steps, 1.1e-5
      * - A with ``rp=0.25`` to 0.2504, five runs to t=8
        - 12296 to 15226 steps, up to 1.1e-4
        - 9220 to 12581 steps, up to 1.1e-4
      * - A, to t=50
        - 46161 steps, 1.7e-5
        - 44592 steps, 3.4e-5
      * - such a pair relaxed before, ``rp=1.2``, to t=50
        - 14925 steps, 3.3e-5
        - 10651 steps, 4.6e-5
      * - the same, ``rp=0.8``
        - 24249 steps, 1.5e-5
        - 15162 steps, 2.2e-5
      * - two Suns of 99954 particles, parabolic, to t=30
        - 4258 steps, 3.5e-5
        - 3138 steps, 2.3e-5
      * - nearly head on, to t=45
        - 8266 steps, 5.0e-4
        - 6056 steps, 5.6e-4
      * - three Suns, to t=30
        - 9559 steps, 3.6e-4
        - 6885 steps, 3.2e-4
      * - two Suns of 499860 particles, parabolic, to t=30
        - 7133 steps, 1.9e-5
        - 5141 steps, 2.1e-5

   There is nothing to gain where a single particle sets the step.  In A one light hot
   particle, which has sunk into the star, does it alone from t=6 to the end of the
   run, with ``nheatbal`` and without, and it is ``cnsteep`` that limits it (``ntie``,
   below, is for this).

   It is for ``nintvar=2`` and shared steps, without cooling; with ``nintvar=1``,
   ``nblock=1`` or ``ncooling`` it is turned off, with a line in ``log0.sph``.  While
   a relaxation with ``nrelax=1`` takes the heat of the viscosity away (before
   ``treloff``) nothing is paid.  In a binary that is held (``nrelax=2`` or 3) it
   adds less than a tenth to the little heat that such a relaxation makes.

   **One light hot particle can set the step of all (ntie).**  Where two stars touch,
   the viscosity heats some of the lightest particles of their surfaces to tens or
   hundreds of times the temperature of the gas around them.  They fall into the
   stars and stay as they are: nothing shocks them any more, and nothing conducts
   their heat away.  Each swings in the small hole that its own pressure keeps open,
   several times faster than anything else in the star moves, and the shared step has
   to follow it.  In the collision A of the last table one such particle, 4e-9 of the
   mass, makes the step five times shorter from t=6 to the end of the run.

   With ``ntie=256`` such particles go with the flow of their neighbours.  In each
   step the code looks at the particles with the shortest limits, at most ``ntie`` of
   them.  One is light if its mass is less than ``tielight`` (0.1) times the mean mass
   of its neighbours, and its internal energy (the mass times ``u``) less than 16 times
   the mean one of its neighbours: a particle with more would blow them away, and has
   to be followed.  The step is that of the first one that is not light, at most 16
   times the shortest limit.  The light ones that would need a shorter step go with
   their neighbours, and among them to the place where the pressure leaves them at
   rest, without swinging about it:

   .. math::

      {\bf v}_i\;\rightarrow\;\bar{\bf v}+s\,\bar{\bf a}
      +\frac{({\bf v}_i-\bar{\bf v})+s\,({\bf a}_i-\bar{\bf a})}{1+(s/\delta t_i)^2},\qquad
      \bar{\bf v}=\frac{\sum_j w_j{\bf v}_j}{\sum_j w_j},\qquad
      \bar{\bf a}=\frac{\sum_j w_j{\bf a}_j}{\sum_j w_j}

   where :math:`{\bf v}` is the velocity before the step :math:`s`,
   :math:`w_j=m_j(1-r_{ij}^2/4h_i^2)`, and :math:`\delta t_i` the limit that the
   pressure of the particle sets to the step (that of ``cn1``).  This is the implicit
   step of the swing.  The force that it takes acts on the neighbours with the opposite
   sign, shared with the same weights, and the energy that it takes from the motion of
   the particle among them goes to their internal energy in the same way.  (Neighbours
   whose ``u`` is less than a hundredth of the mean one are left out of these sums: they
   could not pay for the motion that this gives them.)  The momentum stays the same to
   the last digit, and so does, without gravity, the sum of the kinetic and the internal
   energy.  The mass of the particle, its heat, its density and its pressure are what
   they were, and so is what the others feel of them.  What is lost is its swing in the
   hole, which the particles of the star do not resolve.

   The pressure of a light particle still pushes its neighbours, which answer the
   more slowly the heavier they are.  So it goes on counting in the step: the part of
   its limit that comes from the pressure with the square root of its mass over the
   mean mass of its neighbours, and that of ``cn3`` as it is.

   The change of the velocity goes from the middle of the step before to the middle of
   the next one.  When the step gets shorter, because another particle asks for it or
   because a light one comes among lighter neighbours, half of that change is still
   long.  The particles below 0.3 times the mean mass of their neighbours whose limit
   is below 0.8 of it stay tied for that step too.

   Everything is chosen anew in each step from that step alone, and a run that starts
   from a checkpoint goes on as the other did.  ``log0.sph`` has a line for each step
   with such particles, and one for the whole run at its end.  The steps and the
   largest :math:`|\Delta E/E|`:

   .. list-table::
      :header-rows: 1

      * - collision (one NVIDIA L40S)
        - ``nheatbal=1``
        - and ``ntie=256``
      * - A, to t=50
        - 44592 steps, 465 s, 3.4e-5
        - 11085 steps, 118 s, 2.3e-5
      * - such a pair relaxed before, ``rp=1.2``, to t=50
        - 10651 steps, 115 s, 4.6e-5
        - 10280 steps, 111 s, 2.1e-5
      * - the same, ``rp=0.8`` to 0.8003, four runs
        - 15162 to 17165 steps, 175 s in the mean, up to 2.2e-5
        - 14958 to 18618 steps, 175 s in the mean, up to 2.2e-5
      * - a Sun of 99954 particles and a dwarf of 50160, ``vinf2=1.1``, to t=756
        - 74760 steps, 84 s, 1.1e-4
        - 74760 steps, 88 s, 1.1e-4
      * - A with ``rp=0.25`` to 0.2504, five runs to t=8
        - 9220 to 12581 steps, 110 s in the mean, up to 1.1e-4
        - 7963 to 9524 steps, 90 s in the mean, up to 1.1e-4
      * - two Suns of 99954 particles, nearly head on, to t=45
        - 6056 steps, 7.9 s, 5.6e-4
        - 6003 steps, 8.2 s, 5.4e-4
      * - three Suns, to t=30
        - 6885 steps, 12.9 s, 3.2e-4
        - 6442 steps, 12.5 s, 9.2e-4

   Where a particle that is not light sets the step, or the core of a star does, there
   is nothing to gain.  The option is for ``nheatbal=1``; in a relaxation it is turned
   off, with a line in ``log0.sph``.

   **A few particles set the step of all (nfew).**  All the particles make the same step,
   that of the one with the shortest limit.  Where two stars meet nearly head on, some
   hundreds of particles that the shock has heated ask for steps five to ten times
   shorter than the others need.  In a calm collision a single particle can halve
   the step of all.

   With ``nfew=-85`` these few make several short steps while the others make one long
   step.  The long step is the shortest limit of all the particles but one in 85, and at
   most ``fewratio`` (8) times the shortest limit of all.  The particles whose limits are
   below it make the short steps, each at most half of the shortest limit among them,
   and with them

   - those that swing among heavier neighbours faster than the long step can follow, and
   - those that are near to a particle whose limit is below a quarter of the long step, or
     come near to it during the step: the steps of two particles that act on each other
     should not differ by more than a factor of four (Saitoh and Makino 2009, ApJ 697, L99).

   Every pair with one of these particles in it is found again in each short step, for
   both of its particles, with the smoothing lengths, the densities and the pressures of
   that moment.  The gravity and all the other pairs are found once in the long step.
   The momentum stays the same to the last digits, and so does, without gravity, the sum
   of the kinetic and the internal energy.  A long step is made only if it is at least 1.2
   times the usual one.  ``ntie`` is not used then: the light particles make short steps
   too.

   On the GPU the files do not change the run: a file holds the particles as they are if
   the run goes on with the usual step, and comes at the end of the long step in which its
   time falls.  Only files that are less than four long steps apart come at their times,
   and there the long steps are cut.  The step in which a checkpoint is written is a
   usual one, and the long step before the end of the run is cut so that this comes at its
   time.  A run that starts from a checkpoint goes on as the other did, to the last bit.
   One that starts from an ``out*.sph`` goes on as well, with other last digits: what the
   last short steps gave is not in that file.

   The steps and the largest :math:`|\Delta E/E|`, with the settings for one GPU and
   1.4 million particles (the pairs of the last tables):

   .. list-table::
      :header-rows: 1

      * - collision (one NVIDIA L40S)
        - ``ntie=256``
        - ``nfew=-85``
      * - A, to t=50
        - 12635 steps, 134 s, 1.7e-5
        - 7304 steps, 97 s, 3.4e-5
      * - such a pair relaxed before, ``rp=1.2``, to t=50
        - 10237 steps, 111 s, 2.8e-5
        - 7454 steps, 92 s, 1.6e-5
      * - the same, ``rp=0.8`` to 0.8002, three runs
        - 14984 to 16765 steps, 170 s in the mean, up to 1.6e-5
        - 7236 to 7339 steps, 98 s in the mean, up to 5.1e-5
      * - A with ``rp=0.25``, to t=8
        - 7400 steps, 78 s, 1.2e-4
        - 1734 steps, 27 s, 3.8e-4
      * - A head on, ``rp=0.01`` and ``vinf2=0``, to t=6
        - 10944 steps, 114 s, 3.3e-5
        - 1868 steps, 27 s, 3.3e-4
      * - A with ``rp=0.1`` and ``vinf2=10``, to t=8
        - 11931 steps, 125 s, 1.6e-4
        - 1998 steps, 28 s, 2.8e-4
      * - A with ``rp=0.05`` and ``vinf2=40``, to t=3
        - 9216 steps, 97 s, 1.8e-5
        - 1456 steps, 22 s, 6.7e-5
      * - B with ``rp=0.3`` and ``vinf2=3``, to t=5
        - 6621 steps, 70 s, 4.6e-5
        - 1327 steps, 21 s, 3.5e-4
      * - C with ``rp=0.5`` and ``vinf2=1``, to t=6
        - 4930 steps, 52 s, 2.3e-5
        - 1274 steps, 20 s, 7.6e-5

   Stars with fewer particles or with more, and three stars:

   .. list-table::
      :header-rows: 1

      * - other encounters
        - ``ntie=256``
        - ``nfew=-85``
      * - two stars of 499860, ``rp=0.25``, to t=8
        - 3889 steps, 26 s, 2.1e-4 (8.6e-5 at the end)
        - 831 steps, 10 s, 2.3e-3 (7.7e-5 at the end)
      * - the same, ``rp=0.1`` and ``vinf2=10``, to t=8
        - 3196 steps, 22 s, 1.1e-4 (3.1e-5 at the end)
        - 997 steps, 11 s, 1.1e-3 (1.3e-5 at the end)
      * - one of them and a red dwarf of 50160, ``rp=0.25``, to t=8
        - 3209 steps, 12 s, 1.2e-4 (5.2e-5 at the end)
        - 881 steps, 6 s, 1.9e-3 (5.2e-5 at the end)
      * - a circular pair of two of them and a third one, to t=30
        - 14959 steps, 148 s, 1.1e-4 (7.1e-5 at the end)
        - 4271 steps, 60 s, 5.3e-4 (4.2e-5 at the end)
      * - a Sun of 999864 and a red dwarf of 400038 in a circular pair, and a Sun of 99954 particles, to t=30
        - 9801 steps, 112 s, 5.2e-5 (3.6e-5 at the end)
        - 4550 steps, 66 s, 4.4e-5 (2.2e-5 at the end)
      * - the same three, head on from two sides, to t=10
        - 20903 steps, 238 s, 1.4e-4 (3.9e-5 at the end)
        - 2651 steps, 41 s, 1.1e-3 (2.8e-5 at the end)
      * - two stars of 999864, ``rp=0.5``, to t=4
        - 4632 steps, 72 s, 2.2e-5 (1.7e-5 at the end)
        - 927 steps, 22 s, 1.4e-4 (2.1e-5 at the end)
      * - two stars of 1999728, ``rp=0.5``, to t=3
        - 5663 steps, 176 s, 2.4e-5 (1.4e-6 at the end)
        - 956 steps, 46 s, 9.0e-5 (1.4e-5 at the end)

   The energy changes more than with the short step for all, by about the square of the
   long step.  With ``fewratio=4`` it changes less, and where the stars only graze each
   other the run takes the same time.

   Most of that change is not in the particles.  ``energy*.sph`` has the kinetic and the
   internal energy of the velocities and the ``u`` that are predicted for the time of the
   forces.  Where a shock arrives the prediction over a long step is rougher, so the
   printed energy is off for as long as two stars plough into each other, and comes back
   after that.  In the first pair of the last table it moves by 2.3e-3, the energy of
   the particles by 1.7e-4 (from the files, with ``v`` and ``u`` taken back by half a
   step to the time of the positions).

   With 200,000 particles the short steps cost nearly the time that they save, and in the
   pairs that merge the energy changes by up to 2.3e-3.  So ``nfast=1`` sets
   ``nfew=-1``, which is -85 from 500,000 particles on and 0 below.

   It is for one process with one GPU, with the settings that keep the particles there
   (``ngpusph=7``, ``ngpusphprec=2``, ``ngravdevtree=1`` and ``ngravtree=2``), for
   ``nheatbal=1`` and shared steps, and not for a relaxation.  Elsewhere it is turned
   off, with a line in ``log0.sph``.  (It works with the SPH on the CPUs too,
   ``ngpusph=0``, where the short steps are slow: that is there for the tests.)
   It needs about 220 bytes per particle in the memory of the GPU; where there is no room
   for them all the particles make the same step, and the run says so (``nfew=0`` with
   ``ntie=256`` is faster then).  ``log0.sph`` has a line for each long step and a summary
   at the end of the run.

   **When energy conservation is strongly violated.**  It should vary by about a percent
   or less over a run, and the trace in ``energy*.sph`` is where you see this.  If
   it does not, the usual response is to take smaller steps by tightening the
   Courant numbers, for instance ``cn1=0.2`` and ``cn3=0.1``, and then to
   restart from before the point where the trace went wrong rather than from
   the beginning: copy the ``out*.sph`` written just before that time to
   ``restartrad.sph`` and resubmit.

   The ``indx`` line is worth consulting first.  If one particle is repeatedly
   responsible, the problem is more likely to be that particle, perhaps one with
   a very small smoothing length in a dense region, than the Courant numbers, and
   tightening them will only slow the run down while it fails in the same way.

.. note::

   A run that stops with ``unreasonably small dt. abort run.`` has hit this from
   the other side: some particle drove the timestep to a value that would take
   forever to integrate.  The last ``indx`` line before the abort names it.

``energy*.sph``
~~~~~~~~~~~~~~~

One row per output, written by ``enout`` in ``output.f``.  With block timesteps
(``nblock=1``) a row is written at every full synchronization instead, every
moment at which all the particles' steps end together.  That is whenever the
longest step any particle is taking ends, so the rows come as often as the
particles allow: in a partial disruption of a red giant, with ``dtout=10``,
every 0.08 to 0.6 time units, rather than every 10.  The spacing changes as the
longest step does, so the rows are not evenly spaced in time.  When some
particles take the longest step allowed, ``dtmaxblk`` (``dtout`` by default),
the rows come once per ``dtmaxblk``; set ``dtmaxblk`` smaller for more.  The summary in
``log*.sph``, the ``dts=`` lines and ``restartrad.sph`` still come only at the
end of each ``dtmaxblk``.  The first seven
columns are always present:

.. list-table::
   :header-rows: 1
   :widths: 12 20 68

   * - Column
     - Symbol
     - Quantity
   * - 1
     - :math:`t`
     - Time, in code units.
   * - 2
     - :math:`W`
     - Gravitational potential energy.
   * - 3
     - :math:`T`
     - Kinetic energy.
   * - 4
     - :math:`U`
     - Internal energy.
   * - 5
     - :math:`E`
     - Total energy, the sum of the three above.
   * - 6
     - :math:`S`
     - Total entropy.
   * - 7
     - :math:`J`
     - Total angular momentum.

Further columns appear conditionally, decided by three separate settings.
Count the columns rather than assuming.

.. dropdown:: Which extra columns appear, and when
   :icon: list-unordered

   .. list-table::
      :header-rows: 1
      :widths: 34 14 52

      * - Condition
        - Columns
        - Extra fields, in order
      * - the common case
        - 7
        - none
      * - ``ncooling`` non-zero
        - 8
        - radiated energy
      * - ``reat`` positive
        - 10
        - the potential, kinetic and internal energy of eaten material
      * - both of the above
        - 11
        - radiated energy, then the three eaten-material energies
      * - ``nrelax`` >= 2
        - 9
        - orbital angular frequency, then the separation of the two centres of mass

   The last of these is the one that catches people.  The angular frequency and
   separation are written for a *corotating-frame relaxation*, which is what
   ``nrelax >= 2`` selects, and not for a dynamical collision.  A collision run has
   ``nrelax=0`` and gets the ordinary seven columns even though there are plainly
   two stars in it.

Parsing an energy trace
^^^^^^^^^^^^^^^^^^^^^^^

Two habits will save you a wrong answer.

**Count the columns rather than assuming an index.**  The first seven are fixed, but
anything beyond them depends on ``ncooling``, ``reat`` and ``nrelax``, as above.
Code that reaches for column 8 will read the radiated energy in one run and the
orbital angular frequency in another, with nothing to announce the difference.

**Look for later stages.**  A resumed run writes ``energy1.sph``, then
``energy2.sph``, rather than appending to ``energy0.sph``.  Reading only
``energy0.sph`` after a restart silently gives you the first stage and stops,
which looks exactly like a run that ended early.

Reading a relaxation from this file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Column 5 should be nearly constant: it is the cleanest check that a run is
behaving.  Column 3 should fall to something negligible compared with column 4,
which is what a relaxed star looks like.

To measure an oscillation period, use column 2 rather than column 3.  The
gravitational potential energy oscillates once per cycle about a slowly varying
mean, and its zero crossings give a clean period.  The kinetic energy oscillates
at twice the mode frequency with a rapidly decaying envelope, and reading a
period from it is unreliable, because the answer depends on how the data were
detrended.

.. note::

   Judge a relaxation *after* the drag has been switched off at ``treloff``, not
   during it.  Under drag everything looks quiet, and two configurations that
   appear identical while relaxing can differ substantially once released.  Allow
   several oscillation periods after release before drawing a conclusion: an
   effect that has not appeared yet is indistinguishable from one that does not
   exist.

``out*.sph``
~~~~~~~~~~~~

The run settings followed by the full state of every particle, written every
``dtout``.  The number in the name counts outputs, with four digits up to
``out9999.sph`` and as many as needed (up to seven) after that.  These are the snapshots you visualise, and the starting point for a
collision: the last snapshot of a relaxation is a relaxed star.

They are Fortran ``unformatted`` files, which is to say binary records rather
than text, so they are read with the tools in :doc:`visualisation` rather than a
text editor.

With ``nhdf5=1`` in ``sph.input`` (and a code built with ``make HDF5=1``) each
snapshot is also written as ``out*.h5``, in HDF5, which Python reads directly;
see :doc:`hdf5`.

``restartrad.sph``
~~~~~~~~~~~~~~~~~~

The same format as ``out*.sph``, written every 1000 iterations and overwriting
the previous one, so a run that dies loses at most that much work.  With block
timesteps (``nblock=1``) it is written instead at the first moment all particles
are in step (every ``dtmaxblk``) at least 1000 substeps after the previous one,
so that it holds exactly what an ``out*.sph`` written then would.

If it is present in the directory when a run starts, the code continues from it
instead of starting afresh.  That makes it a deliberate control as well as a
safety net: copying any ``out*.sph`` onto ``restartrad.sph`` restarts the run
from that snapshot, which is how you back up past a point where something went
wrong.

.. warning::

   Because the file is picked up automatically, a leftover ``restartrad.sph``
   in a directory you meant to reuse for a fresh run will silently continue the
   old one.  If a new run begins at a time you did not expect, this is why.

Written when ``tf`` is negative
-------------------------------

``ecc*.sph``
~~~~~~~~~~~~

A negative ``tf`` lets the code revise its own stopping time, and to do that it
analyses the system at every output.  ``ecc*.sph`` is the record of that
analysis: plain text, one row per output, twenty-six columns.  A run with
automatic jumping on writes it too.

.. list-table::
   :header-rows: 1
   :widths: 12 88

   * - Columns
     - Meaning
   * - 1
     - time
   * - 2-3
     - masses of the two most massive components, heaviest first
   * - 4-9
     - their centre-of-mass positions, three each
   * - 10
     - the separation between them
   * - 11-12
     - all the mass that has left both stars, as a fraction of the total and in
       code units
   * - 13-14
     - semimajor axis and eccentricity of the orbit between the two
   * - 15
     - the part of that mass which is unbound from the system as well
   * - 16-21
     - their centre-of-mass velocities, three each
   * - 22-23
     - the radius enclosing ``rjumppercent`` percent of each one's mass, binned
       as ``rstar95`` and ``rstar99`` in ``massAndMore.out``, and labelled by the
       percentage (``rstar95_1``, ``rstar95_2`` for the default 95).  Measured
       only when ``rjumpfactor`` sets the jump separation, and 0 otherwise
   * - 24
     - the larger of the two tidal radii :math:`R(M_{\rm other}/M)^{1/3}`,
       0 when not measured
   * - 25
     - ``rjump``, the jump separation in use (``1d30`` when jumping is off)
   * - 26
     - the period of their orbit when it is bound, and 0 otherwise

The first of the two components is the more massive one, which in a star and
black hole encounter means the black hole *together with whatever is bound to
it*, not the point particle alone.  The second is the star.

Columns 12 and 15 are easy to confuse and are not the same quantity.  Column 12
is everything that has come off the stars, whether or not it is still bound to
the system; column 15 counts only the part that is leaving for good.  The
difference between them is material that is unbound from either star but still
bound to the pair, a common envelope in the case this bookkeeping was written
for.  Column 12 is usually the one wanted.

The components are found by ``compbest3``, which iterates a binding test until
membership stops changing.  Columns 13 and 14 are what tell you whether an
encounter has left a bound remnant, and are what you watch when deciding
whether to :doc:`jump ahead <jumping_ahead>`.

``jumpahead*.sph``
~~~~~~~~~~~~~~~~~~

Written only when a jump can happen, and appended to at each one.  The columns
are exactly those of ``energy*.sph``, and the lines come in groups of three:

#. the system as it was before anything was touched,
#. after the orbit has been advanced, but before any mass is discarded,
#. after the mass has been discarded.

Comparing the first two lines isolates what the Kepler solve did; comparing the
second and third isolates what the mass removal did.  Nothing else writes to
this file, so it is three lines per jump and nothing else.

Like ``ecc*.sph``, it carries the number of the ``energy*.sph`` and
``log*.sph`` written alongside it, so each restart starts a new one and the
record of earlier passages is kept.

.. note::

   Fortran buffers this file, so a run in progress may show an ``ecc*.sph`` that
   is empty or many rows behind, and a run that was killed rather than allowed
   to finish may leave it empty altogether.  ``jumpahead*.sph`` below behaves the
   same way.  Read the ``out*.sph`` snapshots instead if you need the current
   state of a live run.

``m1m2rp.sph``
~~~~~~~~~~~~~~

Written by ``jumpahead``, and overwritten by each jump.  Two lines, three
numbers each: the first gives the number of particles in each component and
``rp``, the second the mass of each component and ``rp`` again.  See
:doc:`jumping_ahead`.

Written for star relaxation runs
--------------------------------

``col*.sph`` and ``parent.sph``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The two are written in the same units, and their first five columns hold the
same quantities in the same order, so a relaxation can be checked by plotting
one over the other.  ``parent.sph`` stops after column 6.

Everything in both files is in code units, with two exceptions: temperature is
in kelvin and mean molecular weight is in grams.  What a code unit is worth in
cgs, and how to change it, is set out under :ref:`code units <code-units>`.

.. list-table::
   :header-rows: 1
   :widths: 12 44 44

   * - Column
     - ``col*.sph``
     - ``parent.sph``
   * - 1
     - radius
     - radius
   * - 2
     - pressure
     - pressure
   * - 3
     - density
     - density
   * - 4
     - temperature
     - temperature
   * - 5
     - mean molecular weight
     - mean molecular weight
   * - 6
     - particle mass
     - specific internal energy
   * - 7
     - smoothing length
     -
   * - 8
     - neighbour number
     -
   * - 9
     - gravitational acceleration, radial component
     -
   * - 10
     - hydrodynamic acceleration, radial component
     -
   * - 11-13
     - x, y, z
     -
   * - 14
     - gravitational potential
     -
   * - 15
     - internal energy variable
     -
   * - 16
     - velocity squared
     -

``col0000.sph`` against ``parent.sph`` shows how well the initial particle
layout matched the profile it was asked to reproduce.  A later one shows what
the relaxation did with it.  See :doc:`../tutorials/relaxing_a_star`.

.. note::

   Column 15 is the code's internal energy *variable*, whose meaning depends on
   ``nintvar``, and it is not the same quantity as column 6 of ``parent.sph``.
   Compare columns 1 to 5, which are unambiguous.
