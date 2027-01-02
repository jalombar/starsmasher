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
on.  A resumed run does not append to the earlier file.  The numbers go on past
9 (``energy10.sph``, ``log10.sph``, ...), so a script that reads all the stages
must sort them by number: by name, ``energy10.sph`` comes before
``energy2.sph``.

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

   A position, velocity, internal energy or smoothing length that is a NaN or an
   infinity stops the run in the step where it appears, with a list of the first
   particles that have one on standard error and in ``log0.sph``, and a non-zero
   exit code.  With block steps (``nblock=1``) it stops when the energies are next
   summed, at a full synchronization.  Nothing is written after it, so ``restartrad.sph`` and the last
   ``out*.sph`` are good to start again from, with smaller Courant numbers.

   A step of zero, or one so short that the time stays the same number, stops the
   run too, with the particles whose internal energy is negative.  A gas particle
   gets there when it loses more heat in one step than it has.  It then has no
   pressure, and once its neighbors have moved away no signal speed either, and
   the time would not move any more.  Start again from an ``out*.sph`` written
   before that, with a smaller ``cn1`` and ``cn3``.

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

The run does not wait for the disk.  A thread writes the file while the next steps
are made, and the same for ``restartrad.sph``, so a file is complete a moment after
the step it belongs to.  The run waits for it before it makes the next one and before
it ends, and a file that cannot be written stops the run.  The bytes are those of an
ordinary Fortran ``write``: the first file of every run is written that way and
compared, and if the compiler writes its records differently the run writes all of
them that way.  ``log0.sph`` says which of the two it is after the first file.
``STARSMASHER_DUMPWAIT=1`` in the environment makes the run write every file itself
and wait for it.

With ``nhdf5=1`` in ``sph.input`` (and a code built with ``make HDF5=1``) each
snapshot is also written as ``out*.h5``, in HDF5, which Python reads directly, and
with ``nhdf5=3`` only as an HDF5 file of a third of the size; see :doc:`hdf5`.

``restartrad.sph``
~~~~~~~~~~~~~~~~~~

The same format as ``out*.sph``, written every 1000 iterations and overwriting
the previous one, so a run that dies loses at most that much work.  With block
timesteps (``nblock=1``) it is written instead at the first moment all particles
are in step (every ``dtmaxblk``) at least 1000 substeps after the previous one,
so that it holds exactly what an ``out*.sph`` written then would.

The new checkpoint is written as ``restartrad.new`` and takes the name
``restartrad.sph`` when it is whole, so a run stopped while it writes (the time
limit of a queue, a full disk) still leaves the checkpoint before.  The
``out*.sph`` are written in the same way, as ``out*.new``, so an ``out*.sph`` is
always whole.  A ``*.new`` found in the directory of a run that has ended is half
a file and can be deleted.

If it is present in the directory when a run starts, the code continues from it
instead of starting afresh.  That makes it a deliberate control as well as a
safety net: copying any ``out*.sph`` onto ``restartrad.sph`` restarts the run
from that snapshot, which is how you back up past a point where something went
wrong.

The number of an ``out*.sph`` is its time in units of ``dtout`` (its step in units
of ``-dtout`` when ``dtout`` is negative).  A run resumed with another ``dtout``
therefore goes on with other numbers, from the next multiple of the new ``dtout``.
With a larger one they are lower than before, and the snapshots written with the
old one from that number on are written over: the run says so when it starts if
the next file is already there.  Move the older snapshots away to keep them.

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
