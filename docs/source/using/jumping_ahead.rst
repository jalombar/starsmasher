Jumping ahead on a wide orbit
=============================

A grazing encounter between a star and a black hole often leaves the star bound,
on an orbit so eccentric and so wide that the next pericentre passage could be tens of
thousands of dynamical times or more away.  For all but the last little while of the orbit, the two bodies are a
two-body problem with a star quietly ringing inside it.

StarSmasher can skip the part handled by a Kepler two-body orbit.  The routine is ``jumpahead,`` in
``parallel_bleeding_edge/src/skipahead.f``.  It
measures the orbit the two components are on, solves the two-body problem
analytically, and puts the system back down at a smaller separation on the
*infalling* branch of the same orbit, with every particle's position and
velocity relative to its own component untouched.  The hydrodynamics resumes
from there.

Where this has been used
------------------------

The technique goes back to the binary-disruption simulations of `Antonini,
Lombardi & Merritt (2011), ApJ 731, 128
<https://ui.adsabs.harvard.edu/abs/2011ApJ...731..128A/abstract>`_, whose
Section 3.3, "Timescale considerations and orbital advancement", sets out the
argument: the thermal timescale of a bound star is :math:`10^5` to :math:`10^7` yr, far longer
than an orbital period, so the star's structure barely changes over an orbit and
nothing is lost by advancing it analytically.  They wait at least eight days
after periapsis before measuring the orbital elements, and check the
approximation against runs that integrate the orbit in full.

`Godet et al. (2014), ApJ 793, 105
<https://ui.adsabs.harvard.edu/abs/2014ApJ...793..105G/abstract>`_ use the same
treatment for the repeated partial stripping of a donor by an intermediate-mass black hole in
HLX-1.  Their Section 6.1 explains that once the donor "has retreated
sufficiently far from the black hole to become stabilized (typically about 100
dynamical timescales after periapsis), we employ the analytic Kepler two-body
result to advance the orbit to the same separation but now with the donor
infalling toward the BH", and "during this advancement of the orbit, we excise
from the simulation any particles that have been stripped from the star".
Sections 5 and 6 of the same paper discuss how sensitive the orbital evolution
is to the phase of the star's oscillation at pericentre, which is worth reading
before deciding what to do about artificial viscosity.

`Kıroğlu et al. (2023), ApJ 948, 89
<https://ui.adsabs.harvard.edu/abs/2023ApJ...948...89K/abstract>`_ call it
orbital regularization in their Section 2.2: for :math:`M_{\rm BH} > 100\,M_\odot` at :math:`r_p = r_{\rm T}` the
remnant comes away with :math:`e > 0.999` and :math:`a > 10^4\,R_\odot`, an
orbital period of order ten years, or :math:`\sim 10^5` dynamical timescales.
They also record the choices that go with it: jump once the star has receded far
enough that the orbital elements are well determined and the star is close to
hydrostatic equilibrium; turn artificial viscosity off for the leg that follows,
so that oscillations in the remnant can be followed cleanly; and accept that all
debris bound to the black hole is treated as accreted, which is harmless when
:math:`M_{\rm BH} \gg M_*`.

Turning it on
-------------

All eight parameters below are set in ``sph.input``.  Set ``tjumpahead``,
``rjump`` or ``rjumpfactor`` to arm a jump. The rest refine it.

``tjumpahead``
   The time at which the jump happens.  The default, ``1d30``, never fires.  Any
   other value is a deliberate request and is honoured.  The code stores it
   negated, and that negative sign is what tells ``changetf``, which revises the
   run's own schedule at every output, to leave the jump time alone.  ``main.f``
   compares against its absolute value.

``rjump``
   A separation instead of a time.  At every output, once the two bodies are at
   least ``rjump`` apart, on a bound orbit, and moving away from each other, the
   jump is scheduled for the next iteration.  The default, ``1d30``, never fires.
   Because ``main.f`` re-arms the trigger after each jump, a run with ``rjump``
   set jumps again on every passage that recedes past it, with no restart in
   between, which is what a sequence of repeated partial disruptions needs.  The
   test is made in ``changetf``, so setting ``rjump`` also makes the code
   analyse the system at every output and write ``ecc*.sph``, as a negative
   ``tf`` does; unlike a negative ``tf``, it leaves ``tf`` alone, except to end
   the run once the star has been destroyed (see ``ndtoutafter``).  Each test is
   logged to ``log*.sph`` as ``ecc12,dotproduct,dbg,rjump=``, and a jump it
   triggers as ``MIGHT AS WELL JUMP!``.  Set ``rjump`` or ``rjumpfactor``, not
   both; the code stops if it finds both.

``rjumpfactor``
   The jump separation in units of the current tidal radius, instead of the
   fixed ``rjump``.  The default, ``0``, never fires; a value such as ``10``
   turns on automatic jumping exactly as ``rjump`` does.  At every output the code finds,
   for each of the two bodies, the radius :math:`R` about its centre of
   mass that encloses ``rjumppercent`` percent of its mass (95% by default), and sets

   .. math::

      r_{\rm jump} = f\,\max\left[R_1\left(\frac{M_2}{M_1}\right)^{1/3},\;
                                    R_2\left(\frac{M_1}{M_2}\right)^{1/3}\right],

   which for a star and a black hole is :math:`f\,R_*(M_{\rm BH}/M_*)^{1/3}`.
   Because it is remeasured, a star that has been puffed up by earlier passages
   has to recede farther before it jumps, and so has longer to settle.
   :math:`R` is binned exactly as ``rstar95`` and ``rstar99`` in
   ``massAndMore.out``, so with ``rjumppercent`` 95 or 99 the two can be compared
   directly.  Each value is logged to ``log*.sph`` as
   ``rstarb,rstarg,rtidal,rjump=``.  As the star recedes and settles, its
   :math:`R` shrinks, and ``rjump`` with it, so the jump comes once the
   separation and the falling ``rjump`` cross.

   Because the star re-enters at ``reentryfactor`` times the separation it
   jumped from (see below), ``rjump`` has to stay above the periastron
   separation divided by ``reentryfactor``.  A star that loses mass on every
   passage can shrink :math:`R`, and ``rjump`` with it, below that.  A 0.72
   :math:`M_\odot` red giant partially disrupted at :math:`\beta=1`, run with
   ``reentryfactor=0.5``, saw its :math:`r_{90}` fall from 2.95 to 1.24 in four
   passages, and ``rjump`` from 6600 to 2814.  The fourth jump would have put
   the star at 1429, inside periastron (1469), where the orbit cannot place it.
   The code then stops with ``jumpahead: sep0 inside periastron`` in the log.
   A fixed ``rjump`` re-enters every passage at the same place and cannot do
   this, and it is the safer choice for a giant, whose :math:`R` lies in a thin
   envelope that every passage strips.

``rjumppercent``
   The percentage of a body's mass enclosed by the radius :math:`R` in the tidal
   radius that ``rjumpfactor`` multiplies.  The default is ``95``; ``99`` gives
   the :math:`r_{99}` used before this parameter existed.  A smaller percentage
   is less sensitive to the few particles thrown farthest out by a passage.
   Ignored unless ``rjumpfactor`` is set.

``reentryfactor``
   Where the jump puts the star back, as a fraction of the separation
   :math:`r_{12}` it jumped from: ``sep0`` is ``reentryfactor`` times
   :math:`r_{12}`, on the infalling branch of the same orbit.  The default,
   ``1``, re-enters at the separation the star left, as the published runs
   did, so the star meets tides on the way in no stronger than those it had
   on the way out.  A smaller value skips more of the orbit, but the tidal
   field at re-entry is ``1/reentryfactor**3`` times stronger
   than at the jump: 8 times for ``0.5``.  The code stops at start-up unless
   the value is above 0 and at most 1, and at a jump whose ``sep0`` would not
   lie outside periastron.  Applies to jumps set by ``tjumpahead`` as well as
   to automatic ones.

``ndtoutafter``
   How long a run with automatic jumping on goes on once its star has been destroyed,
   in units of ``dtout``.  The default is ``100``.  When the star is gone and a
   point mass is the only body left, there is nothing more to jump for, and the
   ``tf`` in ``sph.input`` is usually far too late, so the run stops
   ``ndtoutafter*dtout`` later (or at ``tf``, if that comes first) instead of
   writing snapshots of the debris for the rest of ``tf``.  The moment is logged
   as ``star destroyed by t=``.  The end time is saved as ``tf`` in the
   snapshots, so a run restarted after the destruction keeps it.

``throwaway``
   Whether the debris is discarded.  The default is ``.true.``, which is what
   the papers do.  See `Discarding the debris`_.

``internal_energy_fraction``
   How much of a particle's specific internal energy is allowed to help unbind
   it when the particles are sorted into components.  The default is ``0``.
   See `Which particle belongs to which body`_.

``tf``
   Not required for a jump, but set it negative anyway.  A negative ``tf`` lets
   the code revise its own stopping time, and makes it analyse the system at
   every output and write ``ecc*.sph``, which is how you follow the orbit.

That is the whole interface.  Put ``tjumpahead`` in ``sph.input`` and run.  Or put in ``rjump``, and every
passage jumps once the star has receded that far.  It can go in from the start, or be
added later and the run resumed from ``restartrad.sph``, which is useful when
you would rather look at the first passage before committing to a jump time.

A restart reads ``tjumpahead`` from ``sph.input`` again, and the dump says
whether a jump was still pending.  A time later than the dump's ``t`` is
honoured, whether or not the run has jumped before.  A time that ``t`` has
already passed makes the jump only if the dump still had one pending; otherwise
it is taken as already made and ``log*.sph`` says ``not jumping``, so the line
can stay in ``sph.input`` across restarts.  To jump as soon as possible after a
restart, give a time just after the dump's ``t``.

Choosing when to jump
---------------------

Jump too early and the orbital elements are still changing and the star is not
back in equilibrium. Jump too late and you have paid for the integration you
were trying to avoid.

A separation that works
~~~~~~~~~~~~~~~~~~~~~~~

The prescription used in the published intermediate-mass black hole runs is a
separation,

.. math::

   r_{\rm jump} = 1.7 \left(\frac{M_{\rm BH}}{M_*}\right)^{1/3}
                  \max(r_p,\, r_{\rm T}),

which for :math:`r_p \le r_{\rm T}` is the same as
:math:`1.7\,(M_{\rm BH}/M_*)^{2/3} R_*`.  The coefficient comes from watching
what the debris does.  Measuring the star-black hole separation in
:math:`r_p = r_{\rm T}` runs with a 1 :math:`M_\odot` star, and writing
:math:`\sigma` for :math:`(M_{\rm BH}/M_*)^{1/3}\max(r_p,r_{\rm T})`:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Separation
     - What has happened by then
   * - :math:`1.4\,\sigma`
     - the first bound debris has fallen back to the black hole
   * - :math:`1.7\,\sigma`
     - the debris stream is just starting to self-intersect, and the disc radius
       has stopped growing
   * - :math:`2.0\,\sigma`
     - that material has been round once more

1.7 is the last moment before shocks from self-intersection begin to matter,
which is what makes it the right place to jump in a run with the artificial
viscosity turned off: there is nothing yet for the viscosity to do.  It is the
same criterion Kıroğlu et al. describe from the other end, noting that for
:math:`r_p \gtrsim r_{\rm T}` that separation is reached just as the stream
starts to self-intersect.

For :math:`M_{\rm BH}/M_* = 5, 10, 100, 200, 500` and 1000 the coefficient
:math:`1.7(M_{\rm BH}/M_*)^{1/3}` comes to 2.9, 3.7, 7.9, 9.9, 13.5 and 17.  At
the low end that is only a few tidal radii, close enough that the star may not
have finished being disrupted, so look at a snapshot before trusting the number.

Setting up
~~~~~~~~~~

Put the executable and the star in an empty directory::

    $ mkdir jump && cd jump
    $ cp ../parallel_bleeding_edge/parallel_bleeding_edge_gpu_sph .
    $ cp ../example_input/collision/sph.start1u .

``sph.init``::

     &INITT
     INAME='hyp' ! "hyperbolic" collision (also works for parabolic and eccentric encounters)
     &END

``sph.input``.  Note the negative ``tf``, and that ``sph.start2u`` is
deliberately absent (so that a black hole is used instead)::

     &input
     tf=-9999, ! a negative final time can help to make things more automatic
     dtout=10, ! time in code units between output files
     sep0=60, ! initial separation
     rp=12.0d0, ! periapsis distance
     e0=0.995d0, ! initial eccentricity
     mbh=100.0d0, ! black hole mass in solar masses
     tjumpahead=45.0, ! time in code units to do an orbital jump
     reentryfactor=0.5, ! re-enter at half the jump separation
     &end

``throwaway`` needs no line: its default is already ``.true.``.  Run it::

    $ mpirun -np 4 ./parallel_bleeding_edge_gpu_sph

The first passage
~~~~~~~~~~~~~~~~~

Reading the ``out*.sph`` snapshots back gives the orbit tightening as it passes
pericentre, which is the tidal energy going into the star:

.. code-block:: text

    out0000.sph  t=  0.06  r= 59.93  rdot=-1.69  a= 2515.6  e=0.99523
    out0001.sph  t= 10.02  r= 42.12  rdot=-1.90  a= 2528.9  e=0.99526
    out0002.sph  t= 20.02  r= 21.82  rdot=-2.11  a= 4166.8  e=0.99712
    out0003.sph  t= 30.01  r= 15.67  rdot=+1.79  a= 1269.8  e=0.99054
    out0004.sph  t= 40.00  r= 36.09  rdot=+1.98  a= 1199.7  e=0.99002

Pericentre is at :math:`t\approx24`, and by :math:`t=40` the semimajor axis has
dropped from 2516 to 1200.  ``ecc*.sph`` carries the same story one row per
output.  Once the star is receding, ``log0.sph`` adds this at every output;
the numbers below are the ones from :math:`t=40`:

.. code-block:: text

    bound orbit with orbital period=   44277.381515463341
    the stars will take a long time to orbit, we might give up: ecc=  0.99313867634119102

The jump
~~~~~~~~

Everything that follows is from ``log0.sph``.  First the announcement, then
``compbest3`` sorting the particles, which takes three passes to converge:

.. code-block:: text

    jumping ahead at time t=   45.000532609753130
    ...
              nit        nchng           m1           m2           m3
                0        19702  7.98693      100.012      0.00000
                1           88  7.98637      100.013      0.00000
                2            0  7.98637      100.013      0.00000

The star is left with :math:`7.98637\,M_\odot`, and the black hole's component
has gained :math:`0.0130\,M_\odot` of debris bound to it.  Almost none of the
stripped mass is unbound: the ``mejecta=`` reported at the previous output is
:math:`3.9\times10^{-4}`.

Then the orbit, measured and solved:

.. code-block:: text

    eccentricity: r12=   45.7046568     am1=   7.98637468     am2=   100.012968
    reduced mass mu=   7.3957953400447867
    total orbital energy= -0.2275
    total angular momentum=    376.1      -0.4639E-03   0.7433E-03    376.1
    components of eccentricity vector=  -0.9932      -0.3172E-02  -0.1219E-05
    apastron separation rmax=   3498.6677841672463
    sep0=   22.852328392088165
    1st simple check: -0.22751752517881471      -0.22751752517881466
    semilatusrectum=   23.940548138731852   mu=   7.3957953400447867
      sep0=   22.852328392088165   ecc=  0.99315723880756224
    cos=   4.7947739105261220E-002  sin= -0.99884984572992441
    rdot(from semilatusrectum): -2.1069863876044512  rdot(from e): -2.1069863876044521

The separation has been halved, 45.70 to 22.85, as ``reentryfactor=0.5``
asks.  :math:`\sin\theta` is negative
and so is :math:`\dot r`, which is what puts the star on the infalling branch,
and the two independent ways of computing :math:`\dot r` agree to sixteen
digits.  The orbital energy agrees with the value reconstructed from :math:`e`,
:math:`\mu` and :math:`L` to the same precision.

Then the three energy analyses, before the jump, after it, and after the debris
has been discarded.  These are also the three lines written to
``jumpahead*.sph``, in the columns of ``energy*.sph``:

.. code-block:: text

                  t           epot           ekin           eint           etot         ajtot
       44.99822      -43.92045      17.29951       13.53356      -13.08738      376.6425
       44.99822      -61.39812      34.77565       13.53356      -13.08891      376.6425
       44.99822      -61.29525      34.73058       13.53313      -13.03154      376.2588

Line 1 to line 2 is the jump.  The internal energy is identical to every digit
printed, because nothing was done to the star, and so is the total angular
momentum.  The potential and kinetic energies both change, and should: the star
has been moved from :math:`r=45.7` to :math:`r=22.9`, so it is deeper in the
black hole's potential and moving faster.  The total energy moves in the fifth
digit.

Line 2 to line 3 is the mass removal (if throwaway is set to .true.):

.. code-block:: text

    now we throw away some particles:
    mass thrownaway=   1.3416840884748770E-002
    new ntot=       17729

``etot`` falls from :math:`-13.0889` to :math:`-13.0315` and ``ajtot`` from
376.64 to 376.26, which is what the deleted particles carried off with them.

``m1m2rp.sph`` records the result:

.. code-block:: text

       17728.000000000000        1.0000000000000000        12.000000000000000
       7.9863746823827269        100.01296764968698        12.000000000000000

17728 SPH particles in the star, one point mass, and ``rp=12``; then the
component masses.  The second component weighs :math:`100.0130`, the black hole
plus the debris bound to it, and that is the mass the Kepler solve used.  The
point particle itself is still exactly :math:`100`, so the leg that follows is
integrated with the original ``mbh``.

What it bought
~~~~~~~~~~~~~~

With :math:`a = 1755` and :math:`e = 0.99316` the orbital period is 44464 code
units.  Kepler's equation gives the time of flight from :math:`r=45.7` outbound,
around apocentre at 3499, back to :math:`r=22.9` infalling: 44439 code units, or
99.94% of a full period.  The whole run up to the jump spans 45.

The snapshots after the jump show the star going straight back in and round
again:

.. code-block:: text

    out0005.sph  t= 50.00  ntot=17729  r= 13.44  rdot=-1.30  a=1748.2  e=0.99313
    out0006.sph  t= 60.00  ntot=17729  r= 24.75  rdot=+2.10  a= 881.6  e=0.98641

The second pericentre passage is over by :math:`t\approx53`, and the semimajor
axis has halved again.  Without the jump it would have arrived somewhere near
:math:`t = 45000`.

How it works
------------

Which particle belongs to which body
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Kepler solve needs two bodies, so before anything else the particles have to
be divided between them.  ``compbest3``, in ``compbest3.f``, determines the mass,
the center of mass, and center of mass velocity of
each of the two components.  

The algorithm is the one set out in Section 2.2, "Analysis of Hydrodynamics", of
`Kremer et al. (2022), ApJ 933, 203
<https://ui.adsabs.harvard.edu/abs/2022ApJ...933..203K/abstract>`_.  The code does a
two-body binding test applied particle by particle.

Each component :math:`j` has a mass :math:`M_j` and a centre.  The centre of the
star is its **densest particle**; the centre of the black hole and whatever is
bound to it is the **point particle itself**.  The centres are found at the
start of each call.  A particle that joins a component during the iteration
never replaces its centre, however dense it is; if the centre particle itself
leaves, the densest particle remaining takes over.  Mergers are not decided
here but afterwards, in ``changetf``.  Particle :math:`i` counts as
bound to component :math:`j` when

.. math::

   \frac{1}{2}v_{ij}^{2} + f_u\,u_i - \frac{GM_j}{d_{ij}} < 0,

where :math:`v_{ij}` is the particle's velocity relative to that component's
center-of-mass velocity, :math:`d_{ij}` is its distance from that component's
center, :math:`u_i` is its specific internal energy, and :math:`f_u` is the
``sph.input`` parameter ``internal_energy_fraction``.  (The array holding
:math:`f_u u_i` is called ``enth`` in the source, but what it scales is specific
internal energy and not enthalpy: whichever variable the run actually
integrates, :math:`A`, :math:`\ln A` or :math:`u`, is converted back to
:math:`u_i` first.)

Three rules settle the rest:

* A particle bound to more than one component goes to the one whose center is
  **closer**, not to the one it is more tightly bound to.
* A particle bound to neither body is ejecta, which the code calls component 4.
* A point mass never changes component.  Point masses are sorted once, on the
  first call, and stay put, so the black hole anchors its component for good.

The masses and centers are then recomputed from the new membership and the test
repeated, until a pass moves nobody.  That loop is the ``nit``/``nchng`` table
in ``log0.sph``.

A body left holding between one and four SPH particles is dissolved
into the ejecta, on the grounds that it is not a star, unless it holds a point
mass: a black hole with a few bound gas particles, or none, is still a body.
(Without that exception the first few particles bound to the black hole would
send it, for good, into component 4, and the orbit could no longer be
followed.)

Kremer et al. use :math:`f_u = 1`.  The default here is ``0``, following
Section 3.2 of `Nandez, Ivanova & Lombardi (2014), ApJ 786, 39
<https://ui.adsabs.harvard.edu/abs/2014ApJ...786...39N/abstract>`_, who set the
two side by side as the "conventional" and "abridged" definitions and adopt the
abridged one.  Their objection to counting :math:`u_i` is that it declares
material unbound on the strength of heat it never gets to spend: the particles
it mislabels are shock-heated ones sitting beside the companion with a large
:math:`u_i` and almost no velocity, and they are still sitting there at the end
of the run, having neither radiated that heat nor passed it to a neighbour.
With :math:`f_u = 0` the internal energy of the ejecta falls as adiabatic
expansion says it should; with :math:`f_u = 1` it stays high.

At a well-chosen jump time the setting should barely matter, and that is an
argument for jumping late rather than for ignoring the parameter.  What the
test weighs is :math:`f_u u_i` against :math:`GM_j/d_{ij}`, and by
:math:`r_{\rm jump}` those two are far apart for almost every particle: the
star has had tens of dynamical times to return to hydrostatic equilibrium, so
its material is bound by a wide margin, and the debris has expanded and cooled
adiabatically, so :math:`u_i` out there is small.  Only material still hot from
the pericentre shock lies near the boundary, and waiting is what removes it.
If flipping :math:`f_u` between 0 and 1 moves the masses in ``m1m2rp.sph``
appreciably, the jump was made too early.

.. dropdown:: The ancestor of the scheme

   The scheme's ancestor, cited by Kremer et al. and worth knowing about if you
   compare bound masses against older work, is Section 2.7 of `Lombardi et al.
   (2006), ApJ 640, 441
   <https://ui.adsabs.harvard.edu/abs/2006ApJ...640..441L/abstract>`_.  It
   differs from what runs here in four ways: distances are measured to each
   component's center of mass rather than to its densest particle, the binding
   test uses :math:`M_j - m_i` in place of :math:`M_j`, a particle must in
   addition lie closer to its component's centre than the two centres are to
   each other, and a tie is broken by the more negative energy rather than by
   the shorter distance.  It also carries a third, common-envelope component
   that the version here does not.

The two-body solve
~~~~~~~~~~~~~~~~~~

From the two component masses and their centre-of-mass positions and velocities
the routine forms the reduced mass :math:`\mu`, the orbital energy
:math:`E_{\rm orb}`, the angular momentum :math:`\mathbf{L}`, and the
eccentricity vector

.. math::

   \mathbf{e} = \frac{\mathbf{v}\times\mathbf{L}}{k} - \hat{\mathbf{r}},
   \qquad k = G m_1 m_2,

the Laplace-Runge-Lenz vector scaled to have magnitude :math:`e`.  It is
conserved in the Kepler problem and points at pericentre, so it fixes the
orientation of the orbit as well as its shape.  As a check, :math:`e^2` computed
from the energy and angular momentum is compared against
:math:`|\mathbf{e}|^2`, and the run stops if they disagree by more than
:math:`10^{-14}`.

The new separation is then chosen, and the true anomaly that goes with it
follows from the orbit equation,

.. math::

   \cos\theta = \frac{1}{e}\left(\frac{\alpha}{r} - 1\right),
   \qquad \alpha = \frac{L^2}{\mu k},

with :math:`\theta` taken *negative*.  :math:`\theta = 0` is pericentre, so a
negative :math:`\theta` is the pre-pericentre branch: the star is placed where it
is falling in, not where it is climbing out.  The radial velocity :math:`\dot r`
is taken negative for the same reason.

.. note::

   The papers advance the orbit to the *same* separation the star had reached,
   and so did the version of the code the published runs were made with.  That
   is the default, ``reentryfactor=1``.  For a while the code instead halved
   it, ``sep0=0.5d0*r12``, and ``reentryfactor=0.5`` reproduces runs made
   then.  Halving skips more of the orbit, at the cost of resuming the
   hydrodynamics closer in, where the tides are 8 times stronger, and it breaks
   the property the published runs relied on, that the separation after a jump
   equals the separation before it, so each passage takes the same time to
   reach the next pericentre.

Each particle is then translated and boosted by the difference between its
component's new and old centre-of-mass state.  Every particle keeps its position
and velocity *relative to its own component*, so the star's internal structure,
its spin, and whatever oscillation the encounter left it ringing with all carry
across untouched.  That is the approximation the whole method rests on, and it
is what Antonini et al. justify with the thermal timescale argument.

.. warning::

   **The simulation clock does not advance.**  ``t`` goes on from the time of
   the jump as if nothing had happened.  The orbital time that was skipped, which is
   most of a period, is simply not counted.  Every time in ``log*.sph``,
   ``energy*.sph``, ``ecc*.sph`` and the ``out*.sph`` headers after a jump is a
   time with the wide part of the orbit cut out of it.  If you need real elapsed
   time, add the Kepler time of flight yourself, from the :math:`a` and
   :math:`e` printed in the log.

.. dropdown:: Synchronising the leapfrog first

   The integrator is a leapfrog, so velocities and internal energies are half a
   step ahead of the positions.  ``jumpahead`` rolls them back by
   :math:`\mathrm{d}t/2` so that everything refers to one instant, recomputes
   densities, smoothing lengths and gravity, and writes the energy summary to
   the log between ``***analyze system right before jump ahead:***`` and
   ``***done analyzing system right before jump ahead***``.  The matching pair
   after the jump is what you compare it against.  At the end, ``lfstart``
   restarts the leapfrog, which leaves ``t`` half a step ahead of the positions
   again.

.. dropdown:: Rotating the new orbit into place

   The positions and velocities are worked out in the orbital plane, so they
   have to be rotated into the simulation frame.  Three Euler angles do it:
   :math:`\theta_1` from :math:`\hat{\mathbf{L}}\cdot\hat{\mathbf{z}}`,
   :math:`\phi_1` from the line of nodes, and :math:`\psi_1` chosen so that
   applying the rotation to :math:`(-e,0,0)` reproduces the eccentricity vector
   measured before the jump.  The new orbit therefore lies in the same plane as
   the old one and has pericentre in the same direction.  Nothing about the
   orbit changes except where along it the star sits.

.. dropdown:: The five checks

   Before any particle is moved, the reconstructed separation, orbital energy,
   angular momentum, eccentricity and semi-latus rectum must each match the
   measured value to one part in :math:`10^{8}`, and the run stops if any does
   not.  A jump that runs to completion has already proved that it conserved the
   orbit.

.. _Discarding the debris:

Discarding the debris
~~~~~~~~~~~~~~~~~~~~~

With ``throwaway=.true.``, the default, every particle that is neither a point
mass nor a member of the surviving body's component is deleted, the particle
count is compacted, and the mass removed is reported as ``mass thrownaway=``.
That covers both the material thrown to infinity and the material left bound to
the black hole.  If fewer than ``nnopt`` particles survive, the run stops rather
than continue with a star it cannot resolve.  When there is no point mass
anywhere, as in a star-star encounter, there is no accretor either, so both
bodies are kept and only material bound to neither goes.

With ``throwaway=.false.`` nothing is deleted, and the particles in neither body
are each moved with whichever body they are more tightly bound to.  The count is
logged as ``throwaway is off, so N particles belonging to neither body are
carried along``.  That is an approximation, since such a particle is not on
either body's orbit, but a better one than leaving the debris behind while both
bodies are moved out from under it.

Because nothing is removed, nothing is renumbered either: with
``throwaway=.false.`` the particle order is not changed by a jump.  Particle
:math:`i` in the snapshots after the jump is the same particle :math:`i` as
before it, and ``ntot`` is the same too, so a particle can be tracked straight
through.  With ``throwaway=.true.`` the survivors are compacted into a
contiguous block, which keeps them in their existing relative order but shifts
every index past the first deletion, so indices must not be compared across a
jump.

The Kepler solve uses the component masses from ``compbest3``, so debris bound
to the black hole is counted in the black hole's mass *for the purpose of the
orbit*.  The point particle's own mass is not increased, so the leg after the
jump is integrated with the original ``mbh``.  That is the approximation Kıroğlu
et al. describe and defend on the grounds that :math:`M_{\rm BH}\gg M_*`; if
your mass ratio is less extreme, this is the place to look first.

How much of the bound debris ought to count as accreted is a real question, and
the answer is "not all of it".  `Ayal, Livio & Piran (2000), ApJ 545, 772
<https://ui.adsabs.harvard.edu/abs/2000ApJ...545..772A/abstract>`_ find that
around 75% of the returned debris becomes unbound again for supermassive black
holes, and measurements on :math:`M_{\rm BH} = 500\,M_\odot` runs here put the
fraction that stays bound at 10% or less.  Since the black hole is far more
massive than anything being argued about, the hydrodynamics is essentially
unaffected by the choice, and accretion rates can be rescaled afterwards by
whatever factor a later reader prefers.

.. warning::

   Discarding the debris is not a neutral bookkeeping choice for the *orbit*.
   Test runs that kept the material bound to the black hole ended up on markedly
   more tightly bound orbits, and in cases where discarding it led to the star
   being ejected after a few passages, keeping it postponed the ejection or
   prevented it.  The question to ask is how the orbital period compares with
   the timescale on which the disc would really be cleared, by accretion and by
   feedback winds, neither of which is in the simulation.  For intermediate-mass
   black holes the orbital period is long enough that discarding is the better
   approximation.  For stellar-mass black holes it is much less clear, and the
   two settings are worth running against each other.

Checking that a jump was sane
-----------------------------

The routine stops the run itself if the reconstructed orbit does not match the
measured one, so the arithmetic needs no checking.  What is worth checking is
everything it does not guarantee:

* The three lines in ``jumpahead*.sph``.  ``eint`` and ``ajtot`` should be
  unchanged across the jump to every digit printed.  ``epot`` and ``ekin`` will
  both change, since the separation changed.  ``etot`` should barely move; if it
  moves by a percent, the two components are not well described as point
  masses, which usually means the jump was made too soon after pericentre.
* The component masses in ``m1m2rp.sph``.  The excess of the accretor's
  component over ``mbh`` is the debris treated as accreted, and is worth
  knowing: it is the mass the orbit was solved with but the point particle was
  not given.
* That the star was really relaxed when you jumped.  Nothing in the code checks
  this, and it is the assumption that matters most.
* That enough particles are left.  Each jump with ``throwaway=.true.`` removes
  some, and several passages in a row can leave a star without enough particles
  to find neighbours; an average neighbour count in single figures is not doing
  SPH any more, whatever the run says.  The code stops with ``not enough
  particles to continue`` only when fewer than ``nnopt`` survive, which is later
  than you want to find out.  ``ls -l out*.sph`` is the quick check: with
  ``throwaway`` on the snapshot size drops at every jump, so the file sizes show
  both where the jumps were and how much was lost.

There is also a self-test built into the routine.  ``skipahead.f`` carries two
commented-out lines, ``sintheta=-sintheta`` and ``rdot=-rdot``, flagged in the
source as a pair.  Uncomment both and the Kepler solve puts the system back
exactly where it already was, so the jump becomes the identity while everything
around it still runs: the component split, the rotation, the particle move, the
five checks.  Anything that moves is then a bug.  It is the first thing to reach
for after touching the routine.

The same component finder runs in the post-processing.  ``compbest3.f`` is
shipped with the splot routines in ``splot_routines/`` as well, where option 71
calls it to build ``massAndMore.out``.  Bound masses quoted from a jump and
bound masses measured afterwards therefore come from the same algorithm.  That
copy has :math:`f_u = 0` built in and reads no ``sph.input``, so it agrees with
a run left at the default and not with one that sets
``internal_energy_fraction=1``.

.. seealso::

   :doc:`../reference/sph_input` for ``tjumpahead``, ``rjump``, ``throwaway``,
   ``internal_energy_fraction`` and ``tf``, and :doc:`output` for the files
   named here.
