      subroutine relax
      use gpusph_mod, only: gs_direct
      include 'starsmasher.h'
      include 'mpif.h'
      integer i,ierr
      real*8 trelaxuse,trelaxmin,trelaxmax
      real*8 trelaxeff,amtotauto,r2maxauto
      logical autodone
      save autodone
      data autodone /.false./

c     note: trelax and other parameters must be set-up previously.
c     nrelax=0 not a relaxation calculation                    
c     nrelax=1 for simple drag force
c     nrelax=2 for drag + centrifugal
c     nrelax=3 for drag + centrifugal + coriolis 
c     separation (set-up binary configuration)

c      write(69,*)'entering relax with nrleax=',nrelax,gonedynamic

c     trelax=0 in sph.input asks for the drag schedule to be taken from the model
c     rather than set by hand.  It is derived here, on the first call, rather than
c     in init.f: initialize_parent runs a full force evaluation -- and so reaches
c     this routine -- before it returns to init, so anything set there would arrive
c     one step late.  Doing it here also works for every initializer without
c     touching any of them.
c
c     From the dynamical time t_dyn = sqrt(R^3/M) in code units (G=1), with R the
c     outermost particle radius:
c
c       trelax  = 4 t_dyn   The fundamental oscillation period, which is the drag
c                           timescale that damps it fastest, scales with t_dyn.
c                           Measured on two stars that bracket the intended use:
c                           a 5.4 Msun AGB giant gives 3.91 t_dyn and a 0.4 Msun
c                           M dwarf 4.43, so 4 is within 10% of both.  The spread
c                           is real -- it reflects central concentration and the
c                           run of Gamma_1 -- but a 10% error in trelax moves the
c                           relaxed model's residual motion by only 2-3%, which is
c                           why a single constant is good enough here.
c       treloff = 10 trelax The oscillation envelope decays with an e-folding time
c                           equal to trelax itself (measured 10558 and 10672 in two
c                           independent runs), so ten of them buys ten e-foldings.
c
c     For a star whose envelope is soft enough that Gamma_1 approaches 4/3 the
c     period lengthens sharply and 4 t_dyn will underestimate it.  If that is
c     suspected, measure the period directly: relax briefly with trelax=1.d30 and
c     take the dominant frequency of the kinetic energy, which oscillates at twice
c     the mode frequency.
c
c     The derivation below takes the distance from the origin to the farthest
c     particle, together with the mass of everything in the box.  For a single
c     star centred on the origin that distance is the stellar radius.  A binary
c     is centred on the centre of mass of the pair, so the farthest particle is
c     on the far side of the more distant component rather than on the outside
c     of either star, and the distance is essentially the separation.  The
c     dynamical time that comes back belongs to the orbit, not to either star.
c     A corotating run settles trelax in initialize_corotating when it is set
c     up and in init when it is resumed, so arriving here with trelax=0 and
c     nrelax>=2 means neither of those applied.  Stop, rather than carry on
c     with a number derived from the wrong object.
      if(trelax.eq.0.d0 .and. nrelax.ge.2) then
         if(myrank.eq.0) then
            write(69,*)'relax: trelax=0 cannot be derived for nrelax>=2,'
            write(69,*)'relax: because the star is not alone in the box.'
            write(69,*)'relax: set trelax explicitly in sph.input.'
         endif
         stop 'relax: trelax=0 needs nrelax<2'
      endif

c     nrelax=0 is a dynamical run, where relax adds no force at all.  The
c     radius and mass below are measured over every particle in the box, so
c     for a hyperbolic encounter they describe the separation of the two
c     stars rather than the size of either, and the schedule derived from
c     them would be meaningless.  Nothing reads it at nrelax=0, but log0.sph
c     would report a drag schedule the run does not have.  Derive only for an
c     actual relaxation.
      if(trelax.eq.0.d0 .and. nrelax.ne.0 .and. .not.autodone) then
         amtotauto=0.d0
         r2maxauto=0.d0
         do i=1,ntot
            amtotauto=amtotauto+am(i)
            r2maxauto=max(r2maxauto,x(i)**2+y(i)**2+z(i)**2)
         enddo
         tdynauto=sqrt(sqrt(r2maxauto)**3/amtotauto)
         trelax0auto=4.d0*tdynauto
c     trelax=0 asks for the drag timescale to be derived, not for treloff to be
c     overridden.  A treloff given in sph.input is a deliberate choice and is
c     kept; only treloff=0 asks for it to be derived too.
         if(treloff.eq.0.d0) then
            treloff=10.d0*trelax0auto
            if(myrank.eq.0) write(69,*)
     $           'relax: treloff=0, so it is derived as 10*trelax'
         else if(myrank.eq.0) then
            write(69,*)'relax: keeping treloff from sph.input =',treloff
         endif
         autodone=.true.
c     Adopt the derived value rather than leaving trelax at zero and carrying
c     the answer separately.  dump writes trelax into every snapshot header, so
c     a run that left it at zero recorded a zero there and told anyone reading
c     the file later that no drag timescale had been chosen, when one had.  A
c     corotating binary built from such a snapshot is the case that noticed.
         trelax=trelax0auto
         if(myrank.eq.0) then
            write(69,*)'relax: trelax=0, so the drag schedule is derived:'
            write(69,*)'relax:   radius  =',sqrt(r2maxauto)
            write(69,*)'relax:   mass    =',amtotauto
            write(69,*)'relax:   t_dyn   =',tdynauto
            write(69,*)'relax:   trelax  =',trelax0auto
            write(69,*)'relax:   treloff =',treloff
            if(t.gt.0.d0) then
               write(69,*)'relax: NOTE resuming at t=',t,': the schedule was'
               write(69,*)'relax: re-derived from the current star, which has'
               write(69,*)'relax: relaxed and so is slightly smaller than the'
               write(69,*)'relax: one it started from.'
            endif
         endif
      endif

      trelaxeff=trelax
c     autodone is what guarantees trelax0auto has been assigned.  A dynamical
c     run left at trelax=0 now skips the block above, so without this test it
c     would read trelax0auto before anything set it.
      if(trelax.eq.0.d0 .and. autodone) trelaxeff=trelax0auto

c     (gs_direct: the accelerations that the GPU made have the drag in them)
      if (nrelax.eq.1 .and. .not.gs_direct) then
         trelaxuse=trelaxeff
         trelaxmin=1.d30
         trelaxmax=-1.d30
c     a negative trelax is a time that goes with the density.  Each rank has
c     found the densities of its own particles only, and the drag of all of
c     them is found here by every rank
         if(trelax.lt.0.d0 .and. nprocs.gt.1)
     $        call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,rho,
     $        recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)

!$omp parallel do schedule(static) private(i) firstprivate(trelaxuse) reduction(min:trelaxmin) reduction(max:trelaxmax)
         do i=1,ntot
            if(trelax.lt.0.d0) then
c     (sqrt, not **0.5d0: in a loop the compiler makes the power as a square
c     root where it takes several particles at a time and as a power for the
c     few that are left, and the last digits of the two may differ: which
c     particles are left depends on the number of threads)
               trelaxuse=-trelax/sqrt(rho(i))
               trelaxmin=min(trelaxmin,trelaxuse)
               trelaxmax=max(trelaxmax,trelaxuse)
            endif
            vxdot(i)=vxdot(i)-(vx(i)+omega_spin*y(i))/trelaxuse
            vydot(i)=vydot(i)-(vy(i)-omega_spin*x(i))/trelaxuse
            vzdot(i)=vzdot(i)-vz(i)/trelaxuse
         enddo
         if(trelax.lt.0.d0 .and. myrank.eq.0)
     $        write(69,*)'trelax min, max:',trelaxmin, trelaxmax
      else if (nrelax.eq.2) then
         if(.not. gonedynamic) call getomega2
c     add in centrifugal acceleration, since velocity is measured in 
c     corotating frame
!$omp parallel do schedule(static) private(i)
         do i=1,ntot
            vxdot(i)=vxdot(i)-vx(i)/trelaxeff+omega2*x(i)                     
            vydot(i)=vydot(i)-vy(i)/trelaxeff+omega2*y(i)                     
            vzdot(i)=vzdot(i)-vz(i)/trelaxeff
         enddo
      else if (nrelax.eq.3) then
         if(.not. gonedynamic) call getomega2
c     add in centrifugal and coriolis acceleration, since velocity
c     is measured in corotating frame
!$omp parallel do schedule(static) private(i)
         do i=1,ntot
            vxdot(i)=vxdot(i)-vx(i)/trelaxeff+omega2*x(i)+2.d0*omeg*vy(i)
            vydot(i)=vydot(i)-vy(i)/trelaxeff+omega2*y(i)-2.d0*omeg*vx(i)
            vzdot(i)=vzdot(i)-vz(i)/trelaxeff
         enddo
      endif

      return
      end

      subroutine getomega2
      include 'starsmasher.h'
      real*8 momentofinertia, numerator
      integer i

c     calculate omega so that the total net force (pressure+
c     gravity+centrifugal) on the centers of mass is zero)
      momentofinertia=0.d0
      numerator=0.d0
      do i=1,ntot
         momentofinertia=momentofinertia+am(i)*(x(i)**2+y(i)**2)
         numerator=numerator+am(i)*(x(i)*vxdot(i)+y(i)*vydot(i))
      enddo
      omega2=-numerator/momentofinertia
      omeg=sqrt(omega2)
      if(myrank.eq.0) write (69,'(2(a,g15.7))') 'omega2=',omega2
      
      end
