!*********************************************************
!     Neighbour search for block steps when few particles need one.  A kd
!     tree is built from the positions at some moment and kept over many
!     substeps.  If no particle has moved more than dmax since then, two
!     particles now closer than r were closer than r+2*dmax when the tree was
!     built, so a search of the old tree with that larger radius finds every
!     current neighbour.  The candidates are then tested at their current
!     positions with the same arithmetic as a direct search and returned in
!     index order, so the result is identical to a direct search.  The tree
!     is rebuilt when dmax becomes large compared with the smallest smoothing
!     length being solved, which only bounds the number of extra candidates.
      module stale_tree_mod
      use kdtree2_module
      implicit none
      type(kdtree2), pointer :: stree => null()
      real(kdkind), allocatable :: sxb(:,:)
      real*8 :: sdmax = 0.d0
      integer :: sn = 0
      integer*8 :: nrebuild = 0, ncalls = 0
      end module stale_tree_mod
!*********************************************************
!     The kd tree over all the particles that rho_and_h needs when the GPUs leave it particles to solve, made while the GPUs solve the
!     others (rhoh_early_kd, called by the library of the GPUs between the launch of the kernels and the collection of their results).
!     It is the tree that rho_and_h makes itself from the same positions, by the same builder: only the moment at which it is made differs.
!     ek_array holds the positions the tree refers to; ek_tree is the tree, kept until rho_and_h takes it (ek_valid) or discards it.
      module kdearly_mod
      use kdtree2_module
      use hgroup_mod, only: hgfew
      implicit none
      real(kdkind), allocatable, target, save :: ek_array(:,:)
      type(kdtree2), pointer, save :: ek_tree => null()
      logical, save :: ek_valid = .false.
!     When the GPU leaves only a few particles (hg_fewmax at most) the tree is not made: their candidates are found by reading all the particles (hg_few_scan in
!     hgroup.f90).  They are nearly the same ones from one step to the next, so the candidates of those of the last call are found while the GPU solves (few), and
!     those of the others after it (few2).
      type(hgfew), save :: few,few2
      contains
      subroutine ek_discard
      if(ek_valid) call kdtree2_destroy(ek_tree)
      nullify(ek_tree)
      ek_valid=.false.
      end subroutine ek_discard
      end module kdearly_mod

      subroutine rhoh_early_kd
      use kdearly_mod
      include 'starsmasher.h'
      integer k
      call ek_discard
      if(allocated(ek_array)) then
         if(size(ek_array,2).ne.n) deallocate(ek_array)
      endif
      if(.not.allocated(ek_array)) allocate(ek_array(3,n))
!$omp parallel do simd schedule(static)
      do k=1,n
         ek_array(1,k)=x(k)
         ek_array(2,k)=y(k)
         ek_array(3,k)=z(k)
      enddo
      ek_tree => kdtree2_create(ek_array,sort=.false.,rearrange=.true.)
      ek_valid=.true.
      end subroutine rhoh_early_kd
!     The candidates of the particles numbered io(1:np) in the work of the rank (one rank: the particles themselves), out to the first search of their solve and
!     a margin.  A particle whose number is not one of the present ones is left out.
!     h: their guesses of h (particle io(k) has h(io(k)))
      subroutine rhoh_few(f,np,io,h)
      use kdearly_mod
      use hgroup_mod
      include 'starsmasher.h'
      type(hgfew) :: f
      integer np,io(np),k,m,id(hg_fewmax)
      real*8 r2(hg_fewmax),hg,h(*)
      double precision divv(nmax)
      common/commdivv/divv
      m=0
      do k=1,min(np,hg_fewmax)
         if(io(k).lt.1 .or. io(k).gt.n) cycle
         m=m+1
         id(m)=io(k)
         hg=max((h(io(k))-hfloor)*(1.d0+divv(io(k))*dt/3.d0),2.d-6*(h(io(k))-hfloor))
         r2(m)=(2.d0*max(hg,h(io(k)))*1.2d0)**2
      enddo
      call hg_few_scan(f,m,id,r2,n,x,y,z)
      end subroutine rhoh_few
!     The particles that the last call left to the CPUs (gs_list), while the GPU solves (gpusph_work in gpusph.f90).  h: a copy of the guesses, because the GPU may
!     be writing its results in hp
      subroutine rhoh_early_few(np,io,h)
      use kdearly_mod
      integer np,io(np)
      real*8 h(*)
      call rhoh_few(few,np,io,h)
      end subroutine rhoh_early_few
!*********************************************************
!     What a thread of rho_and_h needs for the particle it is solving: the
!     candidate neighbours (res(1:ncand), every particle within sqrt(r2last)
!     of it, with its squared distance) and its current block of the
!     neighbour list array.  Procedures called from the parallel region
!     must not share these, and a "private" clause does not reach the
!     internal procedures of rho_and_h, so they are passed as an argument.
      module hscratch_mod
      use kdtree2_module
      use hgroup_mod
      implicit none
      type hscratch
!        (padding: the records of the threads lie one after the other in an array, and a thread writes
!        r2last and ncand for every particle, so two records must not share a cache line)
         integer :: pad1(32)=0
         type(kdtree2_result), allocatable :: res(:)
         integer :: ncand=0, nfb=0
         real*8 :: r2last=-1.d30
!        the block of list() of this thread: the end of the list of the last
!        particle it solved (lpos), the end of the block (lend) and where the
!        list of the particle being solved starts (pstart); positions are
!        offsets, the entries being list(offset+1:offset+nn)
         integer :: lpos=0, lend=0, pstart=0
!        the list of candidates of the group of particles the thread is solving (hgroup.f90)
         type(hgscratch) :: g
         integer :: pad2(32)=0
      end type hscratch
      end module hscratch_mod
! 
! pretty much where everything happens
!
!*********************************************************
      subroutine advance
!     implements second-order accurate leap-frog sph step
      use gpusph_mod, only: gw_tree,gv_ok,gv_done,gw_enout,gw_vkept,gw_dlate,gi_pending,gi_hash,gi_fresh,gi_go,gi_drop,gi_allowed,&
           gi_sdev,gi_vold,gi_vsync,gi_shere,gi_wanted
      use enout_early_mod, only: eo_ready
      use gravrate_mod, only: gr_pred,gr_row
      use velpred_mod, only: vp_begin,vp_on,vp_n,vp_b,vp_c,vpax,vpay,vpaz,vqax,vqay,vqaz
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      integer i,nbad
      real*8 dthnew
!     the integration on the device (gpusph.f90, gi_*): the sum of the check made in the predictor loop
      double precision divv(nmax)
      common/commdivv/divv
      integer(8) ghash,gq
      integer gk
      real*8 gw(14)
      logical gsend
      integer kept
      integer(8), parameter :: gm1=-7046029254386353131_8, gm2=-4417276706812531889_8, gk1=-2960836687051489901_8
!     for the nintvar=12 handover below
      integer mylength,irank,ierr
      real*8 tswitchuse,rhocgsswitch,tswitch

!     variables used for radiative cooling portion of the code:
!         uorig=specific internal energy u particle would have achieved if no cooling
!         ttherm=thermal timescale
!         erad=energy lost to radiation
!         amnotte=mass not in thermal equilibrium
      real*8 uorig,ttherm,erad,amnotte
      common/lostenergy/ erad

      ! coming into this routine, positions, udot, and accelerations are a half-timestep
      ! behind the specific internal energies u and the velocities
      
      if(nblock.eq.1) then
         call advance_block
         return
      endif
      dth=0.5d0*dt

!     nintvar=12 and 32: hand over from the integrated entropy variable to the specific
!     internal energy u.  p=(gam-1)*rho*u=a*rho^gam, so u=a*rho^(gam-1)/(gam-1).
!
!     Two things fix where and how this is done.  It must happen at the TOP of
!     the step: uo is stored from u further down and udot is recomputed later in
!     the same step, so switching midway leaves uo in entropy units while udot
!     is in energy units.  And rho must be gathered first: rho_and_h
!     synchronises only hp, so rho(i) is valid solely for n_lower:n_upper on
!     each rank (compbest3, output and changetf each gather it before using it
!     globally).  Without that, most particles are converted with another
!     rank's density and the star clumps and dies.
!
!     tswitchtou<0 means "when the drag comes off".  That is read here rather
!     than at startup because trelax=0 lets relax.f derive treloff after init
!     has already run.
      if(iswitchtou.eq.1) then
         tswitchuse=tswitchtou
         if(tswitchtou.lt.0.d0) tswitchuse=treloff
         if(t.ge.tswitchuse) then
            mylength=n_upper-n_lower+1
            ! one collective gives every rank the whole array (formerly one gather per rank)
            call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,rho,&
                 recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)
            if(nintvar.eq.3) then
!     ln A back to u: invert the buoyancy for the temperature, then take the
!     energy of an ideal gas plus radiation at that temperature.
               do i=1,n
                  if(u(i).ne.0.d0) then
                     rhocgsswitch=rho(i)*munit/runit**3.d0
                     call getT_from_lna(u(i),rhocgsswitch,&
                          meanmolecular(i),-1.d0,tswitch)
                     u(i)=(1.5d0*boltz*tswitch/meanmolecular(i)&
                          +arad*tswitch**4/rhocgsswitch)&
                          /(gravconst*munit/runit)
                  endif
               enddo
            else
               do i=1,n
                  if(u(i).ne.0.d0) u(i)=u(i)*rho(i)**(gam-1.d0)/(gam-1.d0)
               enddo
            endif
            if(myrank.eq.0) then
               if(nintvar.eq.3) then
                  write(69,*)'nintvar=32: switched from ln A to u at t=',t
               else
                  write(69,*)'nintvar=12: switched from A to u at t=',t
                  write(69,*)'   largest |Gamma_1-gam|/gam while integrating a =',&
                       gam1maxdev
               endif
               write(69,*)'   (treloff=',treloff,', tswitchtou=',tswitchtou,')'
            endif
            nintvar=2
            iswitchtou=0
         endif
      endif

!     the device goes on by itself after the step (gi_go below): this step's tree of the gravity sends it the order of the particles, and its visit is counted
      gsend=.false.
      if(ngr.ne.0) gsend=gi_allowed()
      call gt_int_mark(gsend)
!     (nvpred=2 or 3: the accelerations of the last steps were forgotten, after a checkpoint for instance, and what the device made in advance was made with them)
      if(vp_on .and. vp_n.eq.0) then
         if(gi_sdev) stop 'advance: the accelerations of the last steps were forgotten, and the predictor is made'
         call gi_drop
      endif
      call vp_begin(nvpred,n,dt)
      if(gi_sdev) then
!        the device has made this step's predictor, and its numbers are in the arrays or on their way to them (gi_state in gpusph.f90): for all of them there is gi_shere
         gi_fresh=gi_pending
         gi_vold=vp_on
      else if(gi_pending) then
!        the same loop, with the sum of the check of what the device made in advance (gi_hash14 in gpusph.f90, written out here: a call for each particle would not be
!        inlined).  The device has done the corrector and the predictor already; the sum is added over the particles modulo 2**64, in any order.  (the integration on the device
!        is only started with ncooling=0 and nintvar=2)
         ghash=0_8
!$omp parallel do schedule(static) private(i,gq,gk,gw) reduction(+:ghash)
         do i=1,n
            x(i)=x(i)+dt*vx(i)    ! update x to half-timestep
            y(i)=y(i)+dt*vy(i)    ! update y to half-timestep
            z(i)=z(i)+dt*vz(i)    ! update z to half-timestep
            vxo(i)=vx(i)           ! store old value of vx
            vyo(i)=vy(i)           ! store old value of vy
            vzo(i)=vz(i)           ! store old value of vz
            if(vp_on) then
               ! nvpred=2 or 3: with the last two or three accelerations (velpred.f90)
               vx(i)=vx(i)+dth*(vxdot(i)+vp_b*(vxdot(i)-vpax(i))+vp_c*(vpax(i)-vqax(i)))
               vy(i)=vy(i)+dth*(vydot(i)+vp_b*(vydot(i)-vpay(i))+vp_c*(vpay(i)-vqay(i)))
               vz(i)=vz(i)+dth*(vzdot(i)+vp_b*(vzdot(i)-vpaz(i))+vp_c*(vpaz(i)-vqaz(i)))
               vqax(i)=vpax(i)
               vpax(i)=vxdot(i)
               vqay(i)=vpay(i)
               vpay(i)=vydot(i)
               vqaz(i)=vpaz(i)
               vpaz(i)=vzdot(i)
            else
               vx(i)=vx(i)+dth*vxdot(i) ! update vx to half-timestep
               vy(i)=vy(i)+dth*vydot(i) ! update vy to half-timestep
               vz(i)=vz(i)+dth*vzdot(i) ! update vz to half-timestep
            endif
            if(u(i).ne.0.d0) then
               uo(i)=u(i)             ! store old value of u
               u(i)=u(i)+dth*udot(i)  ! update u to half-timestep
               if(nheatbal.eq.1 .and. u(i).lt.0.5d0*uo(i)) u(i)=0.25d0*uo(i)*uo(i)/(uo(i)-u(i))      ! (it stays positive, as in hb_heat)
            else if(udot(i).ne.0.d0) then
               write(6,*)'warning: black hole particle has udot=',udot(i),i,myrank
               if(myrank.eq.0) write(69,*)'warning: black hole particle has udot=',udot(i),i
               stop
            endif
            gw(1)=x(i)
            gw(2)=y(i)
            gw(3)=z(i)
            gw(4)=vx(i)
            gw(5)=vy(i)
            gw(6)=vz(i)
            gw(7)=u(i)
            gw(8)=vxo(i)
            gw(9)=vyo(i)
            gw(10)=vzo(i)
            gw(11)=uo(i)
            gw(12)=hp(i)
            gw(13)=divv(i)
            gw(14)=am(i)
            gq=int(i,8)*gk1
            do gk=1,14
               gq=ieor(ishftc(gq,27),transfer(gw(gk),0_8))*gm1
            enddo
            gq=ieor(gq,ishft(gq,-32))*gm2
            ghash=ghash+gq
         enddo
         gi_hash=ghash
         gi_fresh=.true.
      else
!$omp parallel do schedule(static) private(i,ttherm)
      do i=1,n
         x(i)=x(i)+dt*vx(i)    ! update x to half-timestep
         y(i)=y(i)+dt*vy(i)    ! update y to half-timestep
         z(i)=z(i)+dt*vz(i)    ! update z to half-timestep
         vxo(i)=vx(i)           ! store old value of vx
         vyo(i)=vy(i)           ! store old value of vy
         vzo(i)=vz(i)           ! store old value of vz
         if(vp_on) then
            vx(i)=vx(i)+dth*(vxdot(i)+vp_b*(vxdot(i)-vpax(i))+vp_c*(vpax(i)-vqax(i)))
            vy(i)=vy(i)+dth*(vydot(i)+vp_b*(vydot(i)-vpay(i))+vp_c*(vpay(i)-vqay(i)))
            vz(i)=vz(i)+dth*(vzdot(i)+vp_b*(vzdot(i)-vpaz(i))+vp_c*(vpaz(i)-vqaz(i)))
            vqax(i)=vpax(i)
            vpax(i)=vxdot(i)
            vqay(i)=vpay(i)
            vpay(i)=vydot(i)
            vqaz(i)=vpaz(i)
            vpaz(i)=vzdot(i)
         else
            vx(i)=vx(i)+dth*vxdot(i) ! update vx to half-timestep
            vy(i)=vy(i)+dth*vydot(i) ! update vy to half-timestep
            vz(i)=vz(i)+dth*vzdot(i) ! update vz to half-timestep
         endif
         if(u(i).ne.0.d0) then
            uo(i)=u(i)             ! store old value of u
            if(ncooling.eq.0)then
               u(i)=u(i)+dth*udot(i)  ! update u to half-timestep
               if(nheatbal.eq.1 .and. u(i).lt.0.5d0*uo(i)) u(i)=0.25d0*uo(i)*uo(i)/(uo(i)-u(i))      ! (it stays positive, as in hb_heat)
            else
!               ttherm=(ueq(i)-u(i))/uraddoti
               ttherm=abs(tthermal(i))
               u(i)=u(i)*exp(-dth/ttherm)+ueq(i)*(1-exp(-dth/ttherm))+udot(i)*dth
            endif
         else if(udot(i).ne.0.d0) then
            write(6,*)'warning: black hole particle has udot=',udot(i),i,myrank
            if(myrank.eq.0) write(69,*)'warning: black hole particle has udot=',udot(i),i
            stop
         endif

      enddo
      endif
!     (ntie>0: of the particles that went with their neighbours in the last step the accelerations that are remembered are their own, tie.f90)
      if(ntie.gt.0) call tie_remember

      t=t+dth

      if(periodic) call pbcpositions

!     if binary relaxation, adjust center of mass positions and velocities:
      if (nrelax.ge.2 .and. .not.gonedynamic) call cmadj

      if(nrelax.gt.0 .and. t.lt.tresplintmuoff) then
         if(gi_sdev) call gpu_sph_state_wait(1)
         call resplintmu
      endif

      ! Note: we call rho_and_h before gravforce because the gravity calculation can
      ! need the most up-to-date smoothing lengths for the integrator to achieve
      ! second order accuracy
      ! ngravoverlap=1: the gpu starts on the far tiles while the smoothing lengths are solved
!     the gravity tree: this is a step (ngravrebuild>1 makes the structure of the tree only in some steps, gravtree.f90)
      call gt_step_begin
      if(ngr.ne.0 .and. .not.gr_pred) call gravfar_start
!     ngravtree=2 with ngravoverlap=1: gravforce makes the tree of the gravity, whose structure (it depends on the positions only) the
!     CPUs can make while the GPUs solve the smoothing lengths
      gw_tree=ngr.ne.0 .and. nusegpus.ne.0 .and. ngravtree.eq.2 .and. ngravoverlap.eq.1 .and. .not.gr_pred
!     in the same case rho_and_h starts the gravity itself, as soon as the smoothing lengths are final (before it does the pressure)
      gv_ok=gw_tree
      gv_done=.false.
!     nothing between this call and uvdots writes the velocities and u: the forces on the GPU may be sent them while it solves
      gw_vkept=.true.
      call rho_and_h            ! evaluate rho and h at half-timestep
      gw_vkept=.false.
!     (the state of this step, if the device made it, is in the arrays from here on, or stays on the device: gpu_sph_keep_now, see gs_hp0 in gpusph.f90)
      if(gi_sdev) then
         call gpu_sph_keep_now(kept)
         if(kept.eq.0) call gpu_sph_state_wait(2)
      endif
      gi_sdev=.false.
      call gi_drop
      gw_tree=.false.
      gv_ok=.false.

!     get potential energy at half-timestep:
!      if( ngr.ne.0 .and. mod(nit,nitpot).eq.0 ) call gravpot
!     (gr_pred: the gravity of this step is predicted from the last two that were found, ngravevery>1, gravrate.f90)
      if(ngr.ne.0 .and. .not.gv_done .and. .not.gr_pred) call gravforce

      if(myrank.eq.nprocs-1) call wall_time(time1)
!     one rank: the sums of enout that do not need the gravity are made while the GPUs do the pair sums of uvdots (nothing that enout
!     reads is changed by uvdots: it writes accelerations, du/dt and div v)
      eo_ready=.false.
      gw_enout=nprocs.eq.1 .and. nrelax.le.1
!     (the potential and the gravity may be still on their way from the GPU when uvdots returns: enout waits for the first, the end of this
!     routine for the rest)
      gw_dlate=.true.
      call uvdots                ! evaluate udot and accelerations at half-timestep
      gw_dlate=.false.
      gw_enout=.false.
      if(.not.gi_sdev) call gi_vsync
      call gt_step_end
      if(myrank.eq.nprocs-1) then
         call wall_time(time2)
         write (6,'(a,f6.3,a,i4)')&
              'uvdots: ',time2-time1
      endif

!     output stuff to standard output (for log file) each iteration:
!	  if(myrank.eq.0)
      gr_row=ngravevery.gt.1 .and. ngr.ne.0
      call enout(.true.)
      gr_row=.false.
!     (the temperatures that the GPU made for the pressure are those of the u and rho of this moment)
      if(tmemo_all) then
         tmemo_all=.false.
         tmemo_nv=-1
      endif

!      if(ngr.ne.0) call gravforce

      call tstep
!     (ntie>0: the step without the light particles that can go with their neighbours, tie.f90)
      if(ntie.gt.0) call tie_end(gi_sdev)
      dthnew=0.5d0*dt
!     the device goes on by itself (the corrector of this step, the predictor and the smoothing lengths of the next one) while the CPU does the same below
      call gi_go
!     (it does all of it when nothing reads the particles at the end of this step: gi_state in gpusph.f90)
      if(gi_sdev) then
         t=t+dthnew
         if(gi_wanted(t)) stop 'advance: the particles are wanted at the end of a step that was left to the device'
         return
      endif

!     (nheatbal=1: du/dt with the velocity in the middle of the change that is made here, heatbal.f90)
      if(nheatbal.eq.1) call hb_heat(dthnew)
!     advance velocities (and count those that are not numbers: a NaN in the forces shows here first)
      nbad=0
!$omp parallel do simd schedule(static) reduction(+:nbad)
      do i=1,n
         vx(i)=vxo(i)+(dth+dthnew)*vxdot(i) ! update vx next half-timestep
         vy(i)=vyo(i)+(dth+dthnew)*vydot(i) ! update vy next half-timestep
         vz(i)=vzo(i)+(dth+dthnew)*vzdot(i) ! update vz next half-timestep
         nbad=nbad+merge(0,1,abs(vx(i))+abs(vy(i))+abs(vz(i)).le.huge(1.d0))
      enddo
!     advance specific internal energies (nintvar=2) or entropies (nintvar=1):
      amnotte=0.d0
!     erad and amnotte (ncooling/=0) are running sums in particle order: that case stays on one thread
!$omp parallel do schedule(static) private(i,uorig,ttherm) reduction(+:nbad) if(ncooling.eq.0)
      do i=1,n
         if(u(i).ne.0.d0) then
            if(ncooling.eq.0) then
               u(i)=uo(i)+(dth+dthnew)*udot(i) ! update u to full-timestep
            else
               uorig=uo(i)+(dth+dthnew)*udot(i) ! update u to full-timestep
!               ttherm=(ueq(i)-uo(i))/uraddoti
               ttherm=abs(tthermal(i))
               
               if(myrank.eq.0 .and. ttherm.lt.1000) then
                  !               print *,'particle i=',i,'has a thermal timescale=',ttherm
                  amnotte=amnotte+am(i)
               endif

!           note if the timestep dt=dth+dthnew<<ttherm, then exp(-dt/ttherm)=1-dt/therm+...
!           and the next line of code is approximately equivalent to
!           u(i) = uo(i) + (ueq(i)-uo(i))*dt/ttherm + dt*udot(i)
!                = uo(i) + dt*(uraddoti+udot(i))
!           which is exactly what we expect for large thermal timescales
!
!           if instead the timestep dt=dth+dthnew>>ttherm, then exp(-dt/ttherm)~0
!           and the next line of code is approximately equivalent to
!           u(i) = ueq(i) + dt*udot(i)
!           which seems reasonable since if if ttherm is small then uo(i) ~ ueq(i)
!           and expansion, compressions, or shocks should still allow u(i) to change through
!           the dt*udot(i) term.
               u(i)=uo(i)*exp(-(dth+dthnew)/ttherm)+ueq(i)*(1-exp(-(dth+dthnew)/ttherm))+(dth+dthnew)*udot(i)
               erad=erad+am(i)*(uorig-u(i))

!               if(erad.ne.erad)then
!                  write(70,*)i,ttherm,ueq(i),udot(i),uo(i),u(i)
!                  write(70,*)'first term:',uo(i)*exp(-(dth+dthnew)/ttherm)
!                  write(70,*)'secon term:',ueq(i)*(1-exp(-(dth+dthnew)/ttherm))
!                  write(70,*)'third term:',(dth+dthnew)*udot(i)
!                  stop
!               endif

            endif
            if(.not.(abs(u(i)).le.huge(1.d0))) nbad=nbad+1
         endif
      enddo
      if(nbad.gt.0) call notfinite('the velocities or internal energies')
      if(ntie.gt.0) call tie_after

      call gpu_sph_direct_wait(3)

      if(myrank.eq.0 .and. ncooling.ne.0)&
           write(69,*)'mass not in thermal equilibrium=',amnotte

      t=t+dthnew

!     if binary relaxation, adjust center of mass positions and velocities:
      if (nrelax.ge.2 .and. .not.gonedynamic) call cmadj

      return
      end
!***********************************************************************
      subroutine cmadj                                                 
!*****************************************************************
!     release 1.0
!     adjust center-of-mass for binary relaxation
!     called by advance
!******************************************************************
      include 'starsmasher.h'
      include 'mpif.h'
      integer ierr
      real*8 xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      real*8 vxcm1,vycm1,vzcm1,vxcm2,vycm2,vzcm2
      common/centersofmass/xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      common/vcentersofmass/vxcm1,vycm1,vzcm1,vxcm2,vycm2,vzcm2
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo

      real*8 delx1,dely1,delz1,delx2,dely2,delz2
      real*8 delvx1,delvy1,delvz1,delvx2,delvy2,delvz2
      real*8 sep1,tscanoff,scanconst
      integer i
      integer corepts1,corepts2
      common/core/corepts1,corepts2

      tscanoff=min(tf,treloff)

! set tscanon to a negative number if you don't want to scan
! or set sepfinal to the same value as sep0
      if(tscanon.ge.0.d0 .and. t.ge.tscanon .and. t.lt.tscanoff) then
!         sep1=sep0+(sepfinal-sep0)*(t-tscanon)/(tscanoff-tscanon)
         scanconst=log(sep0/sepfinal)/(tscanoff-tscanon)
         sep1=sep0*exp(-scanconst*(t-tscanon))
         
         if(myrank.eq.0)write(69,*)'binary separation ',sep1,' at time=',t
      else if(t.ge.tscanoff)then
         sep1=sepfinal
      else
         sep1=sep0
      endif

      call getcoms

      delx1=-xcm1-am2*sep1/(am1+am2)                                   
      dely1=-ycm1
      delz1=-zcm1
      delx2=-xcm2+am1*sep1/(am1+am2)
      dely2=-ycm2
      delz2=-zcm2
      delvx1=-vxcm1
      delvy1=-vycm1
      delvz1=-vzcm1
      delvx2=-vxcm2
      delvy2=-vycm2
      delvz2=-vzcm2

!$omp parallel do schedule(static) private(i)
      do i=1,n1
         x(i)=x(i)+delx1
         y(i)=y(i)+dely1
         z(i)=z(i)+delz1
         vx(i)=vx(i)+delvx1
         vy(i)=vy(i)+delvy1
         vz(i)=vz(i)+delvz1
      enddo
!$omp parallel do schedule(static) private(i)
      do i=n1+1,ntot
         x(i)=x(i)+delx2
         y(i)=y(i)+dely2
         z(i)=z(i)+delz2                                                
         vx(i)=vx(i)+delvx2
         vy(i)=vy(i)+delvy2
         vz(i)=vz(i)+delvz2
      enddo

      if(n1.eq.ntot/2 .and. am1.eq.am2) then
         print *,'force a precisely symmetric equal mass binary:'
!     each rank has found rho and por2 of its own particles only, and the
!     other particle of a pair is often one of another rank
         if(nprocs.gt.1) then
            call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,rho,&
                 recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)
            call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,por2,&
                 recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)
         endif
         do i=1,n1
            x(i)=0.5d0*(x(i)-x(i+n1))
            vx(i)=0.5d0*(vx(i)-vx(i+n1))
            vxdot(i)=0.5d0*(vxdot(i)-vxdot(i+n1))
            gx(i)=0.5d0*(gx(i)-gx(i+n1))
            y(i)=0.5d0*(y(i)-y(i+n1))
            vy(i)=0.5d0*(vy(i)-vy(i+n1))
            vydot(i)=0.5d0*(vydot(i)-vydot(i+n1))
            gy(i)=0.5d0*(gy(i)-gy(i+n1))
            z(i)=0.5d0*(z(i)+z(i+n1))
            vz(i)=0.5d0*(vz(i)+vz(i+n1))
            vzdot(i)=0.5d0*(vzdot(i)+vzdot(i+n1))
            gz(i)=0.5d0*(gz(i)+gz(i+n1))
            hp(i)=0.5d0*(hp(i)+hp(i+n1))
            rho(i)=0.5d0*(rho(i)+rho(i+n1))
            por2(i)=0.5d0*(por2(i)+por2(i+n1))
            u(i)=0.5d0*(u(i)+u(i+n1))
            udot(i)=0.5d0*(udot(i)+udot(i+n1))
            uo(i)=0.5d0*(uo(i)+uo(i+n1))
            vxo(i)=0.5d0*(vxo(i)-vxo(i+n1))
            vyo(i)=0.5d0*(vyo(i)-vyo(i+n1))
            vzo(i)=0.5d0*(vzo(i)+vzo(i+n1))

            x(i+n1)=-x(i)
            vx(i+n1)=-vx(i)
            vxdot(i+n1)=-vxdot(i)
            gx(i+n1)=-gx(i)
            y(i+n1)=-y(i)
            vy(i+n1)=-vy(i)
            vydot(i+n1)=-vydot(i)
            gy(i+n1)=-gy(i)
            z(i+n1)=z(i)
            vz(i+n1)=vz(i)
            vzdot(i+n1)=vzdot(i)
            gz(i+n1)=gz(i)
            hp(i+n1)=hp(i)
            rho(i+n1)=rho(i)
            por2(i+n1)=por2(i)
            u(i+n1)=u(i)
            udot(i+n1)=udot(i)
            uo(i+n1)=uo(i)
            vxo(i+n1)=-vxo(i)
            vyo(i+n1)=-vyo(i)
            vzo(i+n1)=vzo(i)
         enddo
      endif

! the delx1*x(i)/xcm1 and delx2*x(2)/xcm2 stuff is motivated by not wanting to open up a gap at x=0 in contact configurations...
!      do i=1,ntot
!         if(x(i).le.0.d0) then
!            x(i)=x(i)+delx1*x(i)/xcm1
!            y(i)=y(i)+dely1
!            z(i)=z(i)+delz1
!         endif
!         if(x(i).ge.0.d0) then
!            x(i)=x(i)+delx2*x(i)/xcm2
!            y(i)=y(i)+dely2
!            z(i)=z(i)+delz2
!         endif                                                            
!      enddo                               

!  		 write(69,'(a,6g15.7)')'star:',xcm1,xcm2,sep1,am1,am2,myrank
      if(myrank.eq.0)then
         write(69,'(a,4g15.7)')'cmadj: star 1:',delx1,dely1,delz1,am1
         write(69,'(a,4g15.7)')'cmadj: star 2:',delx2,dely2,delz2,am2
      endif
      return                                                           
      end
!***********************************************************************
      subroutine rho_and_h
!     calculate hp(i) and rho(i) according to the method of bonet
      use kdtree2_module
      use riemann_data
      use omp_utils
      use hscratch_mod
      use hgroup_mod
      use gpusph_mod
      use kdearly_mod
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 divv(nmax)
      common/commdivv/divv
      ! dynhco=2 with limits: last unlimited softening solution of each point particle, so
      ! its solve restarts next to the root instead of from a clamped value
      real*8 hdynlast(nmax)
      save hdynlast
      data hdynlast/nmax*0.d0/
      integer k
      real(kdkind), dimension(:,:), allocatable :: my_array
      type(kdtree2), pointer :: tree2
      logical usecache
      logical, external :: hg_cpu_ok
!     A rank that does not need all the particles for its searches builds its
!     tree over its own particles and the ones around them only (build_own_tree).
!     treeown holds them, sub2glob gives the particle index of each tree
!     point, and rb2(i-n_lower+1) is the largest squared search radius around
!     own particle i that the tree is complete for.  The tree over all the
!     particles, tree2, is then built only if a search goes beyond that.
      logical useown,ownall
      integer nsub,nfb,nfbsum
      integer, allocatable :: sub2glob(:)
      real*8, allocatable :: rb2(:)
      real(kdkind), dimension(:,:), allocatable :: sub_array
      type(kdtree2), pointer :: treeown
!     the first search of a particle reaches this fraction past 2h
      real*8, parameter :: fpad=0.02d0
      integer mylength,irank,ierr
      real*8 dxfrac,hnr
      logical usebrute
      integer nsolve,nloop,iw
      real*8 hsmall
!     periodic box: the tree also holds the images within pad of a face,
!     image k being a copy of particle imgmap(k)
      integer ntree,nimg
      integer, allocatable :: imgmap(:)
      real*8, allocatable :: ximg(:,:)
      real*8 pad(3),padmin,pbcdist2,xdum(3,1)
      external pbcdist2
      integer idum(1)
!     The smoothing lengths are solved by the threads of the rank, each
!     particle by one thread with its own scratch (hsc).  The neighbour lists
!     are packed in blocks: a thread takes a block of listblock entries of
!     list() from listtop when the list of a particle does not fit in what
!     is left of its block.  A list longer than a block gets a block of its
!     own size.  Where a list lies in list() does not matter to anyone, only
!     its entries and their order do.
      integer, parameter :: listblock=16384
!     the particles are handed out in chunks of this many consecutive indices
      integer, parameter :: hchunk=64
      type(hscratch), allocatable, save :: hsc(:)
      integer listtop,listfail,failfirst,failneed,nthr,it,k2
!     the groups a thread takes at a time (hgroup.f90): the groups of the rank over 16 times the threads, at most hg_chunk
      integer hgch
      real*8 hfail
!     The lists in the order of the particles (hg_listord): particle k of the own range has room for lcap(k) entries at
!     lbase(k), found from the length of its list in the previous call; a list that does not fit goes in a block of the thread.
      logical listord
      integer, allocatable :: lbase(:), lcap(:)
      logical, save :: nnvalid=.false.
!     Groups of particles (hgroup.f90): the particles that are solved with an SPH smoothing length, in the order of the leaves of
!     the tree, are taken hg_ngs at a time (gord(1:ngl)), and the candidates of a group are found by one search of the tree.
!     The particles that are not in a group (point particles, those that block steps leave alone) are solved one by one.
      logical usegroup
      integer ngl,ngrp,ig
      integer, allocatable, save :: gord(:)
      integer(1), allocatable :: gsel(:)
!     The smoothing lengths, densities and neighbour lists solved on the GPU (ngpusph, gpusph.f90): gpudone says that they are in
!     the arrays, except for the gnflag particles flagged in gs_flag, which the CPU solves below; they take gltot entries of list().
!     gcheck: ngpusphcheck, the CPU solves everything and compares with what the GPU made.
      logical gpudone,gcheck
      integer gnflag,gltot
!     fewok: the particles the GPU leaves can be solved from the lists of hg_few_scan (hgroup.f90) if they are few; usefew: they are in this call;
!     pfew(k): the place of particle k of gs_list in few, or minus its place in few2
      logical fewok,usefew
      integer pfew(hg_fewmax),mfew(hg_fewmax),nmfew

      if(myrank.eq.nprocs-1) call wall_time(time1)
      gpudone=.false.
      gcheck=.false.
      gnflag=0
      gltot=0
!     ownall is what useown says below (the tree over own particles), in terms that are the same on every rank
!     (build_own_tree can turn useown off on one rank): every rank has to reach the collective at 7000, also the one for
!     which the GPU did everything
      nfb=0
      ownall=nprocs.gt.1 .and. .not.periodic .and. .not.blkdist .and. (nblock.eq.0 .or. nblockfull.ne.0)
!     the kd tree over all the particles is made while the GPUs solve if the last call left some particles to the CPUs (one rank, shared
!     steps: the case in which rho_and_h would make it over the positions it has now)
      call ek_discard
      gw_kd=gs_kdneed .and. nprocs.eq.1 .and. .not.periodic .and. nblock.eq.0
!     (if they were few, their candidates are found instead: the lists come in the order of the index, as with groups (hgroup>0))
      fewok=gw_kd .and. hgroup.gt.0 .and. dynhco.eq.0 .and. .not.hcolim
      if(fewok) fewok=hg_cpu_ok(myrank)
      gw_few=fewok .and. gs_nlist.gt.0 .and. gs_nlist.le.hg_fewmax
      if(gw_few) gw_kd=.false.
      few%np=0
      gw_ffirst=gw_tree .and. gpusph_ffirst()
      if(iand(ngpusph,1).ne.0) call gpusph_rhoh(divv,gpudone,gnflag,gltot,gcheck)
      gw_kd=.false.
      gw_few=.false.
      usefew=fewok .and. gpudone .and. gnflag.le.hg_fewmax .and. .not.ek_valid
      gs_kdneed=gnflag.gt.0 .or. .not.gpudone
      if(gpudone .and. gnflag.eq.0) go to 7000
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!      call linkedlists
!     is being replaced with the creation of a kd tree...
!
      nimg=0
      if(periodic) then
!     an image is needed out to the largest search radius, which is 2h
!     during the solve but can step a little past it; the searches check
!     that they stay within the padding (pbcmap)
         pad(1)=3.d0*maxval(hp(1:n))
         pad(2)=pad(1)
         pad(3)=pad(1)
         padmin=1.d30
         if(boxx.gt.0.d0) pad(1)=min(pad(1),0.5d0*boxx)
         if(boxy.gt.0.d0) pad(2)=min(pad(2),0.5d0*boxy)
         if(boxz.gt.0.d0) pad(3)=min(pad(3),0.5d0*boxz)
         if(boxx.gt.0.d0) padmin=min(padmin,pad(1))
         if(boxy.gt.0.d0) padmin=min(padmin,pad(2))
         if(boxz.gt.0.d0) padmin=min(padmin,pad(3))
         call pbcimages(pad,.false.,nimg,xdum,idum)
         allocate(ximg(3,max(nimg,1)),imgmap(max(nimg,1)))
         call pbcimages(pad,.true.,nimg,ximg,imgmap)
      endif
      ntree=n+nimg
!     the kd tree made while the GPUs solved (the positions are the ones it was made for)
      if(ek_valid .and. (nimg.ne.0 .or. nprocs.gt.1 .or. nblock.ne.0)) call ek_discard
      if(.not.ek_valid .and. .not.usefew) then
      allocate(my_array(3,ntree))
!$omp parallel do simd schedule(static)
      do k=1,n
         my_array(1,k)=x(k)
         my_array(2,k)=y(k)
         my_array(3,k)=z(k)
!         myhp(k)=0
      enddo
      do k=1,nimg
         my_array(:,n+k)=ximg(:,k)
      enddo
      endif
!     block steps: when few particles on this rank need a neighbour search,
!     search directly instead of building the tree over all particles (not
!     in a periodic box, whose images only the full tree holds)
      usebrute=.false.
      if(nblock.eq.1 .and. nblockfull.eq.0 .and. .not.periodic) then
         nsolve=0
         do k=n_lower,n_upper
            if(actblk(k) .or. refblk(k)) nsolve=nsolve+1
         enddo
         if(blkdist) nsolve=nwmine
         usebrute=(20*nsolve.lt.(n_upper-n_lower+1))
      endif
      nullify(tree2)
      nullify(treeown)
!     a periodic box and the direct search of block steps keep their own
!     searches and lists
      usecache=.not.usebrute .and. .not.periodic
!     each rank solves its own range of particles, which is what the tree
!     over a part of them relies on
      useown=usecache .and. nprocs.gt.1 .and. .not.blkdist .and.&
           (nblock.eq.0 .or. nblockfull.ne.0)
      nsub=0
      nfb=0
      if(useown) call build_own_tree
! this is how you create a tree.
      if(usefew) then
!        no tree: the lists of the particles that were not among those of the last call, now
         nmfew=0
         do k=1,gs_nlist
            pfew(k)=hg_few_find(few,gs_list(k))
            if(pfew(k).eq.0) then
               nmfew=nmfew+1
               mfew(nmfew)=gs_list(k)
               pfew(k)=-nmfew
            endif
         enddo
         if(nmfew.gt.0) call rhoh_few(few2,nmfew,mfew,hp)
      else if(.not.usebrute .and. .not.useown) then
         if(ek_valid) then
            tree2 => ek_tree
            nullify(ek_tree)
            ek_valid=.false.
         else
            tree2 => kdtree2_create(my_array,sort=.false.,rearrange=.true.)
         endif
      endif
      if(usebrute) then
         hsmall=1.d30
         if(blkdist) then
            do k=1,nwmine
               hsmall=min(hsmall,hp(wmine(k)))
            enddo
         else
            do k=n_lower,n_upper
               if(actblk(k) .or. refblk(k)) hsmall=min(hsmall,hp(k))
            enddo
         endif
         call stale_tree_prepare(hsmall)
      endif
      usegroup=.false.
      ngl=0
      ngrp=0
!     (dt is zero at the first call of a run, when the guess of h can be far off)
      if(usecache .and. .not.blkdist .and. dynhco.eq.0 .and. .not.hcolim .and. dt.gt.0.d0 .and. .not.gpudone) then
         if(hgroup.gt.0 .and. hg_cpu_ok(myrank)) then
            call hg_tune(hgroup)
            usegroup=hg_on
         endif
      endif
      if(usegroup) then
         allocate(gsel(n))
!$omp parallel do simd schedule(static)
         do k=1,n
            gsel(k)=0
         enddo
!$omp parallel do schedule(static) private(k)
         do k=n_lower,n_upper
            if(u(k).ne.0.d0 .and. (nblock.ne.1 .or. nblockfull.ne.0 .or. actblk(k) .or. refblk(k))) gsel(k)=1
         enddo
         if(useown) then
            call hg_order(treeown%ind,nsub,1,n_upper-n_lower+1,n_lower-1,gsel,gord,ngl)
         else
            call hg_order(tree2%ind,n,n_lower,n_upper,0,gsel,gord,ngl)
         endif
         ngrp=(ngl+hg_ngs-1)/hg_ngs
      endif
!     the above have replaced the call to linkedlists
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!     Floor on the drift step used to bracket the smoothing-length root, as a
!     fraction of hp(i).  Normally 2e-5 (this is exactly the old 10*xacc, since
!     xacc=2e-6*hp).  On the first call of a run the initial guess could be far
!     off, and divv=0 so that floor is all there is: the bracketing loop at
!     label 10 is unbounded and does a kd-tree neighbour search per pass, so
!     drifting h the tens of percent it needs would cost ~1e4 searches per
!     particle.  Allow a full step then -- 0.5 is the cap the same expression
!     already imposes.  Accuracy is unaffected; the root solve still converges
!     to xacc.  Set outside the loop so the hot path keeps no extra branch.
      if(dt.le.0.d0) then
         dxfrac=0.5d0
      else
         dxfrac=2.d-5
!        with hnewton the search may take longer steps: that first step seldom gives the root, and the last one is a Newton step
         if(hnewton.gt.0.d0) dxfrac=1.d-2
      endif
!     a Newton step shorter than hnr times the tolerance ends the solve (hnewton): 1 without it
      hnr=max(1.d0,hnewton/2.d-6)

!     block steps (blkdist): this rank solves its round-robin share of the
!     active and refreshed particles (wmine), otherwise its own index range
      if(blkdist) then
         nloop=nwmine
      else
         nloop=n_upper-n_lower+1
      endif
      if(blkdist) then
         do k=1,ntot
            nn(k)=0
         enddo
      endif
      nthr=max_threads()
!     (a chunk is a sixteenth of the share of a thread, at most hg_chunk groups: with bigger chunks a rank that has few
!     particles has few chunks, and the threads finish at very different times)
      hgch=1
      if(usegroup) hgch=max(1,min(hg_chunk,ngrp/(16*nthr)))
      if(allocated(hsc)) then
         if(size(hsc).lt.nthr) deallocate(hsc)
      endif
      if(.not.allocated(hsc)) allocate(hsc(nthr))
      do it=1,nthr
!     room for the candidates: the searches of the cached path find a few tens, and are
!     repeated with more room if there are more (cache_search); the others need ntree
         if(usecache) then
            if(allocated(hsc(it)%res)) then
               if(size(hsc(it)%res).lt.min(ntree,4096)) deallocate(hsc(it)%res)
            endif
            if(.not.allocated(hsc(it)%res)) allocate(hsc(it)%res(min(ntree,4096)))
         else
            if(allocated(hsc(it)%res)) then
               if(size(hsc(it)%res).lt.ntree) deallocate(hsc(it)%res)
            endif
            if(.not.allocated(hsc(it)%res)) allocate(hsc(it)%res(ntree))
         endif
         hsc(it)%lpos=0
         hsc(it)%lend=0
         hsc(it)%pstart=0
         hsc(it)%nfb=0
         hsc(it)%ncand=0
         hsc(it)%r2last=-1.d30
      enddo
      listtop=gltot
      listfail=0
      failfirst=0
      failneed=0
      listord=.false.
      if(usegroup .and. hg_listord .and. nnvalid .and. nloop.gt.0) call set_list_order
!     The particles are independent: each one is solved by one thread, which
!     writes only the elements of the arrays with the index of the particle
!     and the list in its own block.
!$omp parallel default(shared) private(iw,it,k2) num_threads(nthr)
      it=thread_id()+1
      if(usegroup) then
!$omp do schedule(dynamic,hgch)
         do ig=1,ngrp
            if(listfailed()) cycle
            call solve_group(ig,hsc(it))
         enddo
!$omp end do
!$omp do schedule(dynamic,hchunk)
         do iw=1,nloop
            if(listfailed() .or. gsel(n_lower+iw-1).ne.0) cycle
            call solve_particle(iw,hsc(it))
         enddo
!$omp end do
      else
         if(gpudone) then
!           (the GPU did the others: only the particles of the list that gpusph_rhoh made are solved here, one at a time to a thread)
!$omp do schedule(dynamic,1)
            do k2=1,gs_nlist
               if(listfailed()) cycle
               if(usefew) then
                  call solve_few(k2,hsc(it))
               else
                  call solve_particle(gs_list(k2),hsc(it))
               endif
            enddo
!$omp end do
         else
!$omp do schedule(dynamic,hchunk)
            do iw=1,nloop
               if(listfailed()) cycle
               call solve_particle(iw,hsc(it))
            enddo
!$omp end do
         endif
      endif
!$omp end parallel
      if(usegroup) deallocate(gsel)
      if(listord) deallocate(lbase,lcap)
      nfb=0
      do it=1,nthr
         nfb=nfb+hsc(it)%nfb
      enddo
!     a neighbour list that does not fit in list(): stop with the message
      if(listfail.ne.0) then
         if(failneed.lt.0) call no_smoothing_length(listfail,hfail)
         first(listfail)=failfirst
         nn(listfail)=failneed
         call check_neighbor_capacity(listfail)
      endif
!     ngpusphcheck: what the GPU made against what the CPU has just made (gpusph.f90)
      if(gcheck) call gpusph_compare
      if(associated(tree2)) call kdtree2_destroy(tree2)
      if(associated(treeown)) call kdtree2_destroy(treeown)
      if(allocated(sub2glob)) deallocate(sub2glob,rb2,sub_array)
      if(allocated(my_array)) deallocate(my_array)
      if(periodic) deallocate(ximg,imgmap)

 7000 continue
!     a tree that was made in case it was needed and was not
      call ek_discard
!     searches that went beyond the tree over own particles: in the log only
!     when there were some.  Every rank gets here, also the one for which the GPU did everything (go to 7000): it is a collective
      if(ownall) then
         call mpi_reduce(nfb,nfbsum,1,mpi_integer,mpi_sum,0,mpi_comm_world,ierr)
         if(myrank.eq.0 .and. nfbsum.gt.0) write(69,*)'rho_and_h: ',nfbsum,&
              ' searches went beyond the trees over own particles at t=',t
      endif
! make mpi call to insure all processors doing gravity have the same
! hp values (only nodes doing gravity need the hp values):
      mylength=n_upper-n_lower+1
      ! one collective gives every rank the whole array (formerly one gather per rank)
      if(.not.blkdist .and. nprocs.gt.1) call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,hp,&
           recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)

      nnvalid=.true.
!     The smoothing lengths are final: the gravity starts here (ngravtree=2 with ngravoverlap=1: its tree is made and its visit queued
!     on the GPUs), so that the GPUs work on it while the CPUs do the pressure
!     (gw_ffirst: not here but from the forces, once their work is queued on the GPU, which has nothing else to do while the CPUs
!     finish the tree)
      gw_pres=gpusph_eosok(gpudone)
      if(gv_ok) then
         gv_ok=.false.
         gv_done=.true.
         gw_gravl=gw_ffirst .and. gw_pres
         if(.not.gw_gravl) call gravforce
      endif
!     (with the forces on the GPU they make the pressure there, and the CPUs theirs meanwhile: see gw_pres in gpusph.f90)
      if(.not.gw_pres) then
         call gpu_sph_bring
         call pressure
      endif
      if(blkdist) then
!     each listed particle's values from the rank that solved it
!     (hp, rho, por2, Gamma_1, omega, chi, psi, hdynco, hdynlast and nn in one reduction; with neos=0 every Gamma_1 is gam
!     (riemann_alloc), so there is nothing to share)
         call sync_wpack(hdynlast,nav.eq.4 .and. neos.ne.0)
      else if(nblock.eq.1) then
         call sync_all(hp)
         call sync_all(rho)
         call sync_all(por2)
         if(nav.eq.4 .and. neos.ne.0) call sync_all(gam1p)
         call sync_all(bonet_omega)
         call sync_all(bonet_0mega)
         call sync_all(bonet_psi)
         call sync_all(hdynco)
      endif
      if(myrank.eq.nprocs-1) then
         call wall_time(time2)
         write (6,'(a,f6.3,a,i4)')&
              'rho\&h: ',time2-time1
      endif

      return

      contains

!     true when a thread has found that a neighbour list does not fit in list(): the others stop
!     solving (read atomically, listfail being written by another thread)
      logical function listfailed()
      integer lf
!$omp atomic read
      lf=listfail
      listfailed=lf.ne.0
      end function listfailed

!     The solve for the particle with number iw of this rank's work (or of
!     wmine, with blkdist): the body of the loop of rho_and_h.  Everything it
!     changes is an element of an array with the index of the particle, the
!     list of the particle, or the scratch s of its thread, and the variables
!     below are its own, since the variables of the host are shared.
      subroutine solve_particle(iw,s)
      integer iw
      type(hscratch) :: s
      integer i,j,in,jn,cnt,itab,ndrift,nrec
      logical far
      integer, parameter :: maxit=50
      real*8 xq,fq,r2,dist2,h0,hfar,hpguess,xacc,dxmax,xl,xh,xtmp,dx,fl,fh,ff,df,ezrtsafe,xnewt,xtol
      real*8 hlowco,hbhco,facco,chico,facfl
         if(iw.lt.0) then
!     the particle itself, not its number in the work of the rank (the particles of a group)
            i=-iw
         else if(blkdist) then
            i=wmine(iw)
         else
            i=n_lower+iw-1
         endif
         s%pstart=s%lpos

!     block timesteps: only active particles re-solve h, and inactive ones keep
!     the values predicted in advance_block
         if(nblock.eq.1 .and. nblockfull.eq.0 .and. .not.actblk(i)&
              .and. .not.refblk(i)) then
            nn(i)=0
            first(i)=s%pstart
            return
         endif

!     With dynhco=1 a point particle solves eq. (A1) for its softening length
!     exactly as an SPH particle does, counting only SPH neighbours.
         if(u(i).eq.0.d0 .and. dynhco.eq.0) then
!            if(myrank.eq.0)write(69,*)'hp(core)=',hp(i),i
            s%r2last=-1.d30
            goto 60909
         endif

         if(u(i).eq.0.d0 .and. hcolim .and. hdynlast(i).gt.0.d0)&
              hp(i)=hdynlast(i)

         ! Change hp(i) to mean hptilde(i) while solving eq.(A1) of GLPZ 2010.
         if(dynhco.eq.3) then
            ! smooth floor h=(htilde^p+hfloor^p)^(1/p): start from the last
            ! htilde, or after a restart from h itself (a dump's h solves
            ! eq. (A1) when it was written without the floor, and inverting
            ! the floor can give a guess far too small to drift from)
            if(hdynco(i).gt.0.d0) hp(i)=hdynco(i)
         else if(hp(i).gt.hfloor) then
            hp(i)=hp(i) - hfloor
!        (else h was not made with this floor, as in a start file that was
!        written without one: it is a good guess as it is, and what is left
!        of it above the floor would be none)
         endif

         h0=hp(i)
         xacc=2.d-6*hp(i)
!        The tolerance is made from the guess.  It is that of h itself where h
!        is less than a tenth of the guess, or the search is a long one.
         hfar=5.d4*xacc
         xnewt=hnr*xacc
         hpguess=max(hp(i)*(1.d0+divv(i)*dt/3.d0),xacc)
         dxmax=min(max(dxfrac*hp(i),abs(hp(i)*divv(i)*dt)),0.5d0*hpguess)

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!         hp(i) = ezrtsafe(hpguess,xacc,i,dxmax)
!     will be replaced with the following spaghetti code...

         xl=hpguess
         dxmax=abs(dxmax)
         ndrift=0
         nrec=0
         far=.false.

         hp(i)=xl

         r2=4.d0*hp(i)**2.d0
         s%r2last=-1.d30
         call bfun(i,r2,fl,df,s)

         dx=fl/df
         if(abs(dx).lt.xnewt) then
            ezrtsafe=xl-dx
            goto 60908
         elseif(fl.eq.0) then
            ezrtsafe=xl
            goto 60908
         endif

         dx=sign(min(min(abs(dx),dxmax),abs(0.5d0*xl)),dx)

10       xh=xl-dx
         if(xh.lt.hfar) far=.true.

         hp(i)=xh

         r2=4.d0*hp(i)**2.d0
         call bfun(i,r2,fh,df,s)
         dx=fh/df
         
         if(far) then
            xacc=2.d-6*xh
            xnewt=hnr*xacc
         endif
         if(abs(dx).lt.xnewt) then
            ezrtsafe=xh-dx
            goto 60908
         elseif(fh.eq.0) then
            ezrtsafe=xh
            goto 60908
         endif
         
         dx=sign(min(abs(dx),dxmax),dx)
         
         ezrtsafe=xh-dx
         
         if(fl*fh.gt.0.d0) then
            dx=sign(dx,fh)
!        dxmax is made from the guess, so a step down from an h that is by
!        now much smaller can arrive at 0 or pass it, and the solve would
!        never end: such a step goes half of the way.
            if(dx.ge.xh) dx=0.5d0*xh
!        A guess very far from the root: the steps grow.  Once they have
!        doubled 1100 times there is no root.
            ndrift=ndrift+1
            if(ndrift.gt.4000) then
               if(ndrift.gt.5100) then
                  call no_root(i,h0)
                  return
               endif
               dxmax=2.d0*dxmax
               far=.true.
            endif
            xl=xh
            goto 10 ! root is not yet bracketed, drift a little more
         endif
         
         !     at this point, the root is bracketed.
         !     make sure that xl really does give a negative function value
         if(fl.gt.0.d0)then
            xtmp=xh
            xh=xl
            xl=xtmp
         endif
         
12       continue
         
         do j=1,maxit

            if(far) xnewt=hnr*2.d-6*ezrtsafe
            xtol=xnewt
            if( (ezrtsafe-xh)*(ezrtsafe-xl).ge.0.d0) then
               !     it turns out that newton-raphson is not
               !     such a good idea for this step
               !     let's change our next evaluation point
               dx=0.5d0*(xh-xl)
               ezrtsafe=xl+dx
               if(far) xacc=2.d-6*ezrtsafe
               xtol=xacc
            endif
            
            if(abs(dx).lt.xtol) goto 60908
            hp(i)=ezrtsafe

            r2=4.d0*hp(i)**2.d0
            call bfun(i,r2,ff,df,s)
            
            if(ff.lt.0.d0) then
               xl=ezrtsafe
            else
               xh=ezrtsafe
            endif
            
            !     let's assume for the moment that the next step will be a 
            !     newton-raphson one
            dx=ff/df
            ezrtsafe=ezrtsafe-dx
         enddo

         if(myrank.eq.0)write(69,*)&
              'warning: ezrtsafe exceeded maximum iterations...recovering',&
              i,ezrtsafe,ff,df,dx
         
!        (each time the bracket is halved at least: it closes long before this, unless the function is not a number)
         nrec=nrec+1
         if(nrec.gt.200) then
            call no_root(i,h0)
            return
         endif
         dx=0.5d0*(xh-xl)
         ezrtsafe=xl+dx
         goto 12
         
         
60908    hp(i)=ezrtsafe

         ! Change hp(i) back to the true smoothing length now that done solving eq. (A1) of GLPZ 2010.  
         if(dynhco.eq.3) then
            ! h depends on positions only through htilde, so chi is divided
            ! by dh/dhtilde=(htilde/h)^(p-1) below
            ! a point particle is also capped at hcomax (if >0):
            ! h=(hlow^(-p)+hcomax^(-p))^(-1/p), so gravity from the black hole
            ! is exact beyond 2*hcomax however far its neighbours are
            hdynco(i)=hp(i)
            hlowco=(hp(i)**hcopnorm+hfloor**hcopnorm)**(1.d0/hcopnorm)
            hbhco=hlowco
            if(u(i).eq.0.d0 .and. hcomax.gt.0.d0) hbhco=&
                 (hlowco**(-hcopnorm)+hcomax**(-hcopnorm))**(-1.d0/hcopnorm)
            facfl=(hdynco(i)/hlowco)**(hcopnorm-1.d0)*(hbhco/hlowco)**(hcopnorm+1.d0)
            hp(i)=hbhco
         else
            hp(i) = hp(i) + hfloor
         endif

         ! dynhco=2 with limits (hcolim): the softening used is a smooth function of the solution
         ! h_dyn of eq. (A1):  hlow=(h_dyn^p+hcomin^p)^(1/p),
         ! h=(hlow^(-p)+hcomax^(-p))^(-1/p).  h depends on positions only
         ! through h_dyn, so the correction term is that of h_dyn times
         ! dh/dh_dyn, with chi evaluated at h_dyn (done below).
         if(u(i).eq.0.d0 .and. hcolim) then
            hdynlast(i)=hp(i)
            hdynco(i)=hp(i)
            ! hcomin<=0 or hcomax<=0 means no limit on that side
            hlowco=hp(i)
            if(hcomin.gt.0.d0) hlowco=(hp(i)**hcopnorm+hcomin**hcopnorm)**(1.d0/hcopnorm)
            hbhco=hlowco
            if(hcomax.gt.0.d0) hbhco=(hlowco**(-hcopnorm)+hcomax**(-hcopnorm))**(-1.d0/hcopnorm)
            facco=(hp(i)/hlowco)**(hcopnorm-1.d0)*(hbhco/hlowco)**(hcopnorm+1.d0)
            ! neighbour list out to 2*max(h,h_dyn), and chi at h_dyn from it
            r2=4.d0*max(hbhco,hp(i))**2
            if(usecache) then
               call nlist(i,r2,s)
            elseif(r2.gt.s%r2last) then
               if(usebrute) then
                  call brute_r2(i,r2,cnt,s%res)
               else
                  call kdtree2_r_nearest_around_point(tp=tree2,idxin=i,&
                     correltime=-1,r2=r2,nfound=cnt,nalloc=size(s%res),results=s%res)
               endif
               nn(i)=cnt
               call reserve_list(i,s)
               if(listfailed()) return
               list(first(i)+1:first(i)+nn(i))=s%res(1:nn(i))%idx
               if(periodic) call pbcmap(list(first(i)+1),nn(i),imgmap,r2,padmin)
               s%r2last=r2
            endif
            if(listfailed()) return
            chico=0.d0
            do in=1,nn(i)
               jn=list(first(i)+in)
               dist2=(x(i)-x(jn))**2+(y(i)-y(jn))**2+(z(i)-z(jn))**2
               if(periodic) dist2=pbcdist2(i,jn)
               if(u(jn).ne.0.d0 .and. dist2.lt.4.d0*hp(i)**2) then
                  xq=ctab*dist2/hp(i)**2
                  itab=int(xq)+1
                  fq=xq-dble(itab-1)
                  chico=chico-(dgdhtab(itab)+fq*(dgdhtab(itab+1)-dgdhtab(itab)))
               endif
            enddo
            chico=chico/hp(i)
            hp(i)=hbhco
         endif
         
60909    continue  ! code is jumped to here for point particles (with u=0)

!     here ends the replacement for the line of code
!         hp(i) = ezrtsafe(hpguess,xacc,i,dxmax)
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

         r2=4.d0*hp(i)**2.d0
!     dynhco=3: the list must also reach 2*htilde for chi when h is capped
         if(dynhco.eq.3 .and. u(i).eq.0.d0) r2=4.d0*max(hp(i),hdynco(i))**2
         call nlist(i,r2,s)
         if(listfailed()) return
         
         if(s%g%gactive .and. s%g%fromgrp) then
!     (a gas particle of a group: the sums over its neighbours read the arrays of the group)
            call bonetsumwithphi_g(i,s%g%nl,s%g%ldis,s%g%lam,s%g%lu,rho(i), bonet_omega(i),&
                 bonet_0mega(i),&
                 bonet_psi(i), bonet_wn(i))
         else
         call bonetsumwithphi(i,rho(i), bonet_omega(i),&
              bonet_0mega(i),&
              bonet_psi(i), bonet_wn(i))
         endif
         if(dynhco.eq.3) then
            if(facfl.gt.1.d-12) then
               bonet_0mega(i)=bonet_0mega(i)/facfl
            else
               bonet_0mega(i)=1.d0
               bonet_omega(i)=0.d0
               bonet_psi(i)=0.d0
            endif
         endif
         ! hcolim: psi is at the h used (bonetsumwithphi). Replace chi by
         ! chi(h_dyn)/(dh/dh_dyn) so that psi/chi in balAV3 is psi*dh/dh_dyn/chi(h_dyn)
         if(u(i).eq.0.d0 .and. hcolim) then
            if(facco.gt.1.d-12 .and. chico.gt.0.d0) then
               bonet_0mega(i)=chico/facco
            else
               bonet_0mega(i)=1.d0
               bonet_psi(i)=0.d0
            endif
         endif

!         write(16,*) i,rho(i), bonet_omega(i),&
!             bonet_0mega(i),&
!             bonet_psi(i), bonet_wn(i)
!         write(17,*) i,x(i),y(i),z(i),hp(i)

        
!     compute f(i) array for springel and hernquist method.
!     the variable b is not exactly monaghan's b... 
!     instead it is his b divided by aa(i)
!     write(69,*) i, rho(i), bonet_wn(i)/hp(i)**3
        
!     f(i)=(1.d0+bb(i)*hp(i)**2*rho(i)**(-2.d0/3.d0)
!     $           *drhodhi/3.d0 )**(-1)
!     zeta(i)=-bb(i)*hp(i)**2*rho(i)**(-2.d0/3.d0)
!     $           *dphidhi/3.d0
         zeta(i) = 0;
         if (bonet_0mega(i) == 0) then
            bonet_0mega(i) = 1.0d-4
            bonet_omega(i) = 0
            bonet_psi(i)   = 0
         end if
!     bonet_psi(i) = 0;
!     bonet_omega(i) = 0;
!     write(69,*)i,hp(i),dxmax,hpguess,rho(i),nn(i),f(i)
!     hp(i)=hp(i)

!         if(i.eq.7855) write(78,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.13153) write(131,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.14562) write(145,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.24452) write(244,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.26249) write(262,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.28467) write(284,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.29660) write(296,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx
!         if(i.eq.39877) write(398,'(999g11.4)') t,hp(i),rho(i),nn(i)!,results(1:nn(i))%idx

!      myhp(i)=hp(i)

!     the next particle of this thread starts its list here
         if(.not.listord) s%lpos=first(i)+nn(i)
      end subroutine solve_particle

!     Put the list of particle i, whose length is nn(i), in list().  It goes where the
!     list of the previous particle of the thread ended, or in a new block if it does not fit
!     in what is left of the block.  A list of the same particle that is written again (the
!     second search of a point particle) starts where the first one did.
      subroutine reserve_list(i,s)
      integer i,need,ibase,sz,kk
      type(hscratch) :: s
      need=nn(i)
      if(listord) then
         kk=i-n_lower+1
         if(need.le.lcap(kk)) then
            first(i)=lbase(kk)
            return
         endif
!        (lpos and lend are, in this case, the cursor and the end of the block of lists that did not fit in their places)
         if(s%lpos+need.le.s%lend) then
            first(i)=s%lpos
            s%lpos=s%lpos+need
            return
         endif
         sz=max(1024,need)
      else
         if(s%pstart+need.le.s%lend) then
            first(i)=s%pstart
            return
         endif
         sz=max(listblock,need)
      endif
!$omp atomic capture
      ibase=listtop
      listtop=listtop+sz
!$omp end atomic
      if(ibase+need.gt.nnmax*nmax) then
!     list() is full.  check_neighbor_capacity reports it, from the master thread after the region
!$omp critical (rhh_listfail)
         if(listfail.eq.0) then
!$omp atomic write
            listfail=i
            failfirst=ibase
            failneed=need
         endif
!$omp end critical (rhh_listfail)
         nn(i)=0
         first(i)=0
         return
      endif
      s%pstart=ibase
      s%lend=ibase+min(sz,nnmax*nmax-ibase)
      first(i)=ibase
      if(listord) s%lpos=ibase+need
      end subroutine reserve_list

!     Particle i has no smoothing length: its search, from h0, has nowhere left to go.  As when a list does not fit, the
!     other threads stop solving, and no_smoothing_length reports it from the master thread after the region
      subroutine no_root(i,h0)
      integer i
      real*8 h0
!$omp critical (rhh_listfail)
      if(listfail.eq.0) then
!$omp atomic write
         listfail=i
         failneed=-1
         hfail=h0
      endif
!$omp end critical (rhh_listfail)
      nn(i)=0
      first(i)=0
      end subroutine no_root

!     The places of the lists in the order of the particles: room for the length of the last list of each particle plus a
!     quarter and 8 entries.  The sum over the particles is found in blocks, so the places do not depend on the number of
!     threads.  Where the room would not fit in list() the lists are put in the blocks of the threads.  Only the places
!     change: the entries of every list and their order are those of the search for each particle.
      subroutine set_list_order
      integer, parameter :: lblk=4096
      integer k,ib,nb
      integer*8 c,tot
      integer*8, allocatable :: bs(:)
      nb=(nloop+lblk-1)/lblk
      allocate(lbase(nloop),lcap(nloop),bs(nb+1))
!$omp parallel do schedule(static) private(ib,k,c)
      do ib=1,nb
         c=0
         do k=(ib-1)*lblk+1,min(ib*lblk,nloop)
            lcap(k)=nn(n_lower+k-1)+nn(n_lower+k-1)/4+8
            c=c+lcap(k)
         enddo
         bs(ib)=c
      enddo
      tot=0
      do ib=1,nb
         c=bs(ib)
         bs(ib)=tot
         tot=tot+c
      enddo
      if(tot.gt.int(nnmax,8)*int(nmax,8)/2) then
         deallocate(lbase,lcap,bs)
         return
      endif
!$omp parallel do schedule(static) private(ib,k,c)
      do ib=1,nb
         c=bs(ib)
         do k=(ib-1)*lblk+1,min(ib*lblk,nloop)
            lbase(k)=int(c)
            c=c+lcap(k)
         enddo
      enddo
      listtop=int(tot)
      listord=.true.
      deallocate(bs)
      end subroutine set_list_order

!     Neighbour list of particle i out to 2h=sqrt(r2), in
!     list(first(i)+1:first(i)+nn(i)).  s%r2last is the radius out to which
!     the stored list, or with usecache the candidates, are complete.
      subroutine nlist(i,r2,s)
      integer i,k,cnt,in,jn
      real*8 r2,dist2
      type(hscratch) :: s
      if(usecache) then
         if(r2.gt.s%r2last) call cache_search(i,r2,s)
!     count first, so that a list too long for list() stops the run
!     before anything is written past its end
         nn(i)=count(s%res(1:s%ncand)%dis.lt.r2)
         call reserve_list(i,s)
         if(listfailed()) return
         cnt=0
         do k=1,s%ncand
            if(s%res(k)%dis.lt.r2) then
               cnt=cnt+1
               list(first(i)+cnt)=s%res(k)%idx
            endif
         enddo
         if(s%g%gactive .and. s%g%fromgrp) call hg_listsub(s%g,s%res,s%ncand,r2)
      elseif(r2.le.s%r2last) then
         ! there's no need to search the entire tree, because the
         ! h we are trying is smaller than the last h we tried!
         cnt=0
         do in=1,nn(i)
            jn=list(first(i)+in)
            dist2=(x(i)-x(jn))**2+(y(i)-y(jn))**2+(z(i)-z(jn))**2
            if(periodic) dist2=pbcdist2(i,jn)
            if(dist2.lt.r2) then
               cnt=cnt+1
               list(first(i)+cnt)=jn
            endif
         enddo
         nn(i)=cnt
         s%r2last=r2
      else
         if(usebrute) then
            call brute_r2(i,r2,cnt,s%res)
         else
            call kdtree2_r_nearest_around_point(tp=tree2,idxin=i,&
               correltime=-1,&
               r2=r2,nfound=cnt,nalloc=size(s%res),results=s%res)
         endif
         nn(i)=cnt
         call reserve_list(i,s)
         if(listfailed()) return
         list(first(i)+1:first(i)+nn(i))=s%res(1:nn(i))%idx
         if(periodic) call pbcmap(list(first(i)+1),nn(i),imgmap,r2,padmin)
         s%r2last=r2
      endif
      end subroutine nlist

!     bonetfuncd for the smoothing length h with 4h^2=r2: its neighbours
!     are found first
      subroutine bfun(i,r2,bonetfunc,dbonetfuncdh,s)
      integer i
      real*8 r2,bonetfunc,dbonetfuncdh,bonetrhos,bonetdrhodh
      type(hscratch) :: s
      if(usecache) then
         if(r2.gt.s%r2last) call cache_search(i,r2,s)
         if(s%g%gactive .and. s%g%fromgrp) then
            call bonetsum_d2g(i,r2,s%ncand,s%res,s%g%kloc,s%g%cu,bonetrhos,bonetdrhodh)
         else
            call bonetsum_d2(i,r2,s%ncand,s%res,bonetrhos,bonetdrhodh)
         endif
         bonetfunc    = bonetrhos - nnopt
         dbonetfuncdh = bonetdrhodh
      else
         call nlist(i,r2,s)
         call bonetfuncd(i,bonetfunc,dbonetfuncdh)
      endif
      end subroutine bfun

!     One tree search that serves the trial values of h around the one being
!     tried: it reaches fpad further than r2 asks for, so a next h that is a
!     little larger needs no new search, and a smaller one is a filter on the
!     squared distances found here.  A wider margin only adds candidates:
!     0.02 was the fastest of 0, 0.01, 0.02, 0.03, 0.05, 0.1 and 0.2.
!     With the tree over own particles the candidates are put in index order,
!     so that every sum over them adds the terms in the same order whatever
!     tree was searched, and so whatever the number of ranks.  They are also
!     put in index order when the groups are on (hgroup>0), because the list of
!     a group is in index order: a particle then gets the same candidates in
!     the same order from its group or from a search of its own, whatever the
!     size of the groups; and when the GPU has solved the others (gpudone),
!     which adds in index order: which particles it leaves can change from run
!     to run (those whose lists find no room), the bits cannot.  Otherwise every
!     search is of tree2, whose order does not change from run to run, so the
!     candidates are left in tree order.  If there are more candidates than
!     s%res holds, the search is made again with room for all of them.
      subroutine cache_search(i,r2,s)
      integer i,k
      real*8 r2
      type(hscratch) :: s
      logical ovf
      s%r2last=r2*(1.d0+fpad)**2
      if(s%g%gactive) then
!     the candidates of the group reach this far for this particle: take them from there
         if(s%r2last.le.s%g%gcov2) then
            call group_fill(i,s)
            s%g%fromgrp=.true.
            return
         endif
         s%g%fromgrp=.false.
         if(usefew) then
            call scan_search(i,s)
            return
         endif
      endif
      if(useown) then
         if(s%r2last.le.rb2(i-n_lower+1)) then
            do
               call kdtree2_r_nearest_around_point(tp=treeown,idxin=i-n_lower+1,&
                    correltime=-1,r2=s%r2last,nfound=s%ncand,nalloc=size(s%res),&
                    results=s%res,overflow=ovf)
               if(.not.ovf) exit
               deallocate(s%res)
               allocate(s%res(2*s%ncand))
            enddo
            do k=1,s%ncand
               s%res(k)%idx=sub2glob(s%res(k)%idx)
            enddo
            call sort_candidates(s)
            return
         endif
!     the search goes beyond what the tree over a part of the particles has:
!     the tree over all of them is built once, by the first thread that gets here
         s%nfb=s%nfb+1
!$omp critical (rhh_tree2)
         if(.not.associated(tree2)) tree2 => kdtree2_create(my_array,sort=.false.,rearrange=.true.)
!$omp end critical (rhh_tree2)
      endif
      do
         call kdtree2_r_nearest_around_point(tp=tree2,idxin=i,correltime=-1,&
              r2=s%r2last,nfound=s%ncand,nalloc=size(s%res),results=s%res,overflow=ovf)
         if(.not.ovf) exit
         deallocate(s%res)
         allocate(s%res(2*s%ncand))
      enddo
      if(useown .or. hgroup.gt.0 .or. gpudone) call sort_candidates(s)
      end subroutine cache_search

!     The candidates of particle i within sqrt(s%r2last), out of the list of its group: squared distances (once for the particle),
!     then those not beyond the radius, in index order, in s%res(1:s%ncand), as the tree search and sort_candidates give them
      subroutine group_fill(i,s)
      integer i
      type(hscratch) :: s
      if(.not.s%g%cd2ok) then
         call hg_dist2(s%g,x(i),y(i),z(i))
         s%g%cd2ok=.true.
      endif
      if(size(s%res).lt.s%g%ncg+1) then
         deallocate(s%res)
         allocate(s%res(2*s%g%ncg+16))
      endif
      call hg_compact(s%g,s%r2last,s%res,s%ncand)
      end subroutine group_fill

!     Particle k of gs_list, with the candidates that hg_few_scan found for it: a group of one (see solve_range)
      subroutine solve_few(k,s)
      integer k,p
      type(hscratch) :: s
      p=pfew(k)
      if(p.gt.0) then
         call hg_few_load(few,p,x,y,z,am,u,s%g)
         s%g%gcov2=few%cov2(p)
      else
         call hg_few_load(few2,-p,x,y,z,am,u,s%g)
         s%g%gcov2=few2%cov2(-p)
      endif
      s%g%cd2ok=.false.
      s%g%gactive=.true.
      call solve_particle(-gs_list(k),s)
      s%g%gactive=.false.
      end subroutine solve_few

!     A search that goes beyond the list of the particle, when there is no tree: all the particles are read, by this thread
      subroutine scan_search(i,s)
      integer i,j,m
      type(hscratch) :: s
      real*8 d2
      m=0
      do j=1,n
         d2=(x(j)-x(i))*(x(j)-x(i))+(y(j)-y(i))*(y(j)-y(i))+(z(j)-z(i))*(z(j)-z(i))
         if(d2.le.s%r2last) then
            m=m+1
            if(m.gt.size(s%res)) call grow_res(s)
            s%res(m)%idx=j
            s%res(m)%dis=d2
         endif
      enddo
      s%ncand=m
      end subroutine scan_search

      subroutine grow_res(s)
      type(hscratch) :: s
      type(kdtree2_result), allocatable :: tmp(:)
      allocate(tmp(2*size(s%res)))
      tmp(1:size(s%res))=s%res
      call move_alloc(tmp,s%res)
      end subroutine grow_res

!     Group number ig: hg_ngs consecutive particles of gord.  One search of the tree around the centre of their box, out to the
!     largest first search of a member (2h of its guess, times 1+fpad, and hg_gpad more) from the farthest member, gives the
!     candidates of all of them.  For member i the list reaches rg-|x_i-centre| from x_i, and if the tree is the one over a part of
!     the particles, no further than it is complete for i (rb2).
      subroutine solve_group(ig,s)
      integer ig
      type(hscratch) :: s
      call solve_range((ig-1)*hg_ngs+1,min(ig*hg_ngs,ngl),s)
      end subroutine solve_group

!     The members k0..k1 of gord: if they do not lie together (consecutive leaves of the tree can be far apart, where the tree
!     splits) the range is halved until they do, since a group whose box is large would have many thousands of candidates
      recursive subroutine solve_range(k0,k1,s)
      integer k0,k1
      type(hscratch) :: s
      integer k,i,km
      real*8 cmin(3),cmax(3),c(3),rg,rhoi(hg_ngsmax),hg,rad,cov,radmax,rhomax,hmn,hmx
      cmin=1.d300
      cmax=-1.d300
      do k=k0,k1
         i=gord(k)
         cmin(1)=min(cmin(1),x(i))
         cmin(2)=min(cmin(2),y(i))
         cmin(3)=min(cmin(3),z(i))
         cmax(1)=max(cmax(1),x(i))
         cmax(2)=max(cmax(2),y(i))
         cmax(3)=max(cmax(3),z(i))
      enddo
      c=0.5d0*(cmin+cmax)
      rg=0.d0
      radmax=0.d0
      rhomax=0.d0
      hmn=1.d300
      hmx=0.d0
      do k=k0,k1
         i=gord(k)
         rhoi(k-k0+1)=sqrt((x(i)-c(1))**2+(y(i)-c(2))**2+(z(i)-c(3))**2)
         hg=max((hp(i)-hfloor)*(1.d0+divv(i)*dt/3.d0),2.d-6*(hp(i)-hfloor))
         rad=2.d0*hg*(1.d0+fpad)*(1.d0+hg_gpad)
         rg=max(rg,rhoi(k-k0+1)+rad)
         radmax=max(radmax,rad)
         rhomax=max(rhomax,rhoi(k-k0+1))
         hmn=min(hmn,hg)
         hmx=max(hmx,hg)
      enddo
!     A group is halved when its members lie far apart (the box is wider than hg_split times the largest radius) or have very
!     different h: the list of the group reaches as far as the member with the largest radius, from the middle of the box, so
!     one such member makes every other member read the candidates of a sphere that holds many more particles than its own.
      if(k1.gt.k0 .and. (rhomax.gt.hg_split*radmax .or. (hg_hsplit.gt.0.d0 .and. hmx.gt.hg_hsplit*hmn))) then
         km=(k0+k1)/2
         call solve_range(k0,km,s)
         call solve_range(km+1,k1,s)
         return
      endif
      if(useown) then
         call hg_cands(treeown,c,rg*rg,n,x,y,z,am,u,s%g,sub2glob)
      else
         call hg_cands(tree2,c,rg*rg,n,x,y,z,am,u,s%g)
      endif
      do k=k0,k1
         if(listfailed()) exit
         i=gord(k)
         cov=(rg-rhoi(k-k0+1))*(1.d0-1.d-9)
         s%g%gcov2=cov*cov
         if(useown) s%g%gcov2=min(s%g%gcov2,rb2(i-n_lower+1))
         s%g%cd2ok=.false.
         s%g%gactive=.true.
         call solve_particle(-i,s)
      enddo
      s%g%gactive=.false.
      end subroutine solve_range

!     insertion sort of the candidates by particle index: they number a few
!     tens, and come from the tree in an order that is already local.  A list
!     of thousands (a particle that has been thrown far out, or a state that
!     has gone wrong) goes through a heap: the insertion sort would take hours
      subroutine sort_candidates(s)
      type(hscratch) :: s
      integer k,m
      type(kdtree2_result) :: cand
      if(s%ncand.gt.2000) then
         do k=s%ncand/2,1,-1
            call sift(s,k,s%ncand)
         enddo
         do k=s%ncand,2,-1
            cand=s%res(1)
            s%res(1)=s%res(k)
            s%res(k)=cand
            call sift(s,1,k-1)
         enddo
         return
      endif
      do k=2,s%ncand
         cand=s%res(k)
         m=k-1
         do while(m.ge.1)
            if(s%res(m)%idx.le.cand%idx) exit
            s%res(m+1)=s%res(m)
            m=m-1
         enddo
         s%res(m+1)=cand
      enddo
      end subroutine sort_candidates

!     the candidate at place first of the heap s%res(first:last) goes down to where it belongs (the largest index is on top)
      subroutine sift(s,first,last)
      type(hscratch) :: s
      integer, intent(in) :: first,last
      integer i,j
      type(kdtree2_result) :: top
      top=s%res(first)
      i=first
      do
         j=2*i
         if(j.gt.last) exit
         if(j.lt.last) then
            if(s%res(j+1)%idx.gt.s%res(j)%idx) j=j+1
         endif
         if(s%res(j)%idx.le.top%idx) exit
         s%res(i)=s%res(j)
         i=j
      enddo
      s%res(i)=top
      end subroutine sift

!     Tree over this rank's own particles, which come first and in index
!     order, and the particles around them, also in index order.  A search
!     around own particle i is complete if its radius is at most
!     sqrt(rb2(i-n_lower+1)), which is 1.5 times the radius of the first
!     search of the particle: all the particles within that of it lie in the
!     cells that its sphere touches, and the others in those cells are what
!     is added.  Cells are half the largest radius across, so that the
!     added particles are not many more than the ones that are needed, but
!     no more than ncellmax of them.
      subroutine build_own_tree
      integer, parameter :: ncellmax=4000000
      integer k,j,i,nown,nx,ny,nz,ix,iy,iz,ix0,ix1,iy0,iy1,iz0,iz1
      real*8 hg,rb,rbmax,xmin,xmax,ymin,ymax,zmin,zmax,c
      integer(1), allocatable :: cellmark(:)
!     the particles outside the own range that lie in marked cells are counted and then listed block
!     by block (blocks of redblock consecutive particles), so that the list is in index order
!     whatever the number of threads
      integer ib,nb,kk,run,tmp
      integer, allocatable :: bcnt(:)
      nown=n_upper-n_lower+1
      allocate(rb2(nown))
      rbmax=0.d0
!$omp parallel do schedule(static) private(k,i,hg,rb) reduction(max:rbmax)
      do k=1,nown
         i=n_lower+k-1
         hg=max(hp(i)*(1.d0+divv(i)*dt/3.d0),2.d-6*hp(i))
         rb=3.d0*(1.d0+fpad)*hg
         rb2(k)=rb*rb
         rbmax=max(rbmax,rb)
      enddo
      xmin=1.d300
      ymin=1.d300
      zmin=1.d300
      xmax=-1.d300
      ymax=-1.d300
      zmax=-1.d300
!$omp parallel do schedule(static) private(j) reduction(min:xmin,ymin,zmin) reduction(max:xmax,ymax,zmax)
      do j=1,n
         xmin=min(xmin,x(j))
         xmax=max(xmax,x(j))
         ymin=min(ymin,y(j))
         ymax=max(ymax,y(j))
         zmin=min(zmin,z(j))
         zmax=max(zmax,z(j))
      enddo
      c=0.5d0*rbmax
      if(.not.(c.gt.0.d0) .or. c.gt.1.d300) then
         deallocate(rb2)
         useown=.false.
         return
      endif
      do
         if(((xmax-xmin)/c+1.d0)*((ymax-ymin)/c+1.d0)*((zmax-zmin)/c+1.d0)&
              .le.dble(ncellmax)) exit
         c=1.5d0*c
      enddo
      nx=int((xmax-xmin)/c)+1
      ny=int((ymax-ymin)/c)+1
      nz=int((zmax-zmin)/c)+1
      allocate(cellmark(0:nx*ny*nz-1))
      cellmark=0
!$omp parallel do schedule(dynamic,256) private(k,i,rb,ix0,ix1,iy0,iy1,iz0,iz1,ix,iy,iz)
      do k=1,nown
         if(.not.(rb2(k).ge.0.d0)) cycle
         i=n_lower+k-1
         rb=sqrt(rb2(k))
         ix0=max(int((x(i)-rb-xmin)/c),0)
         ix1=min(int((x(i)+rb-xmin)/c),nx-1)
         iy0=max(int((y(i)-rb-ymin)/c),0)
         iy1=min(int((y(i)+rb-ymin)/c),ny-1)
         iz0=max(int((z(i)-rb-zmin)/c),0)
         iz1=min(int((z(i)+rb-zmin)/c),nz-1)
         do iz=iz0,iz1
            do iy=iy0,iy1
               do ix=ix0,ix1
!     every thread stores the same value, but two stores to one cell are still a race without this
!$omp atomic write
                  cellmark(ix+nx*(iy+ny*iz))=1
               enddo
            enddo
         enddo
      enddo
      nb=nredblocks(n)
      allocate(bcnt(nb))
!$omp parallel do schedule(static) private(ib,j,kk,ix,iy,iz)
      do ib=1,nb
         kk=0
         do j=(ib-1)*redblock+1,min(ib*redblock,n)
            if(j.ge.n_lower .and. j.le.n_upper) cycle
            ix=min(int((x(j)-xmin)/c),nx-1)
            iy=min(int((y(j)-ymin)/c),ny-1)
            iz=min(int((z(j)-zmin)/c),nz-1)
            if(cellmark(ix+nx*(iy+ny*iz)).ne.0) kk=kk+1
         enddo
         bcnt(ib)=kk
      enddo
      nsub=nown
      run=0
      do ib=1,nb
         tmp=bcnt(ib)
         bcnt(ib)=run
         run=run+tmp
      enddo
      nsub=nown+run
!     with most of the particles in it the tree is no saving
      if(nsub.gt.(9*n)/10 .or. nsub.lt.4) then
         deallocate(rb2,cellmark,bcnt)
         nsub=0
         useown=.false.
         return
      endif
      allocate(sub2glob(nsub),sub_array(3,nsub))
!$omp parallel do simd schedule(static)
      do k=1,nown
         sub2glob(k)=n_lower+k-1
      enddo
!$omp parallel do schedule(static) private(ib,j,kk,ix,iy,iz)
      do ib=1,nb
         kk=nown+bcnt(ib)
         do j=(ib-1)*redblock+1,min(ib*redblock,n)
            if(j.ge.n_lower .and. j.le.n_upper) cycle
            ix=min(int((x(j)-xmin)/c),nx-1)
            iy=min(int((y(j)-ymin)/c),ny-1)
            iz=min(int((z(j)-zmin)/c),nz-1)
            if(cellmark(ix+nx*(iy+ny*iz)).ne.0) then
               kk=kk+1
               sub2glob(kk)=j
            endif
         enddo
      enddo
!$omp parallel do schedule(static) private(k,j)
      do k=1,nsub
         j=sub2glob(k)
         sub_array(1,k)=x(j)
         sub_array(2,k)=y(j)
         sub_array(3,k)=z(j)
      enddo
      deallocate(cellmark,bcnt)
      treeown => kdtree2_create(sub_array,sort=.false.,rearrange=.true.)
      end subroutine build_own_tree

      end
!***********************************************************************
      subroutine bonetsum(i,bonet1_wn, bonet1_0mega)
!     compute density of particle i:
      include 'starsmasher.h'                                         
      real*8 r2,h3,h2,hpi, h4
      real*8 bonet1_wn, bonet1_0mega
      integer itab,j,in,i
      real*8 ctaboverh2,xq,fq
      real*8 dx, dy, dz
      real*8 fac
      integer offset, nni
!      if(u(i).eq.0.d0) then
!         write(69,*)'bonetsum should not be called for core points'
!         stop
!      endif

      bonet1_wn    = 0 
      bonet1_0mega = 0

      hpi=hp(i)
      h2=hpi**2
      ctaboverh2=ctab/h2
      h3=hpi*h2
      h4=h2*h2
!     accumulate contributions:
      offset = first(i)
      nni    = nn(i)
      do in=1,nni
        j=list(offset + in)
!       eg: to vectorize this loop there need to be a way to cast logical into real
!           will be working on it
        if(u(j).ne.0.d0) then
          fac = 1.d0
        else
           fac = 0.d0
        end if
        dx = x(i) - x(j)
        dy = y(i) - y(j)
        dz = z(i) - z(j)
        if(periodic) call pbcwrap(dx,dy,dz)
        r2 = dx*dx + dy*dy + dz*dz;
        xq=min(ctaboverh2*r2,4.d0*ctab)
        itab=int(xq) + 1
        fq=xq-dble(itab-1)
        bonet1_wn     = bonet1_wn    + fac*(gtab(itab)&
             +fq*(gtab(itab+1)-gtab(itab)))
        bonet1_0mega  = bonet1_0mega - fac*(dgdhtab(itab)&
             +fq*(dgdhtab(itab+1)-dgdhtab(itab)))
      enddo
      bonet1_0mega = bonet1_0mega/hpi

!       write(69,*) 'i= ', i, 'h= ', hp(i), 'nn= ', nn(i), 'wn= ', bonet1_wn
      
      return
      end
!***********************************************************************
      subroutine bonetsum_d2(i,r2cut,ncand,cand,bonet1_wn, bonet1_0mega)
!     bonetsum over the candidates of rho_and_h that lie within sqrt(r2cut)
!     of particle i; their squared distances come from the tree search, with
!     the same arithmetic as bonetsum, which sums them in the same order
      use kdtree2_module
      include 'starsmasher.h'
      integer i,ncand,j,k,itab
      type(kdtree2_result) :: cand(ncand)
      real*8 r2cut,bonet1_wn, bonet1_0mega
      real*8 h2,hpi,ctaboverh2,xq,fq

      bonet1_wn    = 0
      bonet1_0mega = 0

      hpi=hp(i)
      h2=hpi**2
      ctaboverh2=ctab/h2
      do k=1,ncand
         if(cand(k)%dis.lt.r2cut) then
            j=cand(k)%idx
            if(u(j).ne.0.d0) then
               xq=min(ctaboverh2*cand(k)%dis,4.d0*ctab)
               itab=int(xq) + 1
               fq=xq-dble(itab-1)
               bonet1_wn     = bonet1_wn    + (gtab(itab)&
                    +fq*(gtab(itab+1)-gtab(itab)))
               bonet1_0mega  = bonet1_0mega - (dgdhtab(itab)&
                    +fq*(dgdhtab(itab+1)-dgdhtab(itab)))
            endif
         endif
      enddo
      bonet1_0mega = bonet1_0mega/hpi

      return
      end
!***********************************************************************
      subroutine bonetsum_d2g(i,r2cut,ncand,cand,kloc,cu,bonet1_wn, bonet1_0mega)
!     bonetsum_d2 for a particle of a group: the gas flag of each candidate (cu, in the order of the group's candidates; kloc says
!     which one each candidate is) is read from the copy of the group instead of from u
      use kdtree2_module
      include 'starsmasher.h'
      integer i,ncand,k,itab,kloc(*)
      type(kdtree2_result) :: cand(ncand)
      real*8 r2cut,bonet1_wn, bonet1_0mega,cu(*)
      real*8 h2,hpi,ctaboverh2,xq,fq

      bonet1_wn    = 0
      bonet1_0mega = 0

      hpi=hp(i)
      h2=hpi**2
      ctaboverh2=ctab/h2
      do k=1,ncand
         if(cand(k)%dis.lt.r2cut) then
            if(cu(kloc(k)).ne.0.d0) then
               xq=min(ctaboverh2*cand(k)%dis,4.d0*ctab)
               itab=int(xq) + 1
               fq=xq-dble(itab-1)
               bonet1_wn     = bonet1_wn    + (gtab(itab)&
                    +fq*(gtab(itab+1)-gtab(itab)))
               bonet1_0mega  = bonet1_0mega - (dgdhtab(itab)&
                    +fq*(dgdhtab(itab+1)-dgdhtab(itab)))
            endif
         endif
      enddo
      bonet1_0mega = bonet1_0mega/hpi

      return
      end
!***********************************************************************
      subroutine bonetsumwithphi_g(i,nl,ldis,lam,lu,bonet1_rho,&
          bonet1_omega, bonet1_0mega, bonet1_psi, bonet1_wn)
!     bonetsumwithphi for a gas particle i with dynhco=0 and a non-periodic box, whose neighbours are the nl entries of ldis
!     (squared distance), lam (mass) and lu (gas flag): the same terms in the same order as the loop over list() of
!     bonetsumwithphi, which finds the squared distance with the same sum as the tree
      include 'starsmasher.h'
      integer i,nl,in,itab
      real*8 ldis(*),lam(*),lu(*)
      real*8 bonet1_rho, bonet1_omega, bonet1_0mega
      real*8 bonet1_psi, bonet1_wn
      real*8 r2,h3,h2,hpi,h4,ctaboverh2,xq,fq
      real*8 hpitilde,h2tilde,ctaboverh2tilde,xqtilde,fqtilde
      integer itabtilde

      hpi = hp(i)
      h2=hpi**2
      ctaboverh2=ctab/h2
      bonet1_rho   = 0.d0
      bonet1_omega = 0.d0
      bonet1_0mega = 0.d0
      bonet1_psi   = 0.d0
      bonet1_wn    = 0.d0
      hpitilde=hpi - hfloor
      h2tilde=hpitilde**2
      ctaboverh2tilde=ctab/h2tilde
      h3=hpi*h2
      h4=h2*h2
      do in=1,nl
         r2=ldis(in)
         xq=min(ctaboverh2*r2,4.d0*ctab)
         itab=int(xq)+1
         fq=xq-dble(itab-1)
         if(r2.lt.4.d0*h2) then
         if(nselfgravity.eq.1 .or. lu(in).eq.0.d0)&
              bonet1_psi   = bonet1_psi   + lam(in)*(dphidhtab(itab)&
              +fq*(dphidhtab(itab+1)-dphidhtab(itab)))
         endif
         if(lu(in).ne.0.d0) then
            if(r2.lt.4d0*h2tilde) then
               xqtilde=ctaboverh2tilde*r2
               itabtilde=int(xqtilde)+1
               fqtilde=xqtilde-dble(itabtilde-1)
               bonet1_wn    = bonet1_wn    + (gtab(itabtilde)&
                    +fqtilde*(gtab(itabtilde+1)-gtab(itabtilde)))
               bonet1_0mega = bonet1_0mega - (dgdhtab(itabtilde)&
                    +fqtilde*(dgdhtab(itabtilde+1)-dgdhtab(itabtilde)))
            endif
            if(r2.lt.4.d0*h2) then
            bonet1_rho   = bonet1_rho   + lam(in)*(wtab(itab)&
                 +fq*(wtab(itab+1)-wtab(itab)))
            bonet1_omega = bonet1_omega + lam(in)*(dwdhtab(itab)&
                 +fq*(dwdhtab(itab+1)-dwdhtab(itab)))
            endif
         endif
      enddo
      bonet1_rho   = bonet1_rho/h3
      bonet1_omega = bonet1_omega/h4
      bonet1_psi   = bonet1_psi/h2
      bonet1_0mega = bonet1_0mega/hpitilde
      return
      end
!***********************************************************************
      subroutine bonetsumwithphi(i,bonet1_rho,&
          bonet1_omega, bonet1_0mega, bonet1_psi, bonet1_wn)
!     compute density of particle i:
      include 'starsmasher.h'                                         
      real*8 r2,h3,h2,hpi, h4
      real*8 bonet1_rho, bonet1_omega, bonet1_0mega
      real*8 bonet1_psi, bonet1_wn
      integer itab,j,in,i
      real*8 ctaboverh2,xq,fq
      real*8 bonetdphidh
      real*8 hpitilde,h2tilde,ctaboverh2tilde,xqtilde,fqtilde
      integer itabtilde
      real*8 pbcdist2

      hpi = hp(i)
      h2=hpi**2
      ctaboverh2=ctab/h2
      if(u(i).ne.0.d0 .or. dynhco.ge.1) then

         bonet1_rho   = 0.d0
         bonet1_omega = 0.d0
         bonet1_0mega = 0.d0
         bonet1_psi   = 0.d0
         bonet1_wn    = 0.d0
         
         hpitilde=hpi - hfloor
         if(dynhco.eq.3) hpitilde=hdynco(i)
         h2tilde=hpitilde**2
         ctaboverh2tilde=ctab/h2tilde
         h3=hpi*h2
         h4=h2*h2
         !     accuumulate contributions:
         do in=1,nn(i)
            j=list(first(i)+in)
            r2=(x(i)-x(j))**2.d0+(y(i)-y(j))**2.d0+(z(i)-z(j))**2.d0
            if(periodic) r2=pbcdist2(i,j)
            xq=min(ctaboverh2*r2,4.d0*ctab)
            itab=int(xq)+1
            fq=xq-dble(itab-1)

            ! the u(j).eq.0 is necessary in the next line because we always do gravity
            ! with point particles.  A point particle i likewise always does gravity
            ! with everything, but it has no self-potential term, so skip j=i then.
            ! the list can reach beyond 2h (h capped below htilde), where
            ! the kernel and its tables end
            if(r2.lt.4.d0*h2) then
            if((nselfgravity.eq.1 .or. u(j).eq.0.d0 .or. u(i).eq.0.d0)&
                 .and. .not.(u(i).eq.0.d0 .and. j.eq.i))&
                 bonet1_psi   = bonet1_psi   + am(j)*(dphidhtab(itab)&
                 +fq*(dphidhtab(itab+1)-dphidhtab(itab)))
            endif
            if(u(j).ne.0.d0) then
               if(r2.lt.4d0*h2tilde) then
                  xqtilde=ctaboverh2tilde*r2
                  itabtilde=int(xqtilde)+1
                  fqtilde=xqtilde-dble(itabtilde-1)
                  bonet1_wn    = bonet1_wn    + (gtab(itabtilde)&
                       +fqtilde*(gtab(itabtilde+1)-gtab(itabtilde)))
                  bonet1_0mega = bonet1_0mega - (dgdhtab(itabtilde)&
                       +fqtilde*(dgdhtab(itabtilde+1)-dgdhtab(itabtilde)))
               endif
               if(r2.lt.4.d0*h2) then
               bonet1_rho   = bonet1_rho   + am(j)*(wtab(itab)&
                    +fq*(wtab(itab+1)-wtab(itab)))
               bonet1_omega = bonet1_omega + am(j)*(dwdhtab(itab)&
                    +fq*(dwdhtab(itab+1)-dwdhtab(itab)))
               endif
            endif
         enddo
         bonet1_rho   = bonet1_rho/h3
         bonet1_omega = bonet1_omega/h4
         bonet1_psi   = bonet1_psi/h2
         bonet1_0mega = bonet1_0mega/hpitilde
      else
         bonet1_rho   = 0.d0
         do in=1,nn(i)
            j=list(first(i)+in)
            r2=(x(i)-x(j))**2.d0+(y(i)-y(j))**2.d0+(z(i)-z(j))**2.d0
            if(periodic) r2=pbcdist2(i,j)
            xq=min(ctaboverh2*r2,4.d0*ctab)
            itab=int(xq)+1
            fq=xq-dble(itab-1)
            if(u(j).ne.0.d0) then
               bonet1_rho   = bonet1_rho   + am(j)*(wtab(itab)&
                    +fq*(wtab(itab+1)-wtab(itab)))
            endif
         enddo
         bonet1_rho   = bonet1_rho/hpi**3
         bonet1_omega = 0.d0
         bonet1_psi   = 0.d0
         bonet1_0mega = 1.d30
      endif

      return
      end

!***********************************************************************
      subroutine bonetfuncd(i,bonetfunc,dbonetfuncdh)
      include 'starsmasher.h'
      real*8 bonetfunc,hpi,bonetrhos,bonetdrhodh,dbonetfuncdh
      integer i

      call bonetsum(i, bonetrhos, bonetdrhodh)
!      if(u(i).ne.0.d0) then
         bonetfunc    = bonetrhos - nnopt
!      else
!         write(69,*) 'bonetfuncd should not be called for core'
!         stop
!      endif
      dbonetfuncdh = bonetdrhodh

      return
      end
!***********************************************************************
!     true if tstep needs the smoothed accelerations of vdotsm.  Only the criteria dt2 (cn2) and dt4 (cn4) read them, and with cn2
!     and cn4 of 1d29 or more (the default is 1d30) the reciprocals 1/dt2 and 1/dt4 are far below the rounding of the sum
!     1/dt1+1/dt2+1/dt3+1/dt4, so that vdotsm cannot change the step.  Never in a relaxation (nrelax=1).  vdotsm reads the
!     neighbour lists in list(), so whoever keeps them on the GPU (gpusph_rhoh) copies them when this is true.
      logical function needvdotsm()
      include 'starsmasher.h'
      needvdotsm=(nrelax.ne.1 .and. (cn2.lt.1.d29 .or. cn4.lt.1.d29))
      return
      end
!***********************************************************************
      subroutine vdotsm
!     compute smoothed acceleration of particle i:
      include 'starsmasher.h'                                         
      real*8 r2,h3,h2,hpi
      integer itab,j,in,i,iw,nloop
      real*8 invh2,xq,fq,wij
      real*8 pbcdist2

!     block steps (blkdist): computed for this rank's share, which holds the
!     neighbour lists, then shared.  Particles not solved this substep have
!     no list and get zero, as they always did.
      if(blkdist) then
         do i=1,ntot
            vxdotsm(i)=0.d0
            vydotsm(i)=0.d0
            vzdotsm(i)=0.d0
         enddo
         nloop=nwmine
      else
         nloop=n_upper-n_lower+1
      endif
!     every particle sums its own neighbours in list order: one thread per particle, so no
!     sum depends on the number of threads
!$omp parallel do schedule(dynamic,64) private(iw,i,hpi,h2,h3,invh2,in,j,r2,xq,itab,fq,wij)
      do iw=1,nloop
         if(blkdist) then
            i=wmine(iw)
         else
            i=n_lower+iw-1
         endif
         vxdotsm(i)=0.d0
         vydotsm(i)=0.d0
         vzdotsm(i)=0.d0
         hpi=hp(i)
         h2=hpi**2
         h3=hpi*h2
         invh2 = 1.d0/h2
         
!     accumulate contributions:
         do in=1,nn(i)
            j=list(first(i)+in)
            if(u(j).ne.0.d0)then
               r2=(x(i)-x(j))**2.d0+(y(i)-y(j))**2.d0+(z(i)-z(j))**2.d0
               if(periodic) r2=pbcdist2(i,j)
               xq=ctab*min(r2*invh2,4.d0)
               itab=int(xq)+1
               fq=xq-dble(itab-1)
               wij=wtab(itab)+fq*(wtab(itab+1)-wtab(itab))
               vxdotsm(i)=vxdotsm(i)+am(j)*&
                    wij*vxdot(j)
               vydotsm(i)=vydotsm(i)+am(j)*&
                    wij*vydot(j)
               vzdotsm(i)=vzdotsm(i)+am(j)*&
                    wij*vzdot(j)
            endif
         enddo
!     (a point mass has rho=0, and only gas particles use vdotsm)
         if(rho(i).gt.0.d0) then
            vxdotsm(i)=vxdotsm(i)/(h3*rho(i))
            vydotsm(i)=vydotsm(i)/(h3*rho(i))
            vzdotsm(i)=vzdotsm(i)/(h3*rho(i))
         endif
      enddo
      if(blkdist) then
         call sync_w(vxdotsm)
         call sync_w(vydotsm)
         call sync_w(vzdotsm)
      endif

      return
      end
!***********************************************************************
      subroutine getcoms
!     get the centers of mass
      include 'starsmasher.h'
      real*8 xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      real*8 vxcm1,vycm1,vzcm1,vxcm2,vycm2,vzcm2
      common/centersofmass/xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      common/vcentersofmass/vxcm1,vycm1,vzcm1,vxcm2,vycm2,vzcm2
      integer i
      integer corepts1,corepts2
      common/core/corepts1,corepts2

      xcm1=0.d0
      ycm1=0.d0
      zcm1=0.d0
      am1=0.d0                                                        
      xcm2=0.d0
      ycm2=0.d0
      zcm2=0.d0
      vxcm1=0.d0
      vycm1=0.d0
      vzcm1=0.d0
      vxcm2=0.d0
      vycm2=0.d0
      vzcm2=0.d0
      am2=0.d0


      if(myrank.eq.0) write(69,*) 'n,ntot,corepts1',n,ntot,corepts1

      do i=1,n1
         am1=am1+am(i)
         xcm1=xcm1+am(i)*x(i)                                           
         ycm1=ycm1+am(i)*y(i)                                           
         zcm1=zcm1+am(i)*z(i)                                           
         vxcm1=vxcm1+am(i)*vx(i)
         vycm1=vycm1+am(i)*vy(i)
         vzcm1=vzcm1+am(i)*vz(i)        
      enddo
      do i=n1+1,ntot
         am2=am2+am(i)
         xcm2=xcm2+am(i)*x(i)
         ycm2=ycm2+am(i)*y(i)
         zcm2=zcm2+am(i)*z(i)
         vxcm2=vxcm2+am(i)*vx(i)
         vycm2=vycm2+am(i)*vy(i)
         vzcm2=vzcm2+am(i)*vz(i)
      enddo

      if(am1.ne.0.d0) then
         xcm1=xcm1/am1
         ycm1=ycm1/am1
         zcm1=zcm1/am1  
         vxcm1=vxcm1/am1
         vycm1=vycm1/am1
         vzcm1=vzcm1/am1  
      endif
      if(am2.ne.0.d0) then
         xcm2=xcm2/am2
         ycm2=ycm2/am2
         zcm2=zcm2/am2 
         vxcm2=vxcm2/am2
         vycm2=vycm2/am2
         vzcm2=vzcm2/am2 
      endif

      if(myrank.eq.0)write(69,'(a,7g11.3)')'getcoms:',xcm1,xcm2

      return
      end


!***********************************************************************
      subroutine no_smoothing_length(i,h0)
!     The search of the smoothing length of particle i, from h0, has not found it.
!     It is where the gas particles within 2h, each with a weight of 1 at most, make
!     nnopt.  Stop with an explanation instead of searching for ever.
      include 'starsmasher.h'
      include 'mpif.h'
      integer i,k,iu,ngas,ierr
      real*8 h0
      ngas=count(u(1:n).ne.0.d0)
      do k=1,2
         iu=6
         if(k.eq.2) iu=69
         if(k.eq.2 .and. myrank.ne.0) exit
         write(iu,'(a,i0,a,g13.5)')' StarSmasher: no smoothing length found for particle ',i,', starting from ',h0
         write(iu,'(a,i0,a,i0,a)')'   There are ',ngas,' gas particles, and the search wants nnopt=',nnopt,' of them.'
         write(iu,'(a)')'   It starts from the h of the start file, or of the step before, which must be a number above 0.'
         call flush(iu)
      enddo
      call mpi_abort(mpi_comm_world,1,ierr)
      stop
      end
!***********************************************************************
      subroutine check_neighbor_capacity(i)
!     The neighbour lists of all local particles are packed end to end into
!     list(), which starsmasher.h dimensions as nnmax*nmax. Nothing in the
!     kd-tree search bounds how many neighbours one particle may have, so a
!     large nnopt or an unusually clustered configuration can run off the end
!     of the array. Stop with an explanation instead of corrupting memory.
      include 'starsmasher.h'
      include 'mpif.h'
      integer i,ierr

      if(first(i)+nn(i).gt.nnmax*nmax) then
         write(6,*)
         write(6,*)'StarSmasher: neighbour list storage exhausted.'
         write(6,*)'  rank                    =',myrank
         write(6,*)'  particle                =',i
         write(6,*)'  slots needed so far     =',first(i)+nn(i)
         write(6,*)'  capacity (nnmax*nmax)   =',nnmax*nmax
         write(6,*)'  nnopt                   =',nnopt
         write(6,*)'  neighbours of this particle =',nn(i)
         write(6,*)'Reduce nnopt in sph.input, or raise nnmax in'
         write(6,*)'starsmasher.h and rebuild.'
         write(6,*)
         if(myrank.eq.0) then
            write(69,*)'neighbour list storage exhausted:'
            write(69,*)'  needed',first(i)+nn(i),' capacity',nnmax*nmax
            write(69,*)'  at particle',i,' with nnopt=',nnopt
            write(69,*)'  reduce nnopt, or raise nnmax and rebuild'
         endif
         call flush(6)
         call mpi_abort(mpi_comm_world,1,ierr)
         stop
      endif

      return
      end
!***********************************************************************
      subroutine brute_r2(i,r2,cnt,results)
!     All particles j (self included) with squared distance <= r2 from i, in
!     index order, as a direct search over all particles would give.  Uses
!     the kept tree (stale_tree_mod) when stale_tree_prepare has set it up.
      use kdtree2_module
      use stale_tree_mod
      include 'starsmasher.h'
      integer i,cnt,j,k,nf,m,gap
      real*8 r2,d2,rq
      type(kdtree2_result) :: results(n)
      type(kdtree2_result) :: tmp
      cnt=0
      if(associated(stree) .and. sn.eq.n) then
         rq=sqrt(r2)+2.d0*sdmax
!     the search fills results (room for n elements, as every thread's scratch has for this path), and the candidates
!     within r2 are then moved to the front of it, in the order found: cnt never gets ahead of k, so no one is overwritten
!     before it is read.  (Each thread has its own results.)
         call kdtree2_r_nearest_around_point(tp=stree,idxin=i,&
              correltime=-1,r2=rq*rq*(1.d0+1.d-12),nfound=nf,nalloc=n,&
              results=results)
         do k=1,nf
            j=results(k)%idx
            d2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
            if(d2.le.r2) then
               cnt=cnt+1
               results(cnt)%idx=j
               results(cnt)%dis=d2
            endif
         enddo
!     index order (shell sort)
         gap=cnt/2
         do while(gap.gt.0)
            do k=gap+1,cnt
               tmp=results(k)
               m=k
               do while(m.gt.gap)
                  if(results(m-gap)%idx.le.tmp%idx) exit
                  results(m)=results(m-gap)
                  m=m-gap
               enddo
               results(m)=tmp
            enddo
            gap=gap/2
         enddo
      else
         do j=1,n
            d2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
            if(d2.le.r2) then
               cnt=cnt+1
               results(cnt)%idx=j
               results(cnt)%dis=d2
            endif
         enddo
      endif
      return
      end
!***********************************************************************
      subroutine stale_tree_prepare(hsmall)
!     Measure how far particles have moved since the kept tree was built,
!     and rebuild it when that is more than a quarter of hsmall (the
!     smallest smoothing length to be solved) or the particle number changed.
      use kdtree2_module
      use stale_tree_mod
      include 'starsmasher.h'
      real*8 hsmall,d2max
      integer k
      d2max=0.d0
      if(associated(stree) .and. sn.eq.n) then
         do k=1,n
            d2max=max(d2max,(x(k)-sxb(1,k))**2+(y(k)-sxb(2,k))**2&
                 +(z(k)-sxb(3,k))**2)
         enddo
      endif
      sdmax=sqrt(d2max)
      if(.not.associated(stree) .or. sn.ne.n .or. sdmax.gt.0.25d0*hsmall) then
         if(associated(stree)) call kdtree2_destroy(stree)
         if(allocated(sxb)) deallocate(sxb)
         allocate(sxb(3,n))
         do k=1,n
            sxb(1,k)=x(k)
            sxb(2,k)=y(k)
            sxb(3,k)=z(k)
         enddo
         stree => kdtree2_create(sxb,sort=.false.,rearrange=.true.)
         sn=n
         sdmax=0.d0
         nrebuild=nrebuild+1
      endif
      ncalls=ncalls+1
      return
      end
