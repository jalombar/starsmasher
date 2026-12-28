!***********************************************************************
!     SPH on the GPUs (input options ngpusph and ngpusphcheck): the Fortran side of SPHgrav_lib2/sph_gpu.cu.
!
!     ngpusph is a bit mask; bit 1 (value 1) solves the smoothing lengths on the GPU and makes the neighbour lists, the
!     density and the other sums of the SPH (rho, omega, 0mega, psi, wn) there.  The results are the bits the CPU gives: the
!     same sequence of trial values and steps as solve_particle, the same sums in the same order (the neighbours in the order
!     of their index), in double precision without fused multiply-add.  A particle that the GPU does not do (more than 2048
!     candidates, or no room for its list) is solved by the CPU with the code that always did it.  Where the GPU cannot do what is asked the CPU does the
!     whole step, and a line of log0.sph says why (once, and again when the reason changes).  The reasons are fixed by the build
!     and the input, never by how long something takes:
!        1  this build has no GPU code (make cpu, the Metal build)
!        2  the CPU code of this build fuses multiplications and additions (MARCH, aarch64): its bits are not the GPU's
!        3  periodic box
!        4  dynhco>0 (the smoothing lengths of the point particles)
!        5  nblock=1 (block time steps)
!        6  this process has no GPU of its own (the node has too few)
!        7  an error of CUDA (the line before it says which); the CPU does the work from then on
!        8  the lists do not fit in list()
!        9  the first step of the run (dt=0: the guess of the smoothing length can be far off)
!     ngpusphcheck=1 makes the CPU do its work too and compares: the run stops at the first particle that differs, with the
!     quantity and the two values.
!
!     Bit 2 (value 2) puts the pair sums of uvdots on the GPU: div v and curl v (getderivs), the accelerations, du/dt and
!     uijmax (uvchunk, uvpairs, Balsara's viscosity of balAV3.f).  It needs bit 1 (ngpusph is 0, 1 or 3): the lists and the
!     sums it reads are the ones of that step.  Every term of a pair is formed with the operations, tables and order of the
!     CPU, and the sums are made in the order of the CPU (the gather part in the order of the list, the scatter part chunk by
!     chunk), with no atomic operation on floating-point numbers, so that the results are the same bits in every run.  The
!     one difference is the root of the viscosity term, which the CPU takes with pow (r2**0.5d0) and the GPU with sqrt: the
!     bits of the CPU are given where no pair moves towards each other (the viscosity off, or nothing approaching), and
!     differ in the last bit of some terms otherwise.  Block steps (nblock=1) are done: the same particles as the CPU.  The
!     reasons for the CPU to do the whole step, for the forces (log line "ngpusph: the pair sums (forces)"):
!        1, 2, 3, 4, 6, 7  as above
!       10  nav=4 (the Riemann solver is on the CPU)
!       11  nintvar=3
!     Bit 4 (value 4, ngpusph=7) is the work of the third part, in steps.  The first is the Verlet lists: the candidates of the
!     first search of the smoothing length of each particle (every particle within a radius a fraction ngpusphskin larger than
!     the one asked for) are kept on the GPU from the call that made them and read from there while they are complete, that is
!     while the radius they cover, less twice the largest displacement of a particle since then, reaches the radius the search
!     needs; otherwise the search of that particle goes to the tree as before, and when more than 2% of the lists do not reach
!     the next call makes them again (a geometric criterion, never a time).  The candidates are the same, in the same order,
!     and the final filter r2<4h2 is the same: the same bits as ngpusph=3.  One GPU for the rank (with several the search is
!     as before).  The second is that the neighbour lists stay on the GPU (the forces read them there) and are not copied to list():
!     they are copied only if the CPU needs them (particles it solves itself, an error of CUDA in the forces).
!     ngpusphprec=1 (never the default) makes the terms of the pairs of the forces in single precision: the differences of positions
!     and velocities are made in double precision and rounded to float, the term is float (the tables too), and what is added up
!     (accelerations, du/dt, uijmax) is double.  div v and curl v, the smoothing lengths and the densities stay in double precision.
!     The results are not the bits of ngpusph=3: the differences are about 1e-6 of the acceleration of a particle (ngpusphcheck=2
!     writes them).
!     ngpusphcheck=2 runs the CPU pair sums after the GPU ones on the same data, compares them, and writes one line to log0.sph
!     for each call with the differences (the run goes on with the CPU results); 3 is 1 and 2.
!***********************************************************************
      module gpusph_mod
      use iso_c_binding
!$    use omp_lib
      implicit none
!     Work that the CPUs do while the devices solve the smoothing lengths (gpusph_work, called by the library between the launch of the
!     kernels and the collection of their results): the structure of the tree of the gravity (gw_tree).  The caller sets what it wants
!     done before rho_and_h and clears it after.
      logical, save :: gw_tree=.false.
!     gv_ok: rho_and_h may start the gravity (gravforce) as soon as the smoothing lengths are final, before it does the pressure; gv_done
!     says that it did (the caller then does not call gravforce)
      logical, save :: gv_ok=.false., gv_done=.false.
!     gw_kd: the kd tree over all the particles too (rhoh_early_kd in advance.f90); gs_kdneed: the last call left particles to the CPUs, so that
!     it is likely to be needed again
      logical, save :: gw_kd=.false., gs_kdneed=.true.
!     gw_late: this call of the forces makes the pressure on the device (see gpusph_fwork)
      logical, save :: gw_late=.false.
!     gw_few: instead of the tree, the candidates of the particles the last call left (rhoh_few in advance.f90), when they are few
      logical, save :: gw_few=.false.
!     gw_pres: the pressure of this step has not been made by the CPUs: the forces make it on the device (bit 4 of ngpusph), and the CPUs
!     their own while the device works
      logical, save :: gw_pres=.false.
!     gw_ffirst: the forces are to go to the GPU before the gravity: while it solves the smoothing lengths the CPUs make only the structure
!     of the tree, and they finish it and start the visit while the GPU makes the forces.  gw_gravl: the gravity of this step is still to be
!     started, by the forces
      logical, save :: gw_ffirst=.false., gw_gravl=.false.
!     gw_enout: the sums of enout that do not need the gravity (enout_early in output.f) are made while the devices do the pair sums
      logical, save :: gw_enout=.false.
!     gw_fsend: the velocities are sent to the device while it solves (gpu_sph_fearly), for the forces that follow (set by gpusph_rhoh when the
!     lists stay on the device and the caller of rho_and_h has set gw_vkept)
      logical, save :: gw_fsend=.false.
!     The results straight to the arrays of the CPU (Direct in SPHgrav_lib2/sph_gpu.cu; SPHGPU_NODIRECT=1 turns it off): gw_dlate: uvdots is called by advance, which waits
!     itself for what is still on its way when uvdots returns; gs_dirask: uvdots takes the accelerations that the GPU made; gs_direct: they are, or will be, in vxdot, vydot
!     and vzdot, and the gravity in gx, gy, gz and grpot (from the forces to the end of uvdots)
      logical, save :: gw_dlate=.false., gs_dirask=.false., gs_direct=.false., gs_dirset=.false.
!     The state of the next step from the device (gpu_sph_state_ in SPHgrav_lib2/sph_gpu.cu; SPHGPU_NOSTATE=1 turns it off).  When the device has gone on with the right dt it has made the corrector of this
!     step and the predictor of the next.  If nothing reads the particles between the two (gi_wanted) the CPU makes neither: the numbers of the device are copied to x, y, z, vx, vy, vz, u, vxo, vyo, vzo
!     and uo.  gi_sdev: from the end of uvdots to the smoothing lengths of the next step, they are there or on their way (the library waits for them, and gpu_sph_state_wait where the CPU reads them first);
!     gi_sdt: the dt they were made with.  gi_vold: the accelerations of the last predictors (nvpred=2 or 3, velpred.f90) are on the device and not in the arrays of the CPU
      logical, save :: gi_sdev=.false., gi_vold=.false.
      real*8, save :: gi_sdt=0.d0
!     A snapshot that is due at the end of a step that stays on the device (see gs_hp0 below) is made from what the device holds of it (gpu_sph_file_ in SPHgrav_lib2/sph_gpu.cu; SPHGPU_NOFILE=1 turns it
!     off): the CPU does not end the step for it, and the device goes on.  gi_fcan: the device can do it; gi_fnear: and it has been told that a snapshot may be due now; gi_file: the snapshot is on its way to
!     the arrays of the CPU, for output (output.f), which writes it with the time gi_ft and the step gi_fdt.  With a long step (nfew) these are those of the usual one: the snapshot is what it would be if
!     the run went on with that
      logical, save :: gi_fcan=.false., gi_fnear=.false., gi_file=.false.
      real*8, save :: gi_ft=0.d0, gi_fdt=0.d0
!     The step that stays on the device (Keep in SPHgrav_lib2/sph_gpu.cu; SPHGPU_NOKEEP=1 turns it off).  In most steps only enout reads the particles, and with the forces in single
!     precision (ngpusphprec>0) and the tree of the gravity made on the device (ngravdevtree=1) the device makes its sums (gi_enout): the arrays of the CPU are then left as they were,
!     step after step (gpu_sph_keep_now says whether that is so now).  gpu_sph_bring puts the particles of now in them: it is called wherever the CPU is about to read them after all.
!     gs_hp0: hp0 holds the guesses of h
      logical, save :: gs_hp0=.false.
!     gw_vkept: the caller of rho_and_h says that nothing writes the velocities and u between that call and the forces that follow it (advance
!     does; eatem, which takes a half step back in between, does not, and its forces send them as they are then)
      logical, save :: gw_vkept=.false.
!     0: the library has not been asked yet, 1: ready, 2: not usable (gs_why says why)
      integer, save :: gs_state=0, gs_why=0
!     the reason written last, for the smoothing lengths (1) and the forces (2)
      integer, save :: gs_said(2)=(/-1,-1/)
!     ngpusphcheck=2: calls of the forces compared
      integer, save :: gs_ncheck=0
!     the smoothing lengths, sums and lists of this step were just made on the GPU (the forces use what the devices hold if the
!     library can, see gpu_sph_forces)
      logical, save :: gs_fresh=.false.
!     the lists of the neighbours of this step are in list() (they may have stayed on the GPU, see gpusph_lists)
      logical, save :: gs_lhere=.true.
!     1 for the particles of the rank (i-n_lower+1) that the GPU did not do
      integer, allocatable, save :: gs_flag(:)
!     the same particles as a list (gs_list(1:gs_nlist), in increasing order): rho_and_h solves only those
      integer, allocatable, save :: gs_list(:)
      integer, save :: gs_nlist=0
!     The integration on the device (SPHgrav_lib2/sph_gpu.cu, IntState; SPHGPU_NOINT=1 turns it off, SPHGPU_INTCHECK=1 compares it with the CPU at every step): at the end of a step
!     the device is told dt (gi_go) and goes on by itself with the corrector of this step, the predictor of the next one and the smoothing lengths of the next step, while the CPU
!     does what it always did.  gi_pending: it was told, and the next smoothing lengths have to decide whether to collect what it made; gi_hash: the sum of the bits of the CPU's
!     data (made in the predictor loop of advance) that the device's has to equal.  gi_on: the integration on the device is on (the library has it, SPHGPU_NOINT is not set and the
!     test of the sum passed).  gi_fresh: gi_hash was made by the predictor of this step; rho_and_h is also called outside advance (eatem, skipahead), and there is no sum of this
!     state then: what the device made is dropped without being compared.
      logical, save :: gi_pending=.false., gi_on=.false., gi_set=.false., gi_dbg=.false., gi_fresh=.false.
      integer(8), save :: gi_hash=0
!     the steps in which it was asked and the reasons for which it was not made
      integer, save :: gi_ncall=0, gi_nrefused=0, gi_narm(0:4)=0
!     gi_limok: the candidates of dt of this step have given the smallest value of each of the four limits of tstep (gi_lim), its first particle
!     (gi_ilim) and the smallest step (gi_dtall): tstep takes them (and clears it) instead of going through the particles
      logical, save :: gi_limok=.false.
      real*8, save :: gi_lim(4)=1.d30, gi_dtall=0.d0
      integer, save :: gi_ilim(4)=0
!     ngpusphcheck: what the GPU made, kept to compare with what the CPU makes
      real*8, allocatable, save :: ck_hp(:),ck_rho(:),ck_om(:),ck_om0(:),ck_psi(:),ck_wn(:),hp0(:)
      integer, allocatable, save :: ck_nn(:),ck_first(:),ck_list(:)
      integer, save :: ck_ltot=0

      contains

!     What the CPUs do while the devices solve (called from gpu_sph_rhoh_, on the thread that calls it, with the data of the call
!     unchanged: the work reads positions and masses and writes only what no one else reads)
      subroutine gpusph_work() bind(C, name='gpusph_work_cb')
      include 'starsmasher.h'
      integer ierrf,kept
      if(gw_fsend) call gpu_sph_fearly(n,vx,vy,vz,u,ierrf)
      kept=0
      if(gi_sdev) call gpu_sph_keep_now(kept)
      if(kept.eq.1 .and. (gw_kd .or. gw_few)) then
!        (the CPUs expect to solve some of the particles)
         call gpu_sph_bring
         call gs_hguess
      else if(gi_sdev .and. kept.eq.0) then
         call gpu_sph_state_wait(1)
      endif
      if(gw_kd) call rhoh_early_kd
      if(gw_few) call rhoh_early_few(gs_nlist,gs_list,hp0)
      if(gw_tree) call tree_early_struct(gw_ffirst)
      end subroutine gpusph_work

!     What the CPUs do while the devices do the pair sums of the forces (called from gpu_sph_forces_, on the thread that calls it)
      subroutine gpusph_fwork() bind(C, name='gpusph_fwork_cb')
      use enout_early_mod, only: eo_ready
      call gpusph_pres
!     (with the pressure still to be made the device might wait for these sums: they are left to gpusph_fafter)
      if(gw_enout .and. .not.eo_ready .and. .not.gw_late) call enout_early
      end subroutine gpusph_fwork

!     what gpusph_fwork left, called by the library when the device has been started on the next step, or has not finished the gravity yet
      subroutine gpusph_fafter() bind(C, name='gpusph_fafter_cb')
      use enout_early_mod, only: eo_ready
      integer yes
      call gpu_sph_enout_on(yes)
      if(yes.eq.1) return
      if(gw_enout .and. .not.eo_ready) call enout_early
      end subroutine gpusph_fafter

!     the gravity of this step is started (gw_gravl).  If the visit is not one that the integration on the device can use, that is told not
!     to go on by itself in the middle of this step (gi_arm took it for granted)
      subroutine gpusph_fgrav() bind(C, name='gpusph_fgrav_cb')
      include 'starsmasher.h'
      integer gok
      if(.not.gw_gravl) return
      gw_gravl=.false.
      call gravforce
      call gt_int_early_ok(n,gok)
      if(gok.eq.0) call gpu_sph_int_disarm
      end subroutine gpusph_fgrav

!     true if the forces should go to the GPU before the gravity: when they can make the pressure there (one GPU; the library must have been
!     used already).  SPHGPU_GRAVFIRST=1 turns it off (the same bits)
      logical function gpusph_ffirst()
      integer l
      character(len=8) ev
      integer, save :: gfirst=-1
      gpusph_ffirst=.false.
      if(gfirst.lt.0) then
         call get_environment_variable('SPHGPU_GRAVFIRST',ev,l)
         gfirst=min(l,1)
      endif
      if(gfirst.eq.0 .and. gs_state.eq.1) gpusph_ffirst=gpusph_eosok(.true.)
      end function gpusph_ffirst

!     the gravity and the pressure of the CPUs, if they are still to be made
      subroutine gpusph_pres() bind(C, name='gpusph_pres_cb')
      call gpusph_fgrav
      if(gw_pres) then
         call gpu_sph_bring
         call pressure
      endif
      gw_pres=.false.
      end subroutine gpusph_pres

!     the pressures por2 of the m particles idx (from 0), for the device (see EosState in sph_gpu.cu)
      subroutine gpusph_eosfew(m,idx,val) bind(C, name='gpusph_eosfew_cb')
      include 'starsmasher.h'
      integer(c_int) m,idx(*)
      real(c_double) val(*)
      real*8 gmaxdev
      integer k
      gmaxdev=0.d0
      if(m.gt.0) call gpu_sph_bring
!$omp parallel do schedule(static) reduction(max:gmaxdev) if(m.gt.200)
      do k=1,m
         call pressure_one(idx(k)+1,gmaxdev)
         val(k)=por2(idx(k)+1)
      enddo
      end subroutine gpusph_eosfew

!     the pressures p and the temperatures tt that the device made, for the CPUs: what pressure leaves, but that the m particles idx (from 0)
!     are made here.  chk=1 (SPHGPU_INTCHECK): the CPUs make all of them, and the run stops at a difference.  chk=2: the device has put them
!     in por2 and tempcache itself
      subroutine gpusph_eosget(p,tt,m,idx,chk) bind(C, name='gpusph_eosget_cb')
      include 'starsmasher.h'
      real(c_double) p(*),tt(*)
      integer(c_int) m,idx(*),chk
      real*8 gmaxdev
      logical, allocatable :: mine(:)
      integer i,k
      if(.not.gw_pres) return
      if(chk.eq.1 .or. m.gt.0) call gpu_sph_bring
      if(chk.eq.1) then
         call pressure
         gw_pres=.false.
         allocate(mine(n))
         mine=.false.
         do k=1,m
            mine(idx(k)+1)=.true.
         enddo
         do i=n_lower,n_upper
            if(mine(i) .or. u(i).eq.0.d0) cycle
            if(same8(p(i),por2(i)) .and. same8(tt(i),tempcache(i))) cycle
            write(6,*) 'gpusph (SPHGPU_INTCHECK): pressure and temperature of the device and of the CPU differ, particle ',i,&
                 p(i),por2(i),tt(i),tempcache(i)
            stop 'SPHGPU_INTCHECK: the pressure of the device'
         enddo
         return
      endif
      call pressure_memo_set
      tmemo_all=chk.eq.2
      if(chk.ne.2) then
!$omp parallel do schedule(static)
      do i=n_lower,n_upper
         por2(i)=p(i)
         if(u(i).ne.0.d0) then
            tempcache(i)=tt(i)
            tmemo_u(i)=u(i)
            tmemo_rho(i)=rho(i)
            tmemo_mu(i)=meanmolecular(i)
         endif
      enddo
      endif
      gmaxdev=0.d0
!$omp parallel do schedule(static) reduction(max:gmaxdev) if(m.gt.200)
      do k=1,m
         call pressure_one(idx(k)+1,gmaxdev)
      enddo
      gw_pres=.false.
      end subroutine gpusph_eosget

!     true if the forces of this step can make the pressure on the device: bit 4 of ngpusph, ideal gas and radiation with u, one rank
!     and one device with shared steps, the smoothing lengths just made there (gpudone) and the forces about to be made there from the
!     lists it holds.  SPHGPU_NOEOS=1 turns it off (the same bits)
      logical function gpusph_eosok(gpudone)
      include 'starsmasher.h'
      logical gpudone
      integer nd,l
      character(len=8) ev
      integer, save :: noeos=-1
      gpusph_eosok=.false.
      if(noeos.lt.0) then
         call get_environment_variable('SPHGPU_NOEOS',ev,l)
         noeos=min(l,1)
      endif
      if(noeos.ne.0 .or. .not.gpudone .or. .not.gw_vkept) return
      if(neos.ne.1 .or. nintvar.ne.2 .or. nav.eq.4 .or. nprocs.ne.1 .or. nblock.ne.0) return
      if(ngpusphcheck.ne.0 .or. gpusph_skiplist().ne.1) return
      call gpu_sph_ndev(nd)
      gpusph_eosok=nd.eq.1
      end function gpusph_eosok

!     one line in log0.sph when the reason why the CPU does the work changes (0: the GPU does it)
      subroutine gpusph_say(what,why,part)
      include 'starsmasher.h'
      character(*) what
      integer why,part
      character(len=120) text
      if(why.eq.gs_said(part)) return
      gs_said(part)=why
      if(myrank.ne.0) return
      select case(why)
      case(0)
         text='on the GPU'
      case(1)
         text='on the CPUs: this build has no GPU code'
      case(2)
         text='on the CPUs: the CPU code of this build fuses multiplications and additions (MARCH)'
      case(3)
         text='on the CPUs: periodic box'
      case(4)
         text='on the CPUs: dynhco>0'
      case(5)
         text='on the CPUs: nblock=1'
      case(6)
         text='on the CPUs: this process has no GPU of its own'
      case(7)
         text='on the CPUs: error of CUDA (see the error log)'
      case(8)
         text='on the CPUs: the lists do not fit in list()'
      case(9)
         text='on the CPUs: the first step of the run'
      case(10)
         text='on the CPUs: nav=4 (Riemann solver)'
      case(11)
         text='on the CPUs: nintvar=3'
      case default
         text='on the CPUs'
      end select
      write(69,'(a,a,a,a)') 'ngpusph: ',trim(what),' ',trim(text)
      call flush(69)
      end subroutine gpusph_say

!     why=0 if the GPU can be used for this step, else the number of the reason; part 1: the smoothing lengths, 2: the forces
      subroutine gpusph_usable(why,part)
      include 'starsmasher.h'
      integer why,part,ok,ierr
      logical, external :: gt_devorder
      if(gs_state.eq.0) then
         call gpu_sph_available(ok)
         if(ok.eq.0) then
            gs_state=2
            gs_why=1
         else if(ok.eq.2) then
            gs_state=2
            gs_why=2
         else
            call gpu_sph_setup(myrank/((nprocs+ppn-1)/ppn),ngpuperrank,ngravprocs,ierr)
            if(ierr.eq.0) call gpu_sph_tables(ntab,gtab,dgdhtab,wtab,dwdhtab,dphidhtab,ctab,ierr)
            if(ierr.eq.0) call gpu_sph_ftables(ntab,dwtab,dgtab,ierr)
            call gpu_sph_prec(ngpusphprec)
            call gpu_sph_tree_grid(merge(1,0,gt_devorder()))
            if(ierr.eq.0) then
               gs_state=1
            else
               gs_state=2
               gs_why=7
               if(ierr.eq.1) gs_why=6
            endif
         endif
      endif
      why=0
      if(gs_state.eq.2) then
         why=gs_why
      else if(periodic) then
         why=3
      else if(dynhco.ne.0 .or. hcolim) then
         why=4
      else if(part.eq.2) then
         if(nav.eq.4) then
            why=10
         else if(nintvar.eq.3) then
            why=11
         endif
      else if(nblock.eq.1) then
         why=5
      else if(dt.le.0.d0) then
         why=9
      endif
      end subroutine gpusph_usable

!     The GPU found a problem it cannot get over: the CPU does the SPH from here on
      subroutine gpusph_fail(why)
      integer why
      gs_state=2
      gs_why=why
!     (the limits of the step that the device may have found are those of its own accelerations)
      gi_limok=.false.
      end subroutine gpusph_fail

!***********************************************************************
!     The smoothing lengths, densities and neighbour lists of the particles of the rank, on the GPU (the first part of
!     rho_and_h).  done: they are in the arrays (hp, rho, bonet_omega, bonet_0mega, bonet_psi, bonet_wn, zeta, nn, first and
!     list(1:ltot)), except for the nflag particles with gs_flag=1, which the CPU solves.  With ngpusphcheck=1 the result is
!     kept and the arrays are put back as they were (done=.false.): the CPU then does the whole step, and gpusph_compare
!     compares (checking=.true.).
!***********************************************************************
      subroutine gpusph_rhoh(divv,done,nflag,ltot,checking)
      use few_mod, only: few_most
      include 'starsmasher.h'
      real*8 hnarg,hdarg
      real*8 divv(*)
      logical done,checking
      integer nflag,ltot
      integer why,ierr,nown,listcap,i,io,skiplist,kept,adopt
      integer nthl,tid,tlo,thi,c,k,ntry
      integer, allocatable :: tcnt(:)
      real*8 skinarg
      type(c_funptr) :: workfn
      character(len=32) what
      what='h, rho and neighbour lists'
      done=.false.
      checking=.false.
      gs_fresh=.false.
      gs_lhere=.true.
      nflag=0
      ltot=0
      call gpusph_usable(why,1)
      if(why.ne.0) then
         call gi_shere
         call gpusph_say(what,why,1)
         return
      endif
      nown=n_upper-n_lower+1
      if(nown.le.0) return
      if(allocated(gs_flag)) then
         if(size(gs_flag).lt.nown) deallocate(gs_flag)
      endif
      if(.not.allocated(gs_flag)) allocate(gs_flag(nown))
!     the guesses of h: they are what the CPU starts from if the GPU does not finish, and for the check
      if(allocated(hp0)) then
         if(size(hp0).lt.nown) deallocate(hp0)
      endif
      if(.not.allocated(hp0)) allocate(hp0(nown))
!     (if the particles are on the device only, so are the guesses: the library puts them in hp itself if it does not finish)
      gs_hp0=.false.
      call gpu_sph_keep_now(kept)
      if(kept.eq.0) then
!        (nfew: those of the particles that have made short steps come with the state)
         if(gi_sdev .and. few_most.gt.0) call gpu_sph_state_wait(2)
         call gs_hguess
      endif
      listcap=nnmax*nmax
!     Verlet lists (bit 4 of ngpusph): the margin of the candidate lists kept between steps, as a fraction of the radius; 0 for none
      skinarg=0.d0
      if(iand(ngpusph,4).ne.0) skinarg=ngpusphskin
!     The lists stay on the GPU (bit 4) when the forces will be made there from them: shared steps, no check against the CPU, and
!     the forces can be done on the GPU in this run (the same reasons as in gpusph_forces).  If the CPU needs them they are copied;
!     it does when tstep calls vdotsm (cn2 or cn4 finite, see needvdotsm), which sums over list().
      skiplist=gpusph_skiplist()
      workfn=c_null_funptr
      gw_fsend=gw_vkept .and. skiplist.eq.1 .and. nblock.eq.0 .and. nrelax.le.1
      if(gw_tree .or. gw_kd .or. gw_few .or. gw_fsend) workfn=c_funloc(gpusph_work)
!     the integration on the device was started at the end of the step before: is what it made what this call would make?
      adopt=0
      if(gi_pending .and. gi_fresh) call gi_check(skinarg,skiplist,adopt)
      gi_fresh=.false.
!     (if not, the call is made from the arrays of the CPU: it needs the particles in them, and the guesses kept)
      if(adopt.eq.0 .and. .not.gs_hp0) then
         call gpu_sph_bring
         call gs_hguess
      endif
      hnarg=max(1.d0,hnewton/2.d-6)
      hdarg=2.d-5
      if(hnewton.gt.0.d0) hdarg=1.d-2
      call gpu_sph_hnewton(hnarg,hdarg)
      if(.not.gs_dirset) call gpusph_dset
      do ntry=1,20
         call gpu_sph_rhoh(n,n_lower,n_upper,nmax,x,y,z,am,u,hp,divv,rho,bonet_omega,bonet_0mega,bonet_psi,bonet_wn,zeta,nn,first,&
              gs_flag,list,listcap,ltot,dt,hfloor,nnopt,nselfgravity,skinarg,skiplist,workfn,ierr)
         gi_pending=.false.
         gw_fsend=.false.
         if(ierr.ne.5) exit
!        ngpusphprec=2: the lists did not fit on the device, and now there is more room for them (more_room in sph_gpu.cu).  The call again, from the guesses of h and with the arrays of
!        the CPU; the work of the CPUs has been done
         call gi_shere
         if(gs_hp0) then
            hp(n_lower:n_upper)=hp0(1:nown)
         else
            call gs_hguess
         endif
         workfn=c_null_funptr
      enddo
      if(ierr.ne.0) then
         call gi_shere
         if(ierr.eq.2) then
            call gpusph_say(what,8,1)
         else
            call gpusph_fail(7)
            call gpusph_say(what,7,1)
         endif
         ltot=0
!        (the results may have been put in the arrays before the lists were found not to fit)
         if(gs_hp0) hp(n_lower:n_upper)=hp0(1:nown)
         return
      endif
      call gpusph_say(what,0,1)
!     the particles the GPU did not do, counted and listed by the threads, each over a fixed share of the particles (the list is in
!     increasing order whatever the number of threads)
      if(allocated(gs_list)) then
         if(size(gs_list).lt.nown) deallocate(gs_list)
      endif
      if(.not.allocated(gs_list)) allocate(gs_list(nown))
!     (the library may have them already)
      call gpu_sph_left(nflag,gs_list)
      if(nflag.lt.0) then
      allocate(tcnt(0:max(max_threads_gs(),1)))
      nflag=0
!$omp parallel default(shared) private(nthl,tid,tlo,thi,c,k,io)
      nthl=1
      tid=0
!$    nthl=omp_get_num_threads()
!$    tid=omp_get_thread_num()
      tlo=int((int(nown,8)*tid)/nthl)+1
      thi=int((int(nown,8)*(tid+1))/nthl)
      c=0
      do io=tlo,thi
         if(gs_flag(io).ne.0) c=c+1
      enddo
      tcnt(tid)=c
!$omp barrier
!$omp single
      nflag=0
      do k=0,nthl-1
         c=tcnt(k)
         tcnt(k)=nflag
         nflag=nflag+c
      enddo
!$omp end single
      c=tcnt(tid)
      do io=tlo,thi
         if(gs_flag(io).ne.0) then
            c=c+1
            gs_list(c)=io
         endif
      enddo
!$omp end parallel
      deallocate(tcnt)
      endif
      gs_nlist=nflag
      done=.true.
      gs_lhere=skiplist.eq.0
!     (with particles the CPU solves, the devices hold the data too when there are several: the library says so, and the forces
!     take what the CPU made of those particles to the devices; otherwise the forces read the arrays of the CPU)
      gs_fresh=.true.
      if(iand(ngpusphcheck,1).ne.0) then
!        keep what the GPU made and put back what the CPU starts from
         if(allocated(ck_hp)) deallocate(ck_hp,ck_rho,ck_om,ck_om0,ck_psi,ck_wn,ck_nn,ck_first,ck_list)
         allocate(ck_hp(nown),ck_rho(nown),ck_om(nown),ck_om0(nown),ck_psi(nown),ck_wn(nown),ck_nn(nown),ck_first(nown))
         allocate(ck_list(max(ltot,1)))
         do io=1,nown
            i=n_lower+io-1
            ck_hp(io)=hp(i)
            ck_rho(io)=rho(i)
            ck_om(io)=bonet_omega(i)
            ck_om0(io)=bonet_0mega(i)
            ck_psi(io)=bonet_psi(i)
            ck_wn(io)=bonet_wn(i)
            ck_nn(io)=nn(i)
            ck_first(io)=first(i)
         enddo
         ck_list(1:ltot)=list(1:ltot)
         ck_ltot=ltot
         hp(n_lower:n_upper)=hp0(1:nown)
         done=.false.
         checking=.true.
         gs_fresh=.false.
         ltot=0
      endif
      end subroutine gpusph_rhoh

!     the lists of the neighbours of this step, with what else was made with them, in the arrays of the CPU, if they have stayed on the GPU
      subroutine gpusph_lists
      include 'starsmasher.h'
      include 'mpif.h'
      integer ierr
      if(gs_lhere) return
      call gpu_sph_getlists(list,ierr)
      if(ierr.ne.0) then
         write(6,*) 'gpusph: the neighbour lists are not on the GPU either after an error of CUDA in the forces:'
         write(6,*) '   the run stops.  Start it again in the same directory: it goes on from the last checkpoint'
         call flush(6)
         call mpi_abort(mpi_comm_world,1,ierr)
      endif
      gs_lhere=.true.
      end subroutine gpusph_lists

!     the guesses of h of this rank's particles, kept
      subroutine gs_hguess
      include 'starsmasher.h'
      integer io
!$omp parallel do simd schedule(static)
      do io=1,n_upper-n_lower+1
         hp0(io)=hp(n_lower+io-1)
      enddo
      gs_hp0=.true.
      end subroutine gs_hguess

!     once: the arrays that the GPU may write itself, when what it needs for that is so for the whole run (one rank, shared steps, the forces from the lists on the GPU
!     and the gravity of the tree on the GPU)
      subroutine gpusph_dset
      include 'starsmasher.h'
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      gs_dirset=.true.
      if(nprocs.ne.1 .or. nblock.ne.0 .or. ngr.eq.0 .or. ngravtree.ne.2 .or. nusegpus.ne.1) return
      if(gpusph_skiplist().ne.1) return
      call gpu_sph_direct_arrays(nmax,vxdot,vydot,vzdot,gx,gy,gz,grpot,udot,uijmax,divv,por2,tempcache,x,y,z,vx,vy,vz,u,&
           vxo,vyo,vzo,uo)
      end subroutine gpusph_dset

!     the accelerations of this step that the GPU has made (gs_direct): waits for them, or leaves them there if nobody reads them (gi_state).  If the visit of the gravity had to be done again they are
!     not the right ones: the sums of the pairs (mvx..mgz) and the gravity come to the CPU as without this, and gs_direct is cleared
      subroutine gpusph_dend(mvx,mvy,mvz,mgx,mgy,mgz)
      use gravrate_mod, only: gr_pred,gr_instep,gr_keep,gr_note
      include 'starsmasher.h'
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*)
      logical again,pred
!     (ngravevery>1: with a predicted gravity there is no visit)
      pred=gr_pred .and. gr_instep
      again=.false.
      if(.not.pred) call gt_visit_end(again)
      if(again) then
         call gpu_sph_direct_undo(n,mvx,mvy,mvz,mgx,mgy,mgz)
         call gt_visit_take(gx,gy,gz,grpot)
         call gr_keep(ntot,1,ntot,t,gx,gy,gz,grpot)
         gs_direct=.false.
      else
         if(.not.pred) call gr_note(ntot,t)
         call gi_state
         if(.not.gi_sdev) call gpu_sph_direct_wait(1)
      endif
      end subroutine gpusph_dend

!     the forces and the gravity of a step are done: may the CPU leave the corrector of this step and the predictor of the next to the device (gi_sdev)?  tstep will take gi_dtall, or dtforce
      subroutine gi_state
      use enout_early_mod, only: eo_ready
      use tie_mod, only: tie_dev,tie_devdt
      use few_mod, only: few_ddev,few_ddt
      include 'starsmasher.h'
      integer ok
      logical due
      gi_sdev=.false.
      gi_file=.false.
      call gi_enout
      if(.not.gi_limok .or. gi_dbg .or. .not.eo_ready) return
      gi_sdt=gi_dtall
      if(dtforce.gt.0.d0) gi_sdt=dtforce
!     (ntie>0: tie_end will give dt the step without the light particles, which the device has found)
      if(tie_dev) gi_sdt=tie_devdt
!     (nfew: the long step that the device goes on with)
      if(few_ddev) gi_sdt=few_ddt
      if(gi_cpu(t+0.5d0*gi_sdt)) return
      gi_fdt=merge(gi_dtall,gi_sdt,few_ddev)
      gi_ft=t+0.5d0*gi_fdt
      due=gi_due(gi_ft)
      if(due) then
         if(.not.gi_fnear) return
         call gpu_sph_file_ok(n,gi_fdt,ok)
         if(ok.eq.0) return
      endif
      call gpu_sph_state(n,gi_sdt,ok)
      gi_sdev=ok.eq.1
      gi_file=due .and. gi_sdev
      if(gi_file) call gpu_sph_file(n)
      end subroutine gi_state

!     before the forces of a step: may a snapshot be due at its end, and can the device give what it holds?  keep: the results of the step may stay on the device.  (The next step is not expected to be longer
!     than twice the last one.  With the settings of the second line a snapshot is more than a file, see duout in output.f)
      subroutine gi_askfile(keep)
      include 'starsmasher.h'
      logical keep
      integer ok
      real*8 tw
      logical autotf,autojump
      common/autotfblock/autotf,autojump
      gi_fcan=keep .and. dtout.ne.0.d0
      if(autotf .or. autojump .or. (nrelax.eq.1 .and. mod(nout,10).eq.0)) gi_fcan=.false.
      tw=-1.d300
      if(dtout.gt.0.d0) tw=dble(nout)*dtout
      ok=0
      gi_fnear=.false.
      if(gi_fcan) gi_fnear=gi_due(t+2.d0*dth)
      call gpu_sph_int_file(merge(merge(1,2,nhdf5.eq.3),0,gi_fnear),t,tw,ok)
      gi_fcan=gi_fcan .and. ok.ge.1
      gi_fnear=gi_fcan .and. ok.eq.2
      end subroutine gi_askfile

!     may the particles of the next step stay on the device (see gs_hp0 above)?  Asked before the forces of each step.  What it needs besides (one device, the direct results, no particle solved by the
!     CPUs, no point particle) the library finds itself, step by step
      logical function gi_keep()
      include 'starsmasher.h'
      gi_keep=.false.
      if(.not.gw_enout .or. .not.gw_dlate .or. gi_dbg .or. ngpusphcheck.ne.0) return
      if(ngpusphprec.lt.1 .or. ngravdevtree.ne.1 .or. ngravtree.ne.2 .or. ngravoverlap.ne.1) return
      if(neos.ne.1 .or. nintvar.ne.2 .or. nrelax.gt.1 .or. nprocs.ne.1 .or. nblock.ne.0) return
      gi_keep=.true.
      end function gi_keep

!     The sums of enout made by the device (k_enout in sph_gpu.cu), if it has made them: what enout_early leaves, and the potential energy.  A run with point particles or with something that is not a
!     number leaves them to the CPU, which has more to say about those
      subroutine gi_enout
      use enout_early_mod
      include 'starsmasher.h'
!     v: 18 sums, the 16 minima (a maximum is the opposite of a minimum), the particles that have them, the positions of the last 8 of these
      real*8 v(18+2*16+24)
      integer ok,k,l
      integer, save :: chk=-1
      character(len=8) ev
      integer, parameter :: m0=18,i0=34,p0=50
      integer, parameter :: ip(8)=(/1,2,7,8,3,4,5,6/)
      call gpu_sph_enout(v,ok)
      if(ok.eq.0) return
      if(v(17).ne.0.d0 .or. v(18).ne.0.d0) return
      do k=1,m0
         if(v(k).ne.v(k)) return
      enddo
      eo_npoint=0
      eo_xmin=v(m0+1)
      eo_ymin=v(m0+2)
      eo_zmin=v(m0+3)
      eo_xmax=-v(m0+4)
      eo_ymax=-v(m0+5)
      eo_zmax=-v(m0+6)
      eo_vcm=sqrt((v(5)/v(1))**2+(v(6)/v(1))**2+(v(7)/v(1))**2)
      eo_ajtot=sqrt(v(8)**2+v(9)**2+v(10)**2)
      eo_nnemin=nint((/v(m0+7),v(i0+7)/))
      eo_nnemax=nint((/-v(m0+8),v(i0+8)/))
      eo_rhomin=(/v(m0+9),v(i0+9)/)
      eo_rhomax=(/-v(m0+10),v(i0+10)/)
      eo_umin=(/v(m0+11),v(i0+11)/)
      eo_umax=(/-v(m0+12),v(i0+12)/)
      eo_hpmin=(/v(m0+13),v(i0+13)/)
      eo_hpmax=(/-v(m0+14),v(i0+14)/)
      eo_pmin=(/v(m0+15),v(i0+15)/)
      eo_pmax=(/-v(m0+16),v(i0+16)/)
      eo_nneavr=v(11)
      eo_nnesig=v(12)
      eo_eint=v(13)
      eo_stot=v(14)
      eo_ekin=v(15)
      eo_epot=v(16)
!     (enout wants them in the order rho, p, u, h, each the smallest and the largest)
      do k=1,8
         eo_px(:,k)=v(p0+3*ip(k)-2:p0+3*ip(k))
      enddo
      if(chk.lt.0) then
         call get_environment_variable('SPHGPU_KEEPCHECK',ev,l)
         chk=0
         if(l.gt.0) read(ev,*) chk
      endif
      if(chk.eq.2) call gi_enchk
      eo_dev=.true.
      eo_ready=.true.
      end subroutine gi_enout

!     SPHGPU_KEEPCHECK=2, a test: the CPU makes the sums of this step too.  The extremes, the particles that have them, where these are and the sums of the numbers of neighbours must be the same, the
!     other sums within the rounding (the entropy of a particle is made in single precision by the device); the largest difference so far is written in log0.sph
      subroutine gi_enchk
      use enout_early_mod
      include 'starsmasher.h'
      real*8 a(58),b(58),d,ep
      real*8, save :: dmax(6)=0.d0
      real*8, parameter :: tol(6)=(/1.d-10,1.d-10,1.d-10,1.d-7,1.d-10,1.d-10/)
      integer, save :: ncall=0
      integer i,k
      call gi_enpack(a)
      call gpu_sph_bring
      call gpu_sph_direct_wait(2)
      call enout_early
      ep=0.d0
      do i=1,n
         ep=ep+am(i)*grpot(i)
      enddo
      eo_epot=ep
      call gi_enpack(b)
      ncall=ncall+1
      do k=1,58
         if(k.le.6) then
            d=abs(a(k)-b(k))/max(abs(b(k)),1.d-300)
!           (the angular momentum of a star at rest and the velocity of the centre of mass are what is left of much larger numbers)
            if(k.ge.5) d=abs(a(k)-b(k))/max(abs(b(k)),1.d0)
            dmax(k)=max(dmax(k),d)
         endif
         if((k.gt.6 .and. a(k).ne.b(k)) .or. (k.le.6 .and. .not.dmax(min(k,6)).lt.tol(min(k,6)))) then
            write(6,*) 'gi_enout (SPHGPU_KEEPCHECK): the sums of the device and of the CPU differ, number ',k,a(k),b(k),' step ',nit
            stop 'SPHGPU_KEEPCHECK: the sums of enout'
         endif
      enddo
      if(mod(ncall,100).eq.1) write(69,'(a,i0,a,6(1x,1pe8.1))') 'SPHGPU_KEEPCHECK: ',ncall,&
           ' steps, differences of W, U, T, S, J and of the velocity of the centre:',dmax
      end subroutine gi_enchk

!     what enout reads, one after the other
      subroutine gi_enpack(a)
      use enout_early_mod
      real*8 a(58)
      a(1:6)=(/eo_epot,eo_eint,eo_ekin,eo_stot,eo_ajtot,eo_vcm/)
      a(7:14)=(/eo_xmin,eo_ymin,eo_zmin,eo_xmax,eo_ymax,eo_zmax,eo_nneavr,eo_nnesig/)
      a(15:30)=(/eo_rhomin,eo_rhomax,eo_umin,eo_umax,eo_hpmin,eo_hpmax,eo_pmin,eo_pmax/)
      a(31:54)=reshape(eo_px,(/24/))
      a(55:58)=(/eo_nnemin,eo_nnemax/)
      end subroutine gi_enpack

!     true if something reads or changes the particles between the forces of this step, which ends at the time tend, and the smoothing lengths of the next, besides the corrector and the predictor: a
!     checkpoint or a snapshot (checkpt and output, output.f), the end of the run, eatem or jumpahead (main.f), a binary that is relaxed (cmadj), the end of a relaxation in a frame that rotates (main.f), the
!     change of the variable that is integrated (advance)
      logical function gi_wanted(tend)
      real*8 tend
      gi_wanted=gi_cpu(tend) .or. gi_due(tend)
      end function gi_wanted
!     a snapshot, as output finds it
      logical function gi_due(tend)
      include 'starsmasher.h'
      real*8 tend
      gi_due=.false.
      if(dtout.gt.0.d0) then
         gi_due=tend.ge.dble(nout)*dtout
      else if(dtout.lt.0.d0) then
         gi_due=nit.ge.nout*int(abs(dtout))
      endif
      end function gi_due
!     all the rest: the CPU has to end this step
      logical function gi_cpu(tend)
      include 'starsmasher.h'
      real*8 tend
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,reentryfactor
      gi_cpu=.true.
      if(mod(nit,nitch).eq.0 .or. tend.ge.tf) return
      if(reat.ge.0.d0 .or. tend.gt.abs(tjumpahead) .or. nrelax.ge.2 .or. iswitchtou.ne.0) return
      if(omeg.ne.0.d0 .and. .not.gonedynamic) return
      gi_cpu=.false.
      end function gi_cpu

!     the CPU needs all of the state now
      subroutine gi_shere
      if(gi_sdev) call gpu_sph_state_wait(2)
      call gi_vsync
      end subroutine gi_shere

!     nvpred=2 or 3: the accelerations of the last predictors, if only the device has them: a step whose predictor the device has made is to be finished by the CPU
      subroutine gi_vsync
      use velpred_mod, only: vpax,vpay,vpaz,vqax,vqay,vqaz
      include 'starsmasher.h'
      if(gi_vold) call gpu_sph_vpget(n,nit,vpax,vpay,vpaz,vqax,vqay,vqaz)
      gi_vold=.false.
      end subroutine gi_vsync

!     1 if the lists stay on the GPU (the forces read them there): shared steps, no check against the CPU, the forces can be done on the GPU in this run (the same
!     reasons as in gpusph_forces), and the CPU does not need them (tstep calls vdotsm when cn2 or cn4 is finite, see needvdotsm, which sums over list())
      integer function gpusph_skiplist()
      include 'starsmasher.h'
      integer why2
      logical needvdotsm
      external needvdotsm
      gpusph_skiplist=0
      if(iand(ngpusph,4).ne.0 .and. iand(ngpusph,2).ne.0 .and. ngpusphcheck.eq.0 .and. nblock.eq.0 .and. .not.needvdotsm()) then
         call gpusph_usable(why2,2)
         if(why2.eq.0) gpusph_skiplist=1
      endif
      end function gpusph_skiplist

!***********************************************************************
!     The integration on the device (see gi_pending above).
!***********************************************************************
!     the sum of the check for particle i (from 1) and its 14 words, as sph_gpu.cu makes it (ihash there): q starts at i*K1, takes each word as q=(rotl(q,27) xor word)*M1,
!     and ends as (q xor q>>32)*M2.  The arithmetic wraps modulo 2**64.
      integer(8) function gi_hash14(i,w)
      integer i
      real*8 w(14)
      integer(8) q
      integer k
      integer(8), parameter :: m1=-7046029254386353131_8, m2=-4417276706812531889_8, k1=-2960836687051489901_8
      q=int(i,8)*k1
      do k=1,14
         q=ieor(ishftc(q,27),transfer(w(k),0_8))*m1
      enddo
      q=ieor(q,ishft(q,-32))*m2
      gi_hash14=q
      end function gi_hash14

!     once: does the library have it, is it wanted, and does this compiler make the same sum as the device (a test with made-up numbers)
      subroutine gi_setup
      include 'starsmasher.h'
      integer fl,k,nd
      real*8 w(14)
      integer(8) hc
      if(gi_set) return
      gi_set=.true.
      gi_on=.false.
      if(gs_state.ne.1) return
      call gpu_sph_int_flags(fl)
      gi_dbg=iand(fl,2).ne.0
      if(iand(fl,1).eq.0) return
      call gpu_sph_ndev(nd)
      if(nd.ne.1) return
      do k=1,14
         w(k)=sin(1.d0+0.37d0*dble(k))*10.d0**(k-7)
      enddo
      w(5)=-0.d0
      call gpu_sph_int_hash14(77,w,hc)
      if(hc.ne.gi_hash14(77,w)) then
         if(myrank.eq.0) then
            write(69,*) 'ngpusph: the integration on the device is off: the sum of its check is not the same in this build'
            call flush(69)
         endif
         return
      endif
      gi_on=.true.
      end subroutine gi_setup

!     true if the device can go on by itself after this step: one rank and one device, the forces on the GPU, shared steps, the integration of advance as the device makes it (u, no
!     relaxation but the plain drag of nrelax=1, no cooling, no periodic box, no point particles with a softening length of their own), and the gravity either off or the tree on the GPU with every particle done
!     by this rank (uvdots then adds the accelerations in one pass)
      logical function gi_allowed()
      include 'starsmasher.h'
      integer w1,w2
      gi_allowed=.false.
      if(.not.gi_on) return
      if(nprocs.ne.1 .or. nblock.ne.0 .or. nrelax.gt.1 .or. ncooling.ne.0 .or. nintvar.ne.2) return
!     (trelax: 0 until the first relax has derived it, below 0 a drag time that depends on the density, which is not made on the device)
      if(nrelax.eq.1 .and. .not.trelax.gt.0.d0) return
      if(periodic .or. dynhco.ne.0 .or. hcolim .or. nav.eq.4) return
      if(iand(ngpusph,3).ne.3 .or. ngpusphcheck.ne.0 .or. dt.le.0.d0) return
      if(n_lower.ne.1 .or. n_upper.ne.n) return
      if(ngr.ne.0) then
         if(ngravtree.ne.2 .or. nusegpus.ne.1 .or. ngrav_lower.ne.1 .or. ngrav_upper.ne.n) return
      endif
      call gpusph_usable(w1,1)
      call gpusph_usable(w2,2)
      if(w1.ne.0 .or. w2.ne.0) return
      gi_allowed=.true.
      end function gi_allowed

!     the end of a step (after tstep): the device is told dt and goes on
      subroutine gi_go
      use gravrate_mod, only: gr_pred,gr_nev,gr_line,gr_a1,gr_a2,gr_w,gr_give
      use tie_mod, only: tie_n
      use few_mod, only: few_dcpu
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      integer status,skiplist,ngrav,gok
      real*8 skinarg,dthnew
      gi_pending=.false.
      if(gi_sdev .and. dt.ne.gi_sdt) then
         write(6,*) 'gi_go: the step is not the one that the device went on with:',dt,gi_sdt
         stop 'gi_go: the step is not the one that the device went on with'
      endif
      if(.not.gi_set) call gi_setup
      if(.not.gi_allowed()) return
      gi_ncall=gi_ncall+1
      skinarg=0.d0
      if(iand(ngpusph,4).ne.0) skinarg=ngpusphskin
      skiplist=gpusph_skiplist()
      ngrav=0
      if(ngr.ne.0 .and. gr_pred) then
         ngrav=2
      else if(ngr.ne.0) then
         call gt_int_ok(n,gok)
         if(gok.eq.0) then
            gi_nrefused=gi_nrefused+1
            return
         endif
         ngrav=1
      endif
      dthnew=0.5d0*dt
      if(ngrav.ne.0 .and. ngravevery.gt.1) call gr_give(n,2-ngrav)
      call gpu_sph_int_grav(ngravevery,gr_nev,merge(1,0,gr_line),gr_a1,gr_a2,gr_w)
      call gpu_sph_int_drag(nrelax,omega_spin,trelax)
      call gpu_sph_int_bal(ngravbal)
      call gpu_sph_int_heat(merge(2,nheatbal,nheatbal.eq.1 .and. nrelax.eq.1 .and. t.lt.treloff))
      call gi_vpred
      call gpu_sph_int_go(n,n_lower,n_upper,dt,dth,dthnew,skinarg,skiplist,hfloor,nnopt,nselfgravity,ngrav,vxo,vyo,vzo,uo,&
           vxdot,vydot,vzdot,udot,uijmax,divv,merge(-1,tie_n,few_dcpu),status)
      gi_pending=status.eq.0
      end subroutine gi_go

!     nvpred=2 or 3: the predictor that the device makes needs the accelerations that the last two here were made with (velpred.f90)
      subroutine gi_vpred
      use velpred_mod, only: vp_on,vp_n,vp_dt2,vpax,vpay,vpaz,vqax,vqay,vqaz
      include 'starsmasher.h'
      real*8 none(1)
      if(vp_on .and. allocated(vpax)) then
         call gpu_sph_int_vpred(nvpred,vp_n,vp_dt2,vpax,vpay,vpaz,vqax,vqay,vqaz,nit)
      else
         none(1)=0.d0
         call gpu_sph_int_vpred(1,0,0.d0,none,none,none,none,none,none,nit)
      endif
      end subroutine gi_vpred

!     at the smoothing lengths: decides, with the sums, what to do with what the device made in advance (if the particles of the CPU are the ones of the device, gi_sdev, there is nothing to compare)
!     adopt=1: the call that follows collects it; 0: it has been dropped
      subroutine gi_check(skinarg,skiplist,adopt)
      include 'starsmasher.h'
      real*8 skinarg
      integer skiplist
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      double precision divv(nmax)
      common/commdivv/divv
      integer adopt,trust
      trust=0
      if(gi_sdev) trust=1
      call gpu_sph_int_check(n,n_lower,n_upper,dt,skinarg,skiplist,hfloor,nnopt,nselfgravity,gi_hash,x,y,z,vx,vy,vz,u,vxo,vyo,vzo,&
           uo,hp,divv,am,trust,adopt)
      if(adopt.eq.0) call gi_shere
      end subroutine gi_check

!     Before the forces of a step: what the device needs to go on by itself from them, and whether it may do it in the middle of the step, with dt made of the candidates it sends (the
!     accelerations and the gravity are on the device as soon as the forces and the visit are done: much before they are on the CPU).  That is not so when tstep would smooth the
!     accelerations over the lists (vdotsm: cn2 or cn4 finite), ramp the step up at the start (nstartramp=1; a restart has it negative and never ramps), or when the visit of the gravity has not been queued yet.
      subroutine gi_arm
      use gravrate_mod, only: gr_pred,gr_instep,gr_nev,gr_line,gr_a1,gr_a2,gr_w,gr_give
      use tie_mod, only: tie_dev
      use few_mod, only: few_most,few_card,few_cour,few_ddev,few_dold
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      integer armed,ngrav,skiplist,gok,ikeep
      real*8 skinarg,cn(4)
      type(c_funptr), save :: cbf,cbt,cbw
      logical needvdotsm
      external needvdotsm
      gi_limok=.false.
      armed=0
      ngrav=0
      skiplist=0
      skinarg=0.d0
      cn=0.d0
      if(.not.gi_set) call gi_setup
      if(gi_on) then
         if(.not.gi_allowed()) then
            gi_narm(1)=gi_narm(1)+1
         else if(needvdotsm()) then
            gi_narm(2)=gi_narm(2)+1
         else if(nstartramp.eq.1) then
            gi_narm(3)=gi_narm(3)+1
         else
            armed=1
         endif
      endif
      if(armed.eq.1 .and. ngr.ne.0 .and. gr_pred .and. gr_instep) then
         ngrav=2
      else if(armed.eq.1 .and. ngr.ne.0) then
         call gt_int_early_ok(n,gok)
!        (gw_gravl: the visit is about to be queued; gpusph_fgrav looks at it then)
         if(gw_gravl) gok=1
         if(gok.eq.0) then
            armed=0
            gi_narm(4)=gi_narm(4)+1
         else
            ngrav=1
         endif
      endif
      if(armed.eq.1) gi_narm(0)=gi_narm(0)+1
      if(armed.eq.1) then
         if(iand(ngpusph,4).ne.0) skinarg=ngpusphskin
         skiplist=gpusph_skiplist()
         cn(1)=cn1
         cn(2)=cn2
         cn(3)=cn3
         cn(4)=cn4
         cbf=c_funloc(gi_dtcand_cb)
      endif
!     (ngravevery>1: the number that the gravity of this step will have when it is kept, or that of the last one kept if this step takes the predicted gravity)
      if(armed.eq.1 .and. ngrav.ne.0 .and. ngravevery.gt.1) call gr_give(n,0)
      call gpu_sph_int_grav(ngravevery,gr_nev+merge(0,1,gr_pred .and. gr_instep),merge(1,0,gr_line),gr_a1,gr_a2,gr_w)
      call gpu_sph_int_drag(nrelax,omega_spin,trelax)
      call gpu_sph_int_bal(ngravbal)
      call gpu_sph_int_heat(merge(2,nheatbal,nheatbal.eq.1 .and. nrelax.eq.1 .and. t.lt.treloff))
      call gi_vpred
      ikeep=0
      if(armed.eq.1 .and. ngrav.ge.1) then
         if(gi_keep()) ikeep=1
      endif
      call gpu_sph_keep(ikeep)
      call gi_askfile(ikeep.eq.1)
!     (ntie>0: the device finds the light particles that go with their neighbours, tie.f90)
      tie_dev=.false.
      cbt=c_funloc(gi_tie_cb)
      call gpu_sph_int_tie(merge(ntie,0,armed.eq.1 .and. .not.dtforce.gt.0.d0),tielight,cbt)
!     (nfew: the few particles with the shortest limits make steps of their own, fewstep.f90.  A run that starts from a checkpoint has nothing on the device in its first two steps, and makes them
!     without; so does the run that has written the checkpoint, see gi_few_cb)
      few_ddev=.false.
      cbw=c_funloc(gi_few_cb)
      call gpu_sph_int_few(merge(few_most,0,few_card .and. ikeep.eq.1),merge(1,0,few_dold),fewratio,few_cour,&
           merge(1,0,mod(nit,nitch).lt.3),cbw)
      call gpu_sph_int_arm(armed,n,n_lower,n_upper,dth,skinarg,skiplist,hfloor,nnopt,nselfgravity,ngrav,cn,dtforce,vxo,vyo,vzo,uo,&
           vxdot,vydot,vzdot,udot,uijmax,divv,cbf)
      end subroutine gi_arm

!     the exact dt from the candidates the device sends (m of them, 12 numbers each: h, the velocity, the acceleration, u, du/dt, uijmax and the particle): the smallest of their limits,
!     made by dtlimit as tstep makes them (the device made the smallest of the approximate values of all the particles and sent those within 1e-12 of it, so that the
!     exact smallest is among them), and dtforce if it is set.  ok=0 if a value is not a positive number below the 1e30 that tstep starts from.
      subroutine gi_dtcand_cb(gm,gc,gdt,gok) bind(C, name='gi_dtcand_cb')
      include 'starsmasher.h'
      integer(c_int) :: gm,gok
      real(c_double) :: gc(12,*),gdt
      real*8 bdt,dtivel,dtiacc,dtiu,dtiacc4,dtmin
      integer k
      gok=0
      dtmin=1.d30
      gi_lim=1.d30
      gi_ilim=0
      do k=1,gm
         call dtlimit(gc(1,k),gc(2,k),gc(3,k),gc(4,k),gc(10,k),gc(5,k),gc(6,k),gc(7,k),gc(8,k),gc(9,k),&
              dtivel,dtiacc,dtiu,dtiacc4,bdt)
         if(.not.(bdt.gt.0.d0 .and. bdt.lt.1.d30)) return
         dtmin=min(dtmin,bdt)
         call gi_least(1,dtivel,nint(gc(11,k)))
         call gi_least(2,dtiacc,nint(gc(11,k)))
         call gi_least(3,dtiu,nint(gc(11,k)))
         call gi_least(4,dtiacc4,nint(gc(11,k)))
      enddo
      gi_dtall=dtmin
      gi_limok=.true.
      if(dtforce.gt.0.d0) dtmin=dtforce
      gdt=dtmin
      gok=1
      end subroutine gi_dtcand_cb

!     ntie>0: the device goes on with the step gdt, and gn particles go with their neighbours in it (tie.f90)
      subroutine gi_tie_cb(gdt,gn) bind(C, name='gi_tie_cb')
      use tie_mod, only: tie_dev,tie_devdt,tie_devn
      real(c_double) :: gdt
      integer(c_int) :: gn
      tie_devdt=gdt
      tie_devn=gn
      tie_dev=.true.
      end subroutine gi_tie_cb

!     nfew: may the device go on with the long step gdt, in which gnf particles make short ones?  Not if the CPU is to have the particles at the end of this step.  (A snapshot does not matter if the device
!     can make it: if it is due before the long step ends it is made at the end of that one, see few_until in fewstep.f90)
      subroutine gi_few_cb(gdt,gnf,gyes) bind(C, name='gi_few_cb')
      use few_mod, only: few_gain,few_ddev,few_ddt,few_dnf
      include 'starsmasher.h'
      real*8, external :: few_until
      real(c_double) :: gdt
      integer(c_int) :: gnf,gyes
      real*8 dtl
      gyes=0
!     (not in the first steps after a checkpoint: a run that starts from it has nothing on the device yet, and is to give the same bits)
      if(mod(nit,nitch).lt.3) return
      dtl=min(gdt,few_until(gi_dtall,merge(gdt,0.d0,gi_fcan)))
      if(.not.dtl.gt.few_gain*gi_dtall) return
      if(gi_cpu(t+0.5d0*gi_dtall) .or. gi_cpu(t+0.5d0*dtl) .or. gi_dbg .or. .not.gi_limok) return
      if(gi_due(t+0.5d0*gi_dtall) .and. .not.gi_fnear) return
      if(gi_due(t+0.5d0*dtl) .and. .not.gi_fcan) return
      gdt=dtl
      few_ddt=dtl
      few_dnf=gnf
      few_ddev=.true.
      gyes=1
      end subroutine gi_few_cb

!     limit j of particle i: the smallest so far, and the first particle that has it (what the loop of tstep finds)
      subroutine gi_least(j,d,i)
      integer j,i
      real*8 d
      if(d.lt.gi_lim(j) .or. (d.eq.gi_lim(j) .and. i.lt.gi_ilim(j))) then
         gi_lim(j)=d
         gi_ilim(j)=i
      endif
      end subroutine gi_least

!     rho_and_h is done: if the device's call was not collected it is dropped
      subroutine gi_drop
      if(gi_pending) call gpu_sph_int_drop
      gi_pending=.false.
      gi_fresh=.false.
      end subroutine gi_drop

!     the particles that had more candidates than one thread of the device takes, to log0.sph at the end of the run
      subroutine gpusph_report
      include 'starsmasher.h'
      integer(8) s(3)
      if(gs_state.ne.1 .or. myrank.ne.0) return
      call gpu_sph_many_stats(s)
      write(69,'(a,i0,a,i0)') 'ngpusph: particles with more than 128 candidates: ',s(1),'; particles left to the CPUs: ',s(2)
      if(s(3).gt.0) write(69,'(a,i0)') 'ngpusph: those of them with thousands of candidates, solved by k_huge: ',s(3)
      call gpu_sph_order_stats(s)
      if(s(2).gt.0) write(69,'(a,i0,a,i0)') 'ngpusph: steps that put the particles in the order of the curve: ',s(1),&
           '; steps that kept the order of before (ngravrebuild): ',s(2)
      call flush(69)
      end subroutine gpusph_report

!     the counters, to log0.sph at the end of the run
      subroutine gi_report
      include 'starsmasher.h'
      integer(8) s(20),sd(5),sk(2),sf
      if(.not.gi_on .or. myrank.ne.0) return
      call gpu_sph_int_stats(s)
      write(69,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'integration on the device: steps asked ',gi_ncall,', started ',s(1),&
           ', collected ',s(2),', dropped because the sums differed ',s(3),', for other arguments ',s(4),', after an error ',s(5),&
           ', not started (no gravity data) ',gi_nrefused
      write(69,'(a,8(1x,i0))') 'integration on the device: not started, by reason (off, no device, no forces data, no room, &
           &no gravity data, rank, FECHECK, error):',s(6:13)
      write(69,'(a,5(1x,i0))') 'integration on the device: armed for the middle of the step, and not armed because (not &
           &allowed, vdotsm, ramp, no visit):',gi_narm(0:4)
      write(69,'(a,i0,a,i0,a,i0)') 'integration on the device: started from the candidates of dt in the middle of the step ',s(14),&
           ' times, dropped because tstep found another dt ',s(15),', not started from them ',s(16)
      write(69,'(a,i0,a,i0)') 'integration on the device: forces queued behind the smoothing lengths ',s(17),', used ',s(18)
      write(69,'(a,i0,a,i0)') 'integration on the device: went on with the dt made there ',s(19),&
           ' times, dt with other bits than the one of the CPU ',s(20)
      call gpu_sph_direct_stats(sd)
      write(69,'(a,i0,a,i0)') 'integration on the device: results put in the arrays of the CPU by the device in steps ',sd(1),&
           ', the accelerations made again by the CPU in ',sd(2)
      write(69,'(a,i0)') 'integration on the device: steps whose corrector and next predictor were left to the device ',sd(3)
      call gpu_sph_keep_stats(sk)
      if(sk(1).gt.0) write(69,'(a,i0,a,i0)') 'integration on the device: steps whose particles stayed there ',sk(1),&
           ', copied to the CPU after all in ',sk(2)
      call gpu_sph_file_stats(sf)
      if(sf.gt.0) write(69,'(a,i0)') 'integration on the device: snapshots made from what the device held ',sf
      if(sd(4).gt.0) write(69,'(a,i0,a,i0)') 'integration on the device: visits of the tree of the gravity queued behind the &
           &smoothing lengths ',sd(4),', used ',sd(5)
      call flush(69)
      end subroutine gi_report

!     the largest number of threads a parallel region can have
      integer function max_threads_gs()
      max_threads_gs=1
!$    max_threads_gs=omp_get_max_threads()
      end function max_threads_gs

!     true if the two numbers have the same bits
      logical function same8(a,b)
      real*8 a,b
      same8=transfer(a,0_8).eq.transfer(b,0_8)
      end function same8

!     ngpusphcheck: the result of the CPU (the arrays) against what the GPU made (ck_*, kept by gpusph_rhoh): the run stops at
!     the first particle, in the order of the index, that has a quantity with other bits, and says which
      subroutine gpusph_compare
      include 'starsmasher.h'
      include 'mpif.h'
      integer nown,io,i,k,ierr
      character(len=24) qty
      real*8 gval,cval
      logical bad
      nown=n_upper-n_lower+1
      do io=1,nown
         if(gs_flag(io).ne.0) cycle
         i=n_lower+io-1
         bad=.true.
         if(.not.same8(ck_hp(io),hp(i))) then
            qty='h'; gval=ck_hp(io); cval=hp(i)
         else if(.not.same8(ck_rho(io),rho(i))) then
            qty='rho'; gval=ck_rho(io); cval=rho(i)
         else if(.not.same8(ck_om(io),bonet_omega(i))) then
            qty='omega'; gval=ck_om(io); cval=bonet_omega(i)
         else if(.not.same8(ck_om0(io),bonet_0mega(i))) then
            qty='0mega'; gval=ck_om0(io); cval=bonet_0mega(i)
         else if(.not.same8(ck_psi(io),bonet_psi(i))) then
            qty='psi'; gval=ck_psi(io); cval=bonet_psi(i)
         else if(u(i).ne.0.d0 .and. .not.same8(ck_wn(io),bonet_wn(i))) then
            qty='wn'; gval=ck_wn(io); cval=bonet_wn(i)
         else if(ck_nn(io).ne.nn(i)) then
            qty='nn'; gval=dble(ck_nn(io)); cval=dble(nn(i))
         else
            bad=.false.
            do k=1,nn(i)
               if(ck_list(ck_first(io)+k).ne.list(first(i)+k)) then
                  bad=.true.
                  write(qty,'(a,i0)') 'list entry ',k
                  gval=dble(ck_list(ck_first(io)+k))
                  cval=dble(list(first(i)+k))
                  exit
               endif
            enddo
         endif
         if(bad) then
            write(6,*) 'ngpusphcheck: particle',i,' (rank',myrank,'): ',trim(qty),' differs between the GPU and the CPU'
            write(6,*) '   GPU',gval,'   CPU',cval
            write(6,*) '   x=',x(i),y(i),z(i),' u=',u(i),' h on entry=',hp0(io),'  nn GPU',ck_nn(io),' CPU',nn(i)
            if(myrank.eq.0) write(69,*) 'ngpusphcheck: particle',i,': ',trim(qty),' differs between the GPU and the CPU'
            call flush(6)
            call flush(69)
            call mpi_abort(mpi_comm_world,1,ierr)
            stop 'ngpusphcheck: the GPU and the CPU differ'
         endif
      enddo
      end subroutine gpusph_compare

!***********************************************************************
!     The pair sums of uvdots on the GPU (bit 2 of ngpusph): the terms of getderivs and uvchunk for the particles of the work of
!     the rank (nloop places: the own range, or wmine with block steps; only the particles that take part in the substep,
!     actblk or refblk, are done), in mvx..mgz (the sums of the rank, over all the particles it has terms for), udot, uijmax and
!     divv, as uvpairs leaves them.  done=.false. (nothing changed): the CPU does it.  With ngpusphcheck=2 the CPU does it too,
!     after the GPU, on the same data; the two are compared (one line in log0.sph) and the arrays hold the results of the CPU.
!***********************************************************************
      subroutine gpusph_forces(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz,done)
      use few_mod, only: few_dfrc
      include 'starsmasher.h'
      include 'mpif.h'
      integer nloop,ndir
      real*8 alpha1,beta1
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*)
      logical done
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      integer, allocatable, save :: gtp(:),gtiw(:)
      real*8, allocatable, save :: sv(:,:),sudot(:),suij(:),sdiv(:)
      integer why,ierr,nt,iw,i,k,ncontig,nlarge,blocks,relaxnoheat,udotother,listcap,useb
      real*8 sk,sc,sf
      logical allact
      type(c_funptr) :: workfn
      real*8 eosc(11)
      real*8, external :: rhofac
      integer eoson
      character(len=32) what
      what='the pair sums (forces)'
      done=.false.
      few_dfrc=.false.
      call gpusph_usable(why,2)
      if(why.ne.0) then
         call gpusph_pres
         call gpusph_say(what,why,2)
!        (ngpusphcheck=2: the ranks that are not using their GPU still take part in the comparison, see gpusph_cmpidle)
         if(gpusph_cmpidle(why)) then
            call gpusph_fidle(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
            done=.true.
         endif
         return
      endif
      if(nloop.le.0) then
         done=.true.
         if(gpusph_cmpidle(0)) call gpusph_fidle(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
         return
      endif
      blocks=0
      if(nblock.eq.1) blocks=1
      if(allocated(gtp)) then
         if(size(gtp).lt.nloop) deallocate(gtp,gtiw)
      endif
      if(.not.allocated(gtp)) allocate(gtp(max(nloop,1)),gtiw(max(nloop,1)))
!     every particle of the range takes part (shared steps): the targets are consecutive and nothing is listed
      ncontig=0
      nt=0
      if(.not.blkdist) then
         allact=.true.
!        (with shared steps every particle is active: init makes actblk true and refblk false, and only the block-step code changes them)
         if(nblock.ne.0) then
            do i=n_lower,n_upper
               if(.not.(actblk(i) .or. refblk(i))) then
                  allact=.false.
                  exit
               endif
            enddo
         endif
         if(allact) then
            ncontig=1
            nt=nloop
            gtp(1)=n_lower
            gtiw(1)=1
         endif
      endif
      if(ncontig.eq.0) then
         do iw=1,nloop
            if(blkdist) then
               i=wmine(iw)
            else
               i=n_lower+iw-1
            endif
            if(actblk(i) .or. refblk(i)) then
               nt=nt+1
               gtp(nt)=i
               gtiw(nt)=iw
            endif
         enddo
      endif
      relaxnoheat=0
      if(nrelax.eq.1 .and. t.lt.treloff) relaxnoheat=1
      udotother=0
      if(nrelax.eq.0 .or. t.ge.treloff) udotother=1
      listcap=nnmax*nmax
!     the devices hold the data of the smoothing-length kernel of this step (shared steps, every particle done on the GPU)
      useb=0
      if(gs_fresh .and. ncontig.eq.1 .and. blocks.eq.0) useb=1
      gs_fresh=.false.
      workfn=c_null_funptr
      gw_late=gw_pres
      if(gw_enout .or. gw_pres) workfn=c_funloc(gpusph_fwork)
      eosc(1)=gravconst
      eosc(2)=munit
      eosc(3)=runit
      eosc(4)=runit**3.d0
      eosc(5)=qconst
      eosc(6)=boltz
      eosc(7)=arad
      eosc(8)=punit
      call eos_quick_const(eosc(9))
      eoson=0
      if(gw_pres) eoson=1
      if(gw_gravl) eoson=2
      call gpu_sph_eos(eoson,meanmolecular,eosc,c_funloc(gpusph_pres),&
           c_funloc(gpusph_eosfew),c_funloc(gpusph_eosget),c_funloc(gpusph_fgrav),c_funloc(gpusph_fafter))
      if(nt.gt.0) then
!        (the device may go on by itself from the forces: the integration of the step, with the candidates of dt, see gi_arm)
         call gi_arm
         ndir=0
         if(gs_dirask) ndir=1
         call gpu_sph_direct_ask(ndir)
         call steepcon(sk,sc,sf)
         call gpu_sph_steep(sk,sc,sf)
         call gpu_sph_forces(n,nmax,nt,nloop,ncontig,gtp,gtiw,x,y,z,vx,vy,vz,am,u,hp,rho,por2,bonet_omega,bonet_0mega,bonet_psi,&
              nn,first,list,listcap,actblk,blocks,alpha1,beta1,hfloor,gam,nav,nintvar,relaxnoheat,udotother,ngr,useb,ngpusphprec,&
              mvx,mvy,mvz,mgx,mgy,mgz,udot,uijmax,divv,nlarge,workfn,ierr)
         call gpusph_pres
         gw_late=.false.
         call gpu_sph_direct_now(ndir)
         gs_direct=ierr.eq.0 .and. ndir.eq.1
         if(ierr.ne.0) then
            call gpusph_fail(7)
            call gpusph_say(what,7,2)
!           (the lists may have stayed on the GPU: the CPU forces need them)
            call gpusph_lists
            if(gpusph_cmpidle(7)) then
               call gpusph_fidle(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
               done=.true.
            endif
            return
         endif
      else
         nlarge=0
      endif
      call gpusph_say(what,0,2)
      done=.true.
      few_dfrc=iand(ngpusphcheck,2).eq.0
!     the terms the viscosity gave a huge value (uvchunk writes one line for each and stops a run with a tiny time step)
      if(nlarge.gt.0) then
         write(69,*)'c warning large udbij: ',nlarge,' terms'
         if(dt.lt.1d-17) then
            write(69,*)'unreasonably small dt. abort run.'
            call flush(69)
            call mpi_abort(mpi_comm_world,1,ierr)
         endif
      endif
!     the factor of the variable that is integrated (uvchunk): nintvar=1 here (nintvar=3 is done on the CPU)
      if(nintvar.eq.1) then
!$omp parallel do schedule(static) private(k,i)
         do k=1,nt
            if(ncontig.eq.1) then
               i=n_lower+k-1
            else
               i=gtp(k)
            endif
            if(u(i).ne.0.d0) udot(i)=udot(i)*0.5d0*(gam-1.d0)*rhofac(rho(i),gam)
         enddo
      endif
      if(iand(ngpusphcheck,2).eq.0) return
!     ngpusphcheck=2: keep the GPU's results, let the CPU make its own and compare
      if(allocated(sv)) then
         if(size(sv,2).lt.n) deallocate(sv,sudot,suij,sdiv)
      endif
      if(.not.allocated(sv)) allocate(sv(6,n),sudot(n),suij(n),sdiv(n))
      do i=1,n
         sv(1,i)=mvx(i)
         sv(2,i)=mvy(i)
         sv(3,i)=mvz(i)
         sv(4,i)=mgx(i)
         sv(5,i)=mgy(i)
         sv(6,i)=mgz(i)
         sudot(i)=udot(i)
         suij(i)=uijmax(i)
         sdiv(i)=divv(i)
      enddo
      do i=1,n
         mvx(i)=0.d0
         mvy(i)=0.d0
         mvz(i)=0.d0
         mgx(i)=0.d0
         mgy(i)=0.d0
         mgz(i)=0.d0
         udot(i)=0.d0
         if(actblk(i)) uijmax(i)=0.d0
      enddo
      call uvpairs(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
      call gpusph_fcompare(mvx,mvy,mvz,mgx,mgy,mgz,sv,sudot,suij,sdiv)
      end subroutine gpusph_forces

!     ngpusphcheck=2 compares the sums of all the ranks (gpusph_fcompare: collective calls), so every rank has to go through it
!     in a step in which one does, also a rank that is not using its GPU: it has none of its own (more ranks than GPUs, reason
!     6), CUDA failed on it (7), or it has no particles to do.  The reasons that every rank has (the build, a periodic box,
!     dynhco, nav=4, nintvar=3: the GPU makes no forces anywhere) leave nobody comparing.
      logical function gpusph_cmpidle(why)
      include 'starsmasher.h'
      integer why
      gpusph_cmpidle=.false.
      if(iand(ngpusphcheck,2).eq.0 .or. nprocs.le.1) return
      if(why.ne.0 .and. why.ne.6 .and. why.ne.7) return
      if(periodic .or. dynhco.ne.0 .or. hcolim .or. nav.eq.4 .or. nintvar.eq.3) return
      gpusph_cmpidle=.true.
      end function gpusph_cmpidle

!     What a rank that is not using its GPU gives to the comparison: the CPU does its pair sums (uvpairs, as the caller would
!     do) and they are taken for the sums of the GPU too, so that this rank adds the same to both sides.
      subroutine gpusph_fidle(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
      include 'starsmasher.h'
      integer nloop
      real*8 alpha1,beta1
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*)
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      real*8, allocatable :: sv(:,:),sudot(:),suij(:),sdiv(:)
      integer i
      if(nloop.gt.0) call uvpairs(nloop,alpha1,beta1,mvx,mvy,mvz,mgx,mgy,mgz)
      allocate(sv(6,n),sudot(n),suij(n),sdiv(n))
      do i=1,n
         sv(1,i)=mvx(i)
         sv(2,i)=mvy(i)
         sv(3,i)=mvz(i)
         sv(4,i)=mgx(i)
         sv(5,i)=mgy(i)
         sv(6,i)=mgz(i)
         sudot(i)=udot(i)
         suij(i)=uijmax(i)
         sdiv(i)=divv(i)
      enddo
      call gpusph_fcompare(mvx,mvy,mvz,mgx,mgy,mgz,sv,sudot,suij,sdiv)
      deallocate(sv,sudot,suij,sdiv)
      end subroutine gpusph_fidle

!     ngpusphcheck=2: the sums of the CPU (the arguments, and udot, uijmax and divv) against those of the GPU (sv, sudot, suij,
!     sdiv), over the active particles of the rank; one line in log0.sph with the largest and rms differences.  The
!     accelerations are compared as the sums of the hydrodynamic terms of all the ranks (the gather and scatter parts and the
!     gravity-correction parts added), relative to the size of a of the particle and to the largest a; du/dt, uijmax and div v
!     relative to the largest.
      subroutine gpusph_fcompare(cvx,cvy,cvz,cgx,cgy,cgz,sv,sudot,suij,sdiv)
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 cvx(*),cvy(*),cvz(*),cgx(*),cgy(*),cgz(*)
      real*8 sv(6,*),sudot(*),suij(*),sdiv(*)
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      double precision divv(nmax)
      common/commdivv/divv
      real*8, allocatable :: ag(:,:),ac(:,:)
!     amx: 1 largest |da|/|a| of a particle, 2 largest |a|, 3 largest |da|, 4 largest |d udot|, 5 largest |udot|, 6 largest
!     |d uijmax|, 7 largest uijmax, 8 largest |d div v|, 9 largest |div v|; s2: sums of the squares of |da|/|a|, |da|, d udot
      real*8 amx(9),gmx(9),s2(3),gs2(3),cn(2),gcn(2)
      real*8 ax,ay,az,bx,by,bz,an,dn,r,ddiff
      integer i,k,ierr,nbit
      allocate(ag(6,n),ac(6,n))
      do i=1,n
         ag(1:6,i)=sv(1:6,i)
         ac(1,i)=cvx(i)
         ac(2,i)=cvy(i)
         ac(3,i)=cvz(i)
         ac(4,i)=cgx(i)
         ac(5,i)=cgy(i)
         ac(6,i)=cgz(i)
      enddo
      if(nprocs.gt.1) then
         call mpi_allreduce(mpi_in_place,ag,6*n,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
         call mpi_allreduce(mpi_in_place,ac,6*n,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
      endif
      amx=0.d0
      s2=0.d0
      cn=0.d0
      do i=n_lower,n_upper
         if(.not.actblk(i)) cycle
         ax=ag(1,i)+ag(4,i)
         ay=ag(2,i)+ag(5,i)
         az=ag(3,i)+ag(6,i)
         bx=ac(1,i)+ac(4,i)
         by=ac(2,i)+ac(5,i)
         bz=ac(3,i)+ac(6,i)
         an=sqrt(bx*bx+by*by+bz*bz)
         dn=sqrt((ax-bx)**2+(ay-by)**2+(az-bz)**2)
         if(an.gt.0.d0) then
            r=dn/an
            amx(1)=max(amx(1),r)
            s2(1)=s2(1)+r*r
         endif
         amx(2)=max(amx(2),an)
         amx(3)=max(amx(3),dn)
         s2(2)=s2(2)+dn*dn
         cn(1)=cn(1)+1.d0
         ddiff=abs(sudot(i)-udot(i))
         amx(4)=max(amx(4),ddiff)
         amx(5)=max(amx(5),abs(udot(i)))
         s2(3)=s2(3)+ddiff*ddiff
         amx(6)=max(amx(6),abs(suij(i)-uijmax(i)))
         amx(7)=max(amx(7),abs(uijmax(i)))
         amx(8)=max(amx(8),abs(sdiv(i)-divv(i)))
         amx(9)=max(amx(9),abs(divv(i)))
         nbit=0
         do k=1,6
            if(transfer(ag(k,i),0_8).eq.transfer(ac(k,i),0_8)) nbit=nbit+1
         enddo
         if(nbit.eq.6 .and. transfer(sudot(i),0_8).eq.transfer(udot(i),0_8)) cn(2)=cn(2)+1.d0
      enddo
      call mpi_allreduce(amx,gmx,9,mpi_double_precision,mpi_max,mpi_comm_world,ierr)
      call mpi_allreduce(s2,gs2,3,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
      call mpi_allreduce(cn,gcn,2,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
      deallocate(ag,ac)
      gs_ncheck=gs_ncheck+1
      if(myrank.ne.0) return
      r=max(gcn(1),1.d0)
!     (key value pairs; the differences of du/dt, uijmax and div v are relative to the largest value)
      write(69,*)'ngpusphcheck forces: call',gs_ncheck,' t',t,' n',nint(gcn(1)),' bit_equal',nint(gcn(2)),&
           ' a_rel_max',gmx(1),' a_rel_rms',sqrt(gs2(1)/r),' a_max',gmx(2),' da_max',gmx(3),' da_rms',sqrt(gs2(2)/r),&
           ' du_max',gmx(4),' du_rms',sqrt(gs2(3)/r),' du_ref',gmx(5),' uij_max',gmx(6),' uij_ref',gmx(7),&
           ' div_max',gmx(8),' div_ref',gmx(9)
      call flush(69)
      end subroutine gpusph_fcompare

      end module gpusph_mod

!     gpusph_lists for fewstep.f90, whose own module gpusph_mod uses
      subroutine few_lists
      use gpusph_mod, only: gpusph_lists
      call gpusph_lists
      end subroutine few_lists
