!***********************************************************************
!     nheatbal=1: what the motion gets from the pressure and the viscosity is taken from the internal energy, to the last bit of it.
!
!     The corrector of a step gives a particle the velocity v(n+1/2)=v(n-1/2)+s*a(n), with s=dth+dthnew.  Of that the forces between the particles, ah (the pressure and the viscosity, and the small part
!     of the gravity that comes from the change of the smoothing lengths), do the work s*ah.vm for each unit of its mass, where vm=(v(n-1/2)+v(n+1/2))/2 is the velocity in the middle of the change.  But
!     du/dt has to be found together with ah, when vm is not known yet, and is made with the predicted velocity vp: it is the sum over all the particles of m*(du/dt+ah.vp) that is zero.  So the energy
!     s*m*ah.(vm-vp) comes from nothing in each step, or gets lost.
!
!     Where the flow is smooth in time it is a small error with a changing sign.  It is not where a particle swings among its neighbours by a good part of a radian in a step: vp lags behind, always on
!     the same side, and the particle gains energy at every step.  A light particle that the viscosity has heated where two stars touch does so: hundreds of times hotter than the others, it gained some
!     per cent in each step until the run stopped, with the default settings too (cnsteep makes the step shorter there instead).
!
!     Here each particle pays for its own work: du/dt - ah.(vm-vp).  The sum over the particles of m*(v**2/2+u) then changes only by the work of the gravity, whatever the length of the step.  vm-vp is of the
!     second order in the step (of a higher one with nvpred=2 or 3), so the scheme stays of the order that it had.  At most half of what du/dt leaves of its u is taken in a step, and du/dt never takes all of it: u stays positive.
!
!     While a relaxation takes the heat of the viscosity away (nrelax=1 before treloff), so that the entropy stays as it is, u pays for nothing here.
!
!     It is for nintvar=2, shared steps and no cooling (main.f).  The device makes the same operations in the same order in k_int_step (SPHgrav_lib2/sph_gpu.cu), with the same bits (Makefile: this file is compiled
!     without fused multiplications and additions).
!***********************************************************************
      module heatbal_mod
      implicit none
!     the accelerations of this step from the forces between the neighbours.  hb_ok: they are here; if not, the device has them.  hb_rest: the heat of the viscosity is taken away
      real*8, allocatable, save :: hbx(:),hby(:),hbz(:)
      logical, save :: hb_ok=.false.,hb_rest=.false.
      end module heatbal_mod

!     the sums of the pairs of this step (this rank's part of them), before the gravity is added: mv the pressure, mg the viscosity and the part of the gravity
      subroutine hb_keep(mvx,mvy,mvz,mgx,mgy,mgz)
      use heatbal_mod
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*)
      integer i,ierr
      if(.not.allocated(hbx)) allocate(hbx(nmax),hby(nmax),hbz(nmax))
!$omp parallel do simd schedule(static)
      do i=1,n
         hbx(i)=mvx(i)+mgx(i)
         hby(i)=mvy(i)+mgy(i)
         hbz(i)=mvz(i)+mgz(i)
      enddo
      if(nprocs.gt.1) then
         call mpi_allreduce(mpi_in_place,hbx,n,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
         call mpi_allreduce(mpi_in_place,hby,n,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
         call mpi_allreduce(mpi_in_place,hbz,n,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
      endif
      hb_ok=.true.
      end

!     the first half of the first step (lfstart in init.f): as the change that ends a step, from the velocities and u that the run starts with
      subroutine hb_start
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      integer i
!$omp parallel do simd schedule(static)
      do i=1,n
         uo(i)=u(i)
         vxo(i)=vx(i)
         vyo(i)=vy(i)
         vzo(i)=vz(i)
      enddo
      dth=0.d0
      call hb_heat(0.5d0*dt)
      end

!     du/dt for the corrector, when the length of the next step is known
      subroutine hb_heat(dthnew)
      use heatbal_mod
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 dthnew,s,hs,hr,e,c,w
      integer i
      if(.not.hb_ok) then
         if(.not.allocated(hbx)) allocate(hbx(nmax),hby(nmax),hbz(nmax))
         call gpu_sph_direct_hyd(n,hbx,hby,hbz)
         hb_ok=.true.
      endif
      s=dth+dthnew
      hs=0.5d0*s
      hr=0.5d0/s
!$omp parallel do schedule(static) private(i,e,c,w)
      do i=1,n
         if(u(i).eq.0.d0) cycle
         e=(hbx(i)*((vxo(i)+hs*vxdot(i))-vx(i))+hby(i)*((vyo(i)+hs*vydot(i))-vy(i)))+hbz(i)*((vzo(i)+hs*vzdot(i))-vz(i))
!        what du/dt alone leaves of u: where that is less than half of it, 0.25*uo**2/(what du/dt takes) instead, which goes on smoothly from there and is never zero
         w=uo(i)+s*udot(i)
         if(w.lt.0.5d0*uo(i)) then
            w=0.25d0*uo(i)*uo(i)/(uo(i)-w)
            udot(i)=(w-uo(i))/s
         endif
         c=hr*w
         if(e.gt.c) e=c
         if(.not.hb_rest) udot(i)=udot(i)-e
      enddo
      end
