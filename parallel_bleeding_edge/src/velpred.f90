!     nvpred=2 or 3: the velocities at the half step are predicted from the last two or three accelerations.
!
!     The step finds the forces and du/dt at the half step n, where the velocities are not known: v(n-1/2) is, and the
!     acceleration there is what the step is about to find. nvpred=1 (the default) predicts them with the acceleration of
!     the step before,
!
!        v* = v(n-1/2) + dt/2 a(n-1),
!
!     and the work that the pressure and the viscosity do on the velocities is taken from u with v*. The kinetic energy
!     changes with the mean velocity of the step, v(n-1/2) + dt/2 a(n). The energy that is made in a step is the difference,
!
!        sum over the particles of m dt**2/2 a(n).(a(n)-a(n-1)),
!
!     the gravity aside. For an acceleration that oscillates with the frequency w, as that of every particle in a star does,
!     the mean of a(n).(a(n)-a(n-1)) is 1-cos(w dt) times the mean of a**2: the error has always the same sign and grows
!     with every step. With c1 a(n-1) + c2 a(n-2) + c3 a(n-3) in the place of a(n-1), and dk the time from n-k to n, it is
!
!        1 - c1 cos(w d1) - c2 cos(w d2) - c3 cos(w d3),
!
!     where the terms in w**2 (nvpred=2, c3=0) and in w**4 (nvpred=3) vanish too if the c are the weights of the
!     extrapolation to 0 of a polynomial in d**2: 4/3 and -1/3, or 3/2, -3/5 and 1/10, when the step is constant. What is
!     left is of the order (w dt)**4 or (w dt)**6. It is written as
!
!        a(n-1) + b (a(n-1)-a(n-2)) + c (a(n-2)-a(n-3)),   b=c1-1, c=-c3.
!
!     Where the step has grown so much that b would be above 1, or c below -1 (a very short step two steps ago: a(n-2) and
!     a(n-3) are then nearly the same, and c, without this limit, would multiply their noise by any factor), the weights are
!     those of two accelerations, with b=1 at most.
!     In the first step of a run or after a checkpoint (so that a run that starts from it has the same bits), after a jump ahead
!     and when the number of the particles has changed, there is no a(n-2) and b=c=0; in the second there is no a(n-3).
!
!     The GPU makes the same prediction when it goes on by itself (sph_gpu.cu, k_int_step): the operations are written there
!     in the same order.
      module velpred_mod
      implicit none
      logical, save :: vp_on=.false.                       ! nvpred is 2 or 3
      integer, save :: vp_n=0                              ! how many of the arrays below are of the last steps (0, 1 or 2)
      real*8, save :: vp_b=0.d0, vp_c=0.d0                 ! b and c of this step
      real*8, save :: vp_dt2=0.d0                          ! the length of the step before the last one
      real*8, save, private :: dt1=0.d0
      integer, save, private :: no=0
      real*8, allocatable, save :: vpax(:),vpay(:),vpaz(:) ! the acceleration that the last predictor was made with
      real*8, allocatable, save :: vqax(:),vqay(:),vqaz(:) ! that of the one before
      contains

!     before the predictor of a step of length dt for n particles: b and c.  The predictor then keeps its acceleration in vpax, vpay, vpaz
!     and what was there in vqax, vqay, vqaz
      subroutine vp_begin(nvpred,n,dt)
      integer, intent(in) :: nvpred,n
      real*8, intent(in) :: dt
      real*8 s,e1,e2,e3,b,c
      integer i
      vp_on=nvpred.ge.2
      vp_b=0.d0
      vp_c=0.d0
      if(.not.vp_on) return
      if(allocated(vpax)) then
         if(size(vpax).lt.n) deallocate(vpax,vpay,vpaz,vqax,vqay,vqaz)
      endif
      if(.not.allocated(vpax)) then
         allocate(vpax(n),vpay(n),vpaz(n),vqax(n),vqay(n),vqaz(n))
         vp_n=0
      endif
      if(n.ne.no) vp_n=0
      if(vp_n.eq.0) then
!        (b=c=0 multiply these: they must be numbers)
!$omp parallel do schedule(static) private(i)
         do i=1,n
            vpax(i)=0.d0
            vpay(i)=0.d0
            vpaz(i)=0.d0
            vqax(i)=0.d0
            vqay(i)=0.d0
            vqaz(i)=0.d0
         enddo
      else
         e1=dt*dt
         s=dt+dt1
         e2=s*s
         vp_b=e1/(e2-e1)
         if(nvpred.eq.3 .and. vp_n.ge.2) then
            s=s+vp_dt2
            e3=s*s
            b=(e2*e3)/((e2-e1)*(e3-e1))-1.d0
            c=-((e1*e2)/((e3-e1)*(e3-e2)))
            if(b.le.1.d0 .and. c.ge.-1.d0) then
               vp_b=b
               vp_c=c
            endif
         endif
         vp_b=min(1.d0,vp_b)
      endif
      vp_n=min(2,vp_n+1)
      vp_dt2=dt1
      dt1=dt
      no=n
      end subroutine vp_begin

!     the next step has no older accelerations: at the start of a run, after a checkpoint and after a jump ahead
      subroutine vp_forget
      vp_n=0
      end subroutine vp_forget
      end module velpred_mod
