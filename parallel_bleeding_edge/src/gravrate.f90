!***********************************************************************
!     ngravevery=k>1: the gravity is found in one step of every k and predicted in the others.
!
!     The acceleration that the gravity gives a particle changes over the dynamical time of the star, and the step is set by the sound (or by the heating of a few particles) over one
!     smoothing length: some hundred times shorter.  Between two calculations the four numbers of each particle (gx, gy, gz, grpot) are the straight line in time through its last two
!     calculated values, which follows the particle as it moves.  The forces of the gas are found in every step, as always.
!
!     A step is predicted only if the last two values exist, fewer than k-1 steps have been predicted since the last one, and the time since it is not longer than the time between the two (a
!     line is never followed further than its own length): after a start the distance grows one step at a time, and a step that suddenly becomes longer calls for the gravity.  The two values are
!     forgotten when the checkpoint restartrad.sph is written (a run that goes on and one that starts from it do the same) and when the number of particles changes (eatem).
!     k is a limit.  Every calculation also measures the prediction: the line through the two values before it is taken to its time and
!     compared with it (gr_err: the root of the sum over the particles of the squared differences over that of the squared accelerations).
!     The error of a straight line that comes from two times a distance s apart, at a distance x from the last, goes as x*(x+s), and the
!     next predictions stop where it would pass gravevtol.  gravevtol=0 turns this off: always k.
!     ngravevery=1 (the default) does nothing here.
!***********************************************************************
      module gravrate_mod
      implicit none
      logical, save :: gr_pred=.false.          ! this step takes the predicted gravity
      integer, save :: gr_nev=0                 ! the number of the last calculation (the device keeps its own copy of the last two, by this number)
      real*8, save :: gr_a1=1.d0, gr_a2=0.d0    ! the predicted value is gr_a1*(last)+gr_a2*(the one before)
      logical, save :: gr_instep=.false.        ! between gr_begin and gr_end: the forces of a step are being made
      integer, save, private :: have=0, nsince=0, slot=1, nkept=0
      real*8, save, private :: t1=0.d0, t2=0.d0, t3=0.d0
      real*8, save, private :: far=huge(1.d0)                ! how far from the last value the line can be followed (gravevtol)
      real*8, allocatable, save, private :: gh(:,:,:)      ! (particle, one of gx gy gz grpot, slot)
      integer, save :: gr_ncalc=0, gr_npred=0
      logical, save :: gr_new=.false.           ! gr_e2 and gr_g2 are of a calculation that gr_begin has not seen
      real*8, save :: gr_e2=0.d0, gr_g2=0.d0    ! (with several ranks the caller of gr_begin adds them up)
      real*8, save :: gr_errmax=0.d0
      contains

!     at the start of the forces of a step (t is the time they are for)
      subroutine gr_begin(k,tol,n,t,dumped)
      integer, intent(in) :: k,n
      real*8, intent(in) :: tol,t
      logical, intent(in) :: dumped
      real*8 err,x,s
      gr_pred=.false.
      gr_instep=k.gt.1
      if(.not.gr_instep) return
      if(gr_new) then
         gr_new=.false.
         far=huge(1.d0)
         if(gr_e2.gt.0.d0 .and. gr_g2.gt.0.d0) then
!           (x: the distance the error was measured at, s: the one between the two values the line came from)
            err=sqrt(gr_e2/gr_g2)
            x=t1-t2
            s=t2-t3
            gr_errmax=max(gr_errmax,err)
            if(tol.gt.0.d0) far=0.5d0*(sqrt(x**2+4.d0*x*(x+s)*(tol/err))-x)
         endif
      endif
      gr_e2=0.d0
      gr_g2=0.d0
      if(dumped .or. n.ne.nkept) have=0
      if(have.lt.2 .or. nsince+1.ge.k) return
      if(t-t1.gt.(t1-t2)*(1.d0+1.d-9) .or. t-t1.gt.far) return
      gr_pred=.true.
      nsince=nsince+1
      gr_npred=gr_npred+1
      gr_a2=-(t-t1)/(t1-t2)
      gr_a1=1.d0-gr_a2
      end subroutine gr_begin

!     at the end of the forces of a step.  What calls uvdots outside the step (eatem after particles were swallowed, lfstart after a jump
!     ahead) has just found the gravity of the particles as they are now, and the prediction is not for them: uvdots and gi_arm take it only
!     while gr_instep is true.  gr_pred itself stays: gi_go, after the step, tells the device which gravity the step had
      subroutine gr_end
      gr_instep=.false.
      end subroutine gr_end

!     the particles were moved by something else than a step (lfstart: at the start of a run and after a jump ahead): the values kept are not
!     those of these positions, and the next steps find the gravity again
      subroutine gr_forget
      have=0
      gr_new=.false.
      gr_e2=0.d0
      gr_g2=0.d0
      end subroutine gr_forget

!     the predicted gravity of the particles i1..i2
      subroutine gr_predict(n,i1,i2,gx,gy,gz,gp)
      integer, intent(in) :: n,i1,i2
      real*8, intent(inout) :: gx(n),gy(n),gz(n),gp(n)
      integer i,s1,s2
      real*8 a1,a2
      s1=slot
      s2=3-slot
      a1=gr_a1
      a2=gr_a2
!$omp parallel do simd schedule(static)
      do i=i1,i2
         gx(i)=a1*gh(i,1,s1)+a2*gh(i,1,s2)
         gy(i)=a1*gh(i,2,s1)+a2*gh(i,2,s2)
         gz(i)=a1*gh(i,3,s1)+a2*gh(i,3,s2)
         gp(i)=a1*gh(i,4,s1)+a2*gh(i,4,s2)
      enddo
      end subroutine gr_predict

!     the gravity of this step was calculated: it is kept, and compared with the line through the two before it (gr_e2, gr_g2: the sums over
!     blocks of a fixed length, added in order, so that they do not depend on the number of threads)
      subroutine gr_keep(n,i1,i2,t,gx,gy,gz,gp)
      integer, intent(in) :: n,i1,i2
      real*8, intent(in) :: t,gx(n),gy(n),gz(n),gp(n)
      integer, parameter :: lb=1024
      integer i,s1,s2,b,nb
      real*8 a1,a2,e2,g2
      real*8, allocatable :: eb(:,:)
      if(.not.gr_instep) return
      if(allocated(gh)) then
         if(size(gh,1).lt.n) deallocate(gh)
      endif
      if(.not.allocated(gh)) then
         allocate(gh(n,4,2))
         have=0
      endif
      gr_e2=0.d0
      gr_g2=0.d0
      if(have.ge.2) then
         s1=slot
         s2=3-slot
         a2=-(t-t1)/(t1-t2)
         a1=1.d0-a2
         nb=(i2-i1+lb)/lb
         allocate(eb(2,max(nb,1)))
!$omp parallel do schedule(static) private(i,e2,g2)
         do b=1,nb
            e2=0.d0
            g2=0.d0
            do i=i1+(b-1)*lb,min(i1+b*lb-1,i2)
               e2=e2+(a1*gh(i,1,s1)+a2*gh(i,1,s2)-gx(i))**2+(a1*gh(i,2,s1)+a2*gh(i,2,s2)-gy(i))**2&
                    +(a1*gh(i,3,s1)+a2*gh(i,3,s2)-gz(i))**2
               g2=g2+gx(i)**2+gy(i)**2+gz(i)**2
            enddo
            eb(1,b)=e2
            eb(2,b)=g2
         enddo
         do b=1,nb
            gr_e2=gr_e2+eb(1,b)
            gr_g2=gr_g2+eb(2,b)
         enddo
         deallocate(eb)
      endif
      slot=3-slot
      s1=slot
!$omp parallel do simd schedule(static)
      do i=i1,i2
         gh(i,1,s1)=gx(i)
         gh(i,2,s1)=gy(i)
         gh(i,3,s1)=gz(i)
         gh(i,4,s1)=gp(i)
      enddo
      t3=t2
      t2=t1
      t1=t
      have=min(have+1,2)
      nsince=0
      nkept=n
      gr_new=.true.
      gr_nev=gr_nev+1
      gr_ncalc=gr_ncalc+1
      end subroutine gr_keep
      end module gravrate_mod
