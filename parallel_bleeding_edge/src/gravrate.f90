!***********************************************************************
!     ngravevery=k>1: the gravity is found in one step of every k and predicted in the others.
!
!     The acceleration that the gravity gives a particle changes over the dynamical time of the star, and the step is set by the sound (or by the heating of a few particles) over one
!     smoothing length: some hundred times shorter.  Between two calculations the four numbers of each particle (gx, gy, gz, grpot) are the straight line in time through its last two
!     calculated values, which follows the particle as it moves.  The forces of the gas are found in every step, as always.
!
!     A step is predicted only if the last two values exist, fewer than k-1 steps have been predicted since the last one, and the time since it is not longer than the time between the two (a
!     line is never followed further than its own length): after a start the distance grows one step at a time, and a step that suddenly becomes longer calls for the gravity.  The two values are
!     forgotten when the checkpoint restartrad.sph is written (a run that goes on and one that starts from it do the same) and when the number of particles changes (eatem).  The step that ends with a
!     checkpoint is never predicted: what the steps before it have lost (see below) is given back in it.
!     k is a limit.  Every calculation also measures the prediction: the line through the two values before it is taken to its time and
!     compared with it (gr_err: the root of the sum over the particles of the squared differences over that of the squared accelerations).
!     The error of a straight line that comes from two times a distance s apart, at a distance x from the last, goes as x*(x+s), and the
!     next predictions stop where it would pass gravevtol.  gravevtol=0 turns this off: always k.
!
!     What the predicted steps get wrong is given back.  A calculation finds the difference D of each particle between the gravity of its time and the line that the steps since the last one have
!     followed.  To the next order in time the gravity was a parabola, so the step at the distance x missed D*x*(x+s)/(X*(X+s)), X the distance of the calculation.  The sum of this
!     over the predicted steps, each times the time for which its acceleration has moved the velocities, is the velocity that the particle has not got.  The step that calculates gives it: the
!     acceleration that it uses is its own gravity and gr_w*D.  For how long that acceleration will move the velocities is not known before the next step is.  The longest step since the calculation
!     before stands for it, and what was given too little or too much goes to the next calculation: steps that become much shorter for a moment (two stars that begin to touch) and long again
!     would get many times what they have lost otherwise.  Without that the errors of a line, which have the same sign as long as the gravity bends the same way, add up: two stars that
!     pass each other ended 6e-4 from where they end with the gravity of every step (a calculation every 4 steps), and 1e-5 with it.  (The parabola through the last three
!     values follows a smooth gravity better than the line, but it multiplies the errors of the tree by four where the line multiplies them by two, and with them the measured error.)
!
!     The calculations are kept in single precision: that rounds much less than the error of the tree.
!     ngravevery=1 (the default) does nothing here.
!***********************************************************************
      module gravrate_mod
      implicit none
      logical, save :: gr_pred=.false.          ! this step takes the predicted gravity
      integer, save :: gr_nev=0                 ! the number of the last calculation (the device keeps its own copy of the last ones, by this number)
!     the line through the last two calculations at the time of this step, gr_a1*(the last)+gr_a2*(the one before), if gr_line is true: the gravity of a step that is predicted.  In a step that
!     calculates, what its gravity is compared with, and gr_w: how many times the difference is added to the acceleration (0: no step was predicted since the last calculation)
      logical, save :: gr_line=.false.
      real*8, save :: gr_a1=1.d0, gr_a2=0.d0, gr_w=0.d0
      logical, save :: gr_instep=.false.        ! between gr_begin and gr_end: the forces of a step are being made
      logical, save :: gr_row=.false.           ! enout is called for a step (gr_epot)
      integer, save, private :: have=0, nsince=0, slot=1, nkept=0
      real*8, save, private :: t1=0.d0, t2=0.d0, t3=0.d0
      real*8, save, private :: far=huge(1.d0)                ! how far from the last value the line can be followed (gravevtol)
!     the sum for gr_w, the times of the last two steps, and if the last one was predicted
      real*8, save, private :: lost=0.d0, ts1=0.d0, ts2=0.d0
!     what the last step, if it calculated, takes from that sum in a unit of time; the longest step since the last calculation
      real*8, save, private :: gives=0.d0, dtx=0.d0
      logical, save, private :: waspred=.false.
!     the last calculations: gx gy gz grpot of each particle, by slot
      integer, parameter :: ms=3
      real*4, allocatable, save, private :: gh(:,:,:)
!     When the GPU makes the steps by itself (gs_direct in gpusph.f90) a calculation stays there and gh does not get it (ondev, by slot): gr_note is then called instead of gr_keep, and gr_fetch
!     takes it if the CPU needs it after all.  gr_edev: the sums of the comparison are to be asked of the device
      logical, save, private :: ondev(ms)=.false.,gr_edev=.false.
      integer, save :: gr_ncalc=0, gr_npred=0
      logical, save :: gr_new=.false.           ! gr_e2 and gr_g2 are of a calculation that gr_begin has not seen
      real*8, save :: gr_e2=0.d0, gr_g2=0.d0    ! (with several ranks the caller of gr_begin adds them up)
      real*8, save :: gr_errmax=0.d0
!     the potential energy of the last steps that calculated the gravity, and their times
      integer, parameter :: mw=4
      integer, save, private :: nw=0
      real*8, save, private :: tw(mw)=0.d0, ww(mw)=0.d0
      contains

!     the slot of the q-th last calculation (1: the last)
      integer function islot(q)
      integer, intent(in) :: q
      islot=mod(slot-q+ms,ms)+1
      end function islot

!     at the start of the forces of a step (t is the time they are for; dumped: a checkpoint was written after the step before; last: one is written after this step)
      subroutine gr_begin(k,tol,n,t,dumped,last)
      integer, intent(in) :: k,n
      real*8, intent(in) :: tol,t
      logical, intent(in) :: dumped,last
      real*8 err,x,s,w
      gr_pred=.false.
      gr_line=.false.
      gr_w=0.d0
      gr_instep=k.gt.1
      if(.not.gr_instep) return
!     (the acceleration of the last step has moved the velocities from the middle of the time before it to the middle of the time after it)
      if(waspred) lost=lost+0.5d0*(t-ts2)*((ts1-t1)*((ts1-t1)+(t1-t2)))
      if(gives.ne.0.d0) lost=lost-0.5d0*(t-ts2)*gives
      waspred=.false.
      gives=0.d0
      ts2=ts1
      ts1=t
      dtx=max(dtx,ts1-ts2)
      if(gr_new) then
         gr_new=.false.
         if(gr_edev) call gpu_sph_int_gerr(gr_e2,gr_g2)
         gr_edev=.false.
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
      if(dumped .or. n.ne.nkept) then
         have=0
         nw=0
      endif
      if(have.lt.2) then
         lost=0.d0
         dtx=0.d0
         return
      endif
      gr_line=.true.
      gr_a2=-(t-t1)/(t1-t2)
      gr_a1=1.d0-gr_a2
      if(nsince+1.lt.k .and. .not.last .and. t-t1.le.(t1-t2)*(1.d0+1.d-9) .and. t-t1.le.far) then
         gr_pred=.true.
         waspred=.true.
         nsince=nsince+1
         gr_npred=gr_npred+1
      else
!        (not more than 0.5*k times the difference, some twice what it is with even steps: after very short steps the difference is that of the errors of the tree)
         w=(t-t1)*((t-t1)+(t1-t2))
         gr_w=lost/(w*dtx)
         gr_w=sign(min(abs(gr_w),0.5d0*k),gr_w)
         if(abs(gr_w).lt.1.d-3) gr_w=0.d0
         gives=gr_w*w
         dtx=0.d0
      endif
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
      nw=0
      waspred=.false.
      lost=0.d0
      gives=0.d0
      dtx=0.d0
      gr_new=.false.
      gr_edev=.false.
      gr_e2=0.d0
      gr_g2=0.d0
      end subroutine gr_forget

!     the predicted gravity of the particles i1..i2
      subroutine gr_predict(n,i1,i2,gx,gy,gz,gp)
      integer, intent(in) :: n,i1,i2
      real*8, intent(inout) :: gx(n),gy(n),gz(n),gp(n)
      integer i,s1,s2
      real*8 a1,a2
      call gr_fetch(n)
      s1=islot(1)
      s2=islot(2)
      a1=gr_a1
      a2=gr_a2
!$omp parallel do simd schedule(static)
      do i=i1,i2
         gx(i)=a1*gh(1,i,s1)+a2*gh(1,i,s2)
         gy(i)=a1*gh(2,i,s1)+a2*gh(2,i,s2)
         gz(i)=a1*gh(3,i,s1)+a2*gh(3,i,s2)
         gp(i)=a1*gh(4,i,s1)+a2*gh(4,i,s2)
      enddo
      end subroutine gr_predict

!     the arrays of the last calculations have room for n particles
      subroutine gr_room(n)
      integer, intent(in) :: n
      if(allocated(gh)) then
         if(size(gh,2).lt.n) deallocate(gh)
      endif
      if(.not.allocated(gh)) allocate(gh(4,n,ms))
      end subroutine gr_room

!     the last two calculations, if only the device has them, to the arrays here
      subroutine gr_fetch(n)
      integer, intent(in) :: n
      integer q
      if(.not.any(ondev)) return
      if(allocated(gh)) then
!        (one of the two may be here)
         if(size(gh,2).lt.n) then
            do q=1,min(have,2)
               if(.not.ondev(islot(q))) stop 'gravrate: the arrays of the last gravity are too short'
            enddo
         endif
      endif
      call gr_room(n)
      do q=1,min(have,2)
         if(ondev(islot(q))) call gpu_sph_int_gget(n,gr_nev+1-q,gh(1,1,islot(q)))
      enddo
      ondev=.false.
      end subroutine gr_fetch

!     the two calculations that the line of this step comes from, to the device, if it does not have them: the CPU made them, or made them again (the device takes nothing that it holds).
!     made: 1 if the step calculated the gravity and has counted it, 0 before that and in a step that is predicted
      subroutine gr_give(n,made)
      integer, intent(in) :: n,made
      integer q
      if(.not.gr_line) return
      do q=1+made,2+made
         if(.not.ondev(islot(q))) call gpu_sph_int_gput(n,gr_nev+1-q,gh(1,1,islot(q)))
      enddo
      end subroutine gr_give

!     the gravity of this step was calculated, and stays on the device (if the device could not compare it with the line through the two before it, because it does not
!     have them, the CPU does as always)
      subroutine gr_note(n,t)
      integer, intent(in) :: n
      real*8, intent(in) :: t
      real*4, allocatable :: g4(:,:)
      real*8, allocatable :: g(:,:)
      integer i,made
      if(.not.gr_instep) return
      if(gr_line) then
         call gpu_sph_int_gmade(made)
         if(made.eq.0) then
            if(gr_w.ne.0.d0) stop 'gravrate: the device has not given back what the predicted steps lost'
            allocate(g4(4,n),g(n,4))
            call gpu_sph_int_gget(n,gr_nev+1,g4)
!$omp parallel do schedule(static)
            do i=1,n
               g(i,1:4)=g4(1:4,i)
            enddo
            call gr_keep(n,1,n,t,g(1,1),g(1,2),g(1,3),g(1,4))
            return
         endif
      endif
      gr_e2=0.d0
      gr_g2=0.d0
      gr_edev=.true.
      slot=mod(slot,ms)+1
      ondev(slot)=.true.
      call gr_count(n,t)
      call gpu_sph_int_gok(gr_nev)
      end subroutine gr_note

!     a calculation more, made at the time t
      subroutine gr_count(n,t)
      integer, intent(in) :: n
      real*8, intent(in) :: t
      t3=t2
      t2=t1
      t1=t
      have=min(have+1,ms)
      nsince=0
      nkept=n
      gr_new=.true.
      gr_nev=gr_nev+1
      gr_ncalc=gr_ncalc+1
      end subroutine gr_count

!     the gravity of this step was calculated: it is kept, compared with the line through the two before it (gr_e2, gr_g2: the sums over
!     blocks of a fixed length, added in order, so that they do not depend on the number of threads; in a block there are nl sums side by side, which are then
!     added two by two, as the device does: k_int_gerr in SPHgrav_lib2/sph_gpu.cu gives the same bits), and gx, gy, gz become the acceleration that the step uses (gr_w)
      subroutine gr_keep(n,i1,i2,t,gx,gy,gz,gp)
      integer, intent(in) :: n,i1,i2
      real*8, intent(in) :: t,gp(n)
      real*8, intent(inout) :: gx(n),gy(n),gz(n)
      integer, parameter :: lb=1024,nl=32
      integer i,j,l,m,s0,s1,s2,b,nb
      real*8 a1,a2,w,e2(nl),g2(nl),d(3),g(3)
      real*8, allocatable :: eb(:,:)
      if(.not.gr_instep) return
      if(gr_line) call gr_fetch(n)
      call gr_room(n)
      gr_edev=.false.
      gr_e2=0.d0
      gr_g2=0.d0
      s1=islot(1)
      s2=islot(2)
      s0=islot(ms)
      slot=s0
      ondev(slot)=.false.
!$omp parallel do simd schedule(static)
      do i=i1,i2
         gh(1,i,s0)=flt(gx(i))
         gh(2,i,s0)=flt(gy(i))
         gh(3,i,s0)=flt(gz(i))
         gh(4,i,s0)=flt(gp(i))
      enddo
      if(gr_line) then
         a1=gr_a1
         a2=gr_a2
         w=gr_w
         nb=(i2-i1+lb)/lb
         allocate(eb(2,max(nb,1)))
!$omp parallel do schedule(static) private(i,j,l,m,e2,g2,d,g)
         do b=1,nb
            e2=0.d0
            g2=0.d0
            do i=i1+(b-1)*lb,min(i1+b*lb-1,i2),nl
               do l=1,min(nl,i2-i+1)
                  j=i+l-1
                  g(1)=gh(1,j,s0)
                  g(2)=gh(2,j,s0)
                  g(3)=gh(3,j,s0)
                  d(1)=g(1)-(a1*gh(1,j,s1)+a2*gh(1,j,s2))
                  d(2)=g(2)-(a1*gh(2,j,s1)+a2*gh(2,j,s2))
                  d(3)=g(3)-(a1*gh(3,j,s1)+a2*gh(3,j,s2))
                  e2(l)=e2(l)+((d(1)*d(1)+d(2)*d(2))+d(3)*d(3))
                  g2(l)=g2(l)+((g(1)*g(1)+g(2)*g(2))+g(3)*g(3))
                  if(w.ne.0.d0) then
                     gx(j)=gx(j)+w*d(1)
                     gy(j)=gy(j)+w*d(2)
                     gz(j)=gz(j)+w*d(3)
                  endif
               enddo
            enddo
            m=nl/2
            do while(m.ge.1)
               do l=1,m
                  e2(l)=e2(l)+e2(l+m)
                  g2(l)=g2(l)+g2(l+m)
               enddo
               m=m/2
            enddo
            eb(1,b)=e2(1)
            eb(2,b)=g2(1)
         enddo
         do b=1,nb
            gr_e2=gr_e2+eb(1,b)
            gr_g2=gr_g2+eb(2,b)
         enddo
         deallocate(eb)
      endif
      call gr_count(n,t)
      end subroutine gr_keep

!     the potential energy e of the system at the time t, for the row of a step in energy*.sph.  That of a step that calculated the gravity is kept.  In a step that was predicted e is the sum of the
!     lines of the particles; it becomes the value at t of the polynomial through the last ones kept, four at most: a sum over all the particles is smooth enough for that, and what is left is some ten
!     times smaller (the error of the lines, not one of the run, was most of what the total energy seemed to change by)
      subroutine gr_epot(t,e)
      real*8, intent(in) :: t
      real*8, intent(inout) :: e
      integer i,j
      real*8 p,s
      if(gr_pred) then
         if(nw.lt.2) return
         s=0.d0
         do i=1,nw
            p=ww(i)
            do j=1,nw
               if(j.ne.i) p=p*((t-tw(j))/(tw(i)-tw(j)))
            enddo
            s=s+p
         enddo
         e=s
      else
         if(nw.gt.0) then
            if(t.le.tw(1)) nw=0
         endif
         tw(2:mw)=tw(1:mw-1)
         ww(2:mw)=ww(1:mw-1)
         tw(1)=t
         ww(1)=e
         nw=min(nw+1,mw)
      endif
      end subroutine gr_epot

!     a number in single precision as the GPU makes it: rounded to the nearest, and 0 if it is too small for an ordinary one
      elemental real*4 function flt(a)
!$omp declare simd(flt)
      real*8, intent(in) :: a
      flt=merge(0.0,real(a,4),abs(a).lt.real(tiny(1.0),8))
      end function flt
      end module gravrate_mod
