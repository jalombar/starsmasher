!***********************************************************************
!     ntie>0: the few light particles that ask for the shortest steps go with the flow of their neighbours.
!
!     Where two stars touch, the viscosity heats some very light particles of their surfaces to tens or hundreds of times the temperature around them.  They fall into the star like that: a particle keeps
!     its entropy when nothing shocks it any more, and nothing conducts its heat away.  In a star such a particle sits in a small hole that its own pressure keeps open, and swings in it several times
!     faster than anything else moves.  Its limit is then the step of all the others: in a collision of 1.4 million particles one of them, 5.e-9 of the mass, made the step four to five times shorter
!     from the contact to the end of the run.  Nothing of its swing is resolved by the star, and nothing depends on it.
!
!     Such a particle is tied to its neighbours: it goes with their flow, and in the flow to the place where their pressure leaves it at rest, without swinging about that place.  With the means
!     V and A of the velocities and accelerations of the neighbours, with the weights w=am(j)*(1-r**2/(4*h**2)), and s=dth+dthnew, its velocity becomes
!
!        v(n+1/2) = (V+s*A) + f*((v-V) + s*(a-A)),   f=1/(1+(s/d1)**2),
!
!     where v, V are those of n-1/2 and d1 is the limit that its pressure sets to the step.  This is the implicit step of a swing with the period of about 2*pi*d1: with s much longer than d1 it takes
!     the motion about the place of rest away and moves the particle there, and with s much shorter it is the usual step.  (Without this last part, f=0, it kept its place in the flow, far from that of
!     its rest: its du/dt was large and wrong in every step, it left with a large force when it was free again, and in a violent encounter that let energy in without end.)
!     The force that this takes acts on the neighbours with the opposite sign, shared with the same weights: the momentum stays what it was.  The energy that this force takes from its motion among
!     them goes to their internal energy, with the same weights again, so the kinetic and the internal energy together are kept as exactly as without it.  Its density, its pressure, its internal
!     energy and what the others feel of them are those of before.  (That energy is about u*(what its place of rest moves in a step, over h)**2.  Given to the particle itself, as at first, it made
!     its u grow in proportion to itself in every step: in a very violent collision one was heated many times over like that, and asked for a step far shorter than it does when it is free.)
!
!     Which ones.  The ntie particles with the shortest limits are looked at (those in the bins of the limits, 1/64 of an octave each, that hold at most ntie of them).  A particle is light if its mass
!     is less than tielight times the mean mass of its neighbours (weights 1-r**2/(4*h**2)).  The step is that of the first one that is not light.  A tied particle does not count with its own
!     limit d, 1/d=1/d1+1/d3 (d1 that of its pressure, d3 that of du/dt), but its pressure still pushes its neighbours, which answer to it more slowly the heavier they are, and its internal energy
!     must not change by more in a step than that of the others: it counts with 1/(sqrt(its mass/mean mass of the neighbours)/d1+1/d3).  The step is at most 16 times the shortest limit.
!     A particle with more than tie_hot times the internal energy of its neighbours (mass times u) is not tied: it blows them away, and that has to be followed.  A neighbour with almost no heat
!     (tie_cold) is left out of the sums: it would pay half of its internal energy in every step for the motion that its part of the force gives it, and end with none.
!
!     The change of the velocity goes from the middle of the step before to the middle of the next one.  When the step gets shorter, because another particle asks for it or a light one is not light any
!     more, half of that change is still long: a hot particle that was let go at that moment got its whole force for a time of several d1, a velocity above that of its sound, which its internal energy could
!     not pay for.  So the particles below tie_loose times the mean mass of their neighbours are tied also where their limit is below s/tie_soft, whatever sets the step.  They are looked for among
!     all those with such a limit, however short the shortest one is (when there are not more than ntie of them).
!
!     Everything is chosen anew in every step from that step alone.  The next prediction of the velocity of a tied particle is made with A+f*(a-A), the accelerations that nvpred=2 and 3 remember of it are
!     its own ones, which it goes on from when it is free again.  (With A alone a cold particle that was tied paid in every step for the difference: all that the viscosity gave it, its u stayed near zero,
!     and the limit of du/dt with it.)
!     The next prediction of the u of the neighbours goes without what they have got from it, which they get once.  (With it the energy that enout prints jumped for a step when a fast particle was
!     stopped, by up to half of the energy of its motion.)
!
!     It is for the common step, nintvar=2, no cooling and no relaxation (main.f).  With several processes each makes all of it, with the same numbers.  The device makes the same operations in the
!     same order (k_tie_hist and the kernels after it in SPHgrav_lib2/sph_gpu.cu), with the same bits: the sums over the neighbours are made in the order of their numbers, 32 side by side and then
!     two by two, what the neighbours get is added in fixed point, and this file is compiled without fused multiplications and additions (Makefile).
!***********************************************************************
      module tie_mod
      implicit none
!     the bins of the limits, from that of the shortest one on (4 octaves), and the bits of a number that are below them; the largest ntie; the neighbours of a particle are those within
!     tie_near*h**2 (a little less than 4: a list may or may not have a particle that is at 2h to the last bits)
      integer, parameter :: tie_nb=256,tie_bit=46,tie_most=1024
      real*8, parameter :: tie_near=3.9999d0
!     who is still tied when the step gets shorter: the particles with less than tie_loose times the mean mass of their neighbours whose limit is below s/tie_soft
      real*8, parameter :: tie_loose=0.3d0,tie_soft=1.25d0
!     how much internal energy a light particle may have, over the mean one of its neighbours; one that is still tied when the step gets shorter, four times as much
      real*8, parameter :: tie_hot=16.d0
!     a neighbour whose u is below tie_cold times the mean one of the neighbours takes no part of the force: it could not pay for the motion that this gives it
      real*8, parameter :: tie_cold=0.01d0
!     the particles that the CPU has tied in the last step: how many, which, their own accelerations, those of the next prediction, what vpax.. (velpred.f90) had of them; and the neighbours that have
!     got a part of the force: how many, which, and what their du/dt has got with it
      integer, save :: tie_n=0,tie_m=0
      integer, allocatable, save :: tie_who(:),tie_by(:)
      real*8, allocatable, save :: tie_own(:,:),tie_mean(:,:),tie_old(:,:),tie_heat(:)
!     the device has gone on by itself with the step tie_devdt, tie_devn particles being tied (gi_tie_cb in gpusph.f90)
      logical, save :: tie_dev=.false.
      integer, save :: tie_devn=0
      real*8, save :: tie_devdt=0.d0
!     for the log: the steps, those with somebody tied, the sum of how many, of the steps and of the shortest limits, and the largest number
      integer(8), save :: tie_s(3)=0_8
      integer, save :: tie_nmax=0
      real*8, save :: tie_sum(2)=0.d0
      type tie_pairs
         integer :: n=0
         integer, allocatable :: k(:),j(:)
      end type tie_pairs
      contains

      integer function tie_bin(d)
      real*8, intent(in) :: d
      tie_bin=int(ishft(transfer(d,0_8),-tie_bit))
      end function tie_bin

      real*8 function tie_edge(b)
      integer, intent(in) :: b
      tie_edge=transfer(ishft(int(b,8),tie_bit),0.d0)
      end function tie_edge

!     the limit of the step of a particle (dtlimit.inc without cn2 and cn4, with which ntie is off), made of operations that have the same bits on every processor and on the device.  q: one over the limit
!     that its pressure sets (tie_rate), to which that of du/dt is added
      real*8 function tie_rate(c1,h,vx,vy,vz,uj)
      real*8, intent(in) :: c1,h,vx,vy,vz,uj
      real*8 v2
      v2=(vx*vx+vy*vy)+vz*vz
      tie_rate=sqrt(max(uj,v2/16.d0))/(c1*h)
      end function tie_rate

      real*8 function tie_limit(q,c3,u,ud)
      real*8, intent(in) :: q,c3,u,ud
      tie_limit=1.d0/(q+abs(ud)/(c3*u))
      end function tie_limit

      subroutine tie_room(p)
      type(tie_pairs) :: p
      integer, allocatable :: a(:)
      integer :: m
      m=max(1024,2*size(p%k))
      allocate(a(m))
      a(1:p%n)=p%k(1:p%n)
      call move_alloc(a,p%k)
      allocate(a(m))
      a(1:p%n)=p%j(1:p%n)
      call move_alloc(a,p%j)
      end subroutine tie_room
      end module tie_mod

!***********************************************************************
!     After tstep: the step without the light particles, and their accelerations and du/dt and those of their neighbours for the corrector.
      subroutine tie_step
      use tie_mod
      use omp_utils
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      integer, parameter :: ncell=2**18
      real*8, allocatable, save :: dti(:),rate(:)
      logical, save :: said=.false.
      integer, allocatable, save :: head(:),iplace(:)
      integer, allocatable :: lk(:),nxt(:),who(:),np(:),jl(:)
      integer(8), allocatable :: rs(:,:)
      real*8, allocatable :: r(:,:),c(:),dl(:),uc(:)
      logical, allocatable :: use(:),near(:)
      type(tie_pairs), allocatable :: p(:)
      integer :: ierr,nb(0:tie_nb-1),b0,b,i,j,k,l,l0,m,nl,nt,ns,npoint,nth,ith,ix,iy,iz,jx,jy,jz,ic,e,nr
      real*8 :: dtmin,dtn,edge,reach,soft,hmost,cell,s,hs,h2,r2,wq,fmost(2),scal(2),rscal(2),v,lo3(3),hi3(3)
      real*8 :: s3(3),s7(7),va(3),amn(3),ex(3),rr(3),wm(3),f
      tie_n=0
      tie_m=0
      if(dtforce.gt.0.d0 .or. .not.dth.gt.0.d0 .or. .not.dt.gt.0.d0) return
      if(.not.allocated(dti)) allocate(dti(nmax),rate(nmax))
!     (uijmax is known for the particles of this process only)
!$omp parallel do schedule(static) private(i)
      do i=n_lower,n_upper
         rate(i)=0.d0
         if(u(i).ne.0.d0) rate(i)=tie_rate(cn1,hp(i),vx(i),vy(i),vz(i),uijmax(i))
      enddo
      if(nprocs.gt.1) call mpi_allgatherv(mpi_in_place,0,mpi_datatype_null,rate,&
           recvcounts,displs,mpi_double_precision,mpi_comm_world,ierr)
      dtmin=1.d30
      npoint=0
!$omp parallel do schedule(static) private(i) reduction(+:npoint) reduction(min:dtmin)
      do i=1,n
         dti(i)=1.d30
         if(u(i).eq.0.d0) then
            npoint=npoint+1
         else
            dti(i)=tie_limit(rate(i),cn3,u(i),udot(i))
         endif
         dtmin=min(dtmin,dti(i))
      enddo
!     (a point particle has limits of its own, and tstep may have made the step shorter for another reason)
      if(npoint.gt.0) then
         if(.not.said .and. myrank.eq.0) write(69,'(2a)') 'ntie: there is a particle without internal energy, a point mass: ',&
              'nobody goes with its neighbours'
         said=.true.
         return
      endif
      if(.not.abs(dtmin-dt).le.1.d-9*dt) return
      dtmin=dt

!     the particles with the shortest limits, and how many might be let go in the middle of a long change of the velocity
      b0=tie_bin(dtmin)
      soft=(dth+0.5d0*tie_edge(b0+tie_nb))/tie_soft
      nb=0
      ns=0
!$omp parallel do schedule(static) private(i,b) reduction(+:nb,ns)
      do i=1,n
!        (the shortest may be below dt in the last bit)
         b=max(0,tie_bin(dti(i))-b0)
         if(b.lt.tie_nb) nb(b)=nb(b)+1
         if(dti(i).lt.soft) ns=ns+1
      enddo
      edge=tie_edge(b0+tie_nb)
      nl=0
      do b=0,tie_nb-1
         if(nl+nb(b).gt.min(ntie,tie_most)) then
            edge=tie_edge(b0+b)
            exit
         endif
         nl=nl+nb(b)
      enddo
      if(nl.eq.0) return
!     (these are looked at too when they are not too many)
      reach=edge
      if(ns.le.min(ntie,tie_most) .and. soft.gt.edge) then
         reach=soft
         nl=ns
      endif
      allocate(lk(nl),np(nl+1),nxt(27*nl),who(27*nl),dl(nl),uc(nl),use(nl),near(nl))
      nl=0
      hmost=0.d0
      lo3=1.d300
      hi3=-1.d300
      do i=1,n
         if(dti(i).lt.reach) then
            nl=nl+1
            lk(nl)=i
            hmost=max(hmost,hp(i))
            lo3=min(lo3,(/x(i),y(i),z(i)/))
            hi3=max(hi3,(/x(i),y(i),z(i)/))
         endif
      enddo

!     a table of the cells that they reach
      cell=2.d0*hmost
      lo3=lo3-cell
      hi3=hi3+cell
      if(.not.allocated(head)) allocate(head(0:ncell-1))
      head=0
      e=0
      do k=1,nl
         i=lk(k)
         ix=floor((x(i)-lo3(1))/cell)
         iy=floor((y(i)-lo3(2))/cell)
         iz=floor((z(i)-lo3(3))/cell)
         do jz=iz-1,iz+1
            do jy=iy-1,iy+1
               do jx=ix-1,ix+1
                  ic=hcell(jx,jy,jz)
!                 (two of the 27 cells may have the same place in the table: once is enough)
                  if(head(ic).ne.0) then
                     if(who(head(ic)).eq.k) cycle
                  endif
                  e=e+1
                  who(e)=k
                  nxt(e)=head(ic)
                  head(ic)=e
               enddo
            enddo
         enddo
      enddo

!     their neighbours: the pairs that each thread finds, in the order of j, then those of each particle one after the other in that order, whatever the number of threads
      nth=max_threads()
      allocate(p(0:nth-1))
!$omp parallel private(ith,j,ic,e,k,i)
      ith=thread_id()
      allocate(p(ith)%k(1024),p(ith)%j(1024))
!$omp do schedule(static)
      do j=1,n
         if(x(j).lt.lo3(1) .or. y(j).lt.lo3(2) .or. z(j).lt.lo3(3)) cycle
         if(x(j).gt.hi3(1) .or. y(j).gt.hi3(2) .or. z(j).gt.hi3(3)) cycle
         ic=hcell(floor((x(j)-lo3(1))/cell),floor((y(j)-lo3(2))/cell),floor((z(j)-lo3(3))/cell))
         e=head(ic)
         do while(e.ne.0)
            k=who(e)
            i=lk(k)
            if(i.ne.j) then
               if((x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2.lt.tie_near*(hp(i)*hp(i))) then
                  if(p(ith)%n.eq.size(p(ith)%k)) call tie_room(p(ith))
                  p(ith)%n=p(ith)%n+1
                  p(ith)%k(p(ith)%n)=k
                  p(ith)%j(p(ith)%n)=j
               endif
            endif
            e=nxt(e)
         enddo
      enddo
!$omp end do
!$omp end parallel
      np=0
      do ith=0,nth-1
         if(.not.allocated(p(ith)%k)) cycle
         do l=1,p(ith)%n
            np(p(ith)%k(l)+1)=np(p(ith)%k(l)+1)+1
         enddo
      enddo
      do k=1,nl
         np(k+1)=np(k+1)+np(k)
      enddo
      allocate(jl(max(1,np(nl+1))))
      do ith=0,nth-1
         if(.not.allocated(p(ith)%k)) cycle
         do l=1,p(ith)%n
            k=p(ith)%k(l)
            np(k)=np(k)+1
            jl(np(k))=p(ith)%j(l)
         enddo
      enddo
      deallocate(p)

!     (np(k) is now where the pairs of particle k end)
!     who is light, and the step
      dtn=edge
!$omp parallel do schedule(static) private(k,l,l0,m,i,j,h2,r2,wq,s3) reduction(min:dtn)
      do k=1,nl
         i=lk(k)
         h2=hp(i)*hp(i)
         l0=1
         if(k.gt.1) l0=np(k-1)+1
         call sums3(k,l0,np(k),i,h2,s3)
         use(k)=s3(1).gt.3.d0 .and. am(i)*s3(1).lt.tielight*s3(2) .and. (am(i)*u(i))*s3(1).lt.tie_hot*s3(3)
         near(k)=am(i)*s3(1).lt.max(tielight,tie_loose)*s3(2) .and. (am(i)*u(i))*s3(1).lt.4.d0*tie_hot*s3(3)
         dl(k)=dti(i)
         uc(k)=0.d0
         if(s3(2).gt.0.d0) uc(k)=tie_cold*s3(3)/s3(2)
         if(use(k)) dl(k)=tie_limit(rate(i)*sqrt(am(i)*s3(1)/s3(2)),cn3,u(i),udot(i))
         dtn=min(dtn,dl(k))
      enddo
!     (the step is not longer if that takes nobody, or if nobody is light: what is found here for the shortest limit may be above dt in the last bit)
      nt=0
      do k=1,nl
         use(k)=use(k) .and. dtn.gt.dtmin .and. dti(lk(k)).lt.dtn
         if(use(k)) nt=nt+1
      enddo
      if(nt.gt.0) dt=dtn
      s=dth+0.5d0*dt
!     and the light ones for which this change of the velocity, half of it from the step before, is still too long
      do k=1,nl
         if(use(k) .or. .not.near(k)) cycle
         use(k)=tie_soft*dti(lk(k)).lt.s
         if(use(k)) nt=nt+1
      enddo
      if(nt.eq.0) return

!     what the neighbours that are not tied do
      if(allocated(tie_who)) then
         if(size(tie_who).lt.nt) deallocate(tie_who,tie_own,tie_mean,tie_old)
      endif
      if(.not.allocated(tie_who)) allocate(tie_who(nt+100),tie_own(3,nt+100),tie_mean(3,nt+100),tie_old(3,nt+100))
      if(.not.allocated(iplace)) then
         allocate(iplace(nmax))
         iplace=0
      endif
      do k=1,nl
         if(use(k)) iplace(lk(k))=-1
      enddo
      allocate(r(4,nl),c(nl))
      hs=0.5d0*s
      fmost=0.d0
      nr=0
      do k=1,nl
         if(.not.use(k)) cycle
         i=lk(k)
         h2=hp(i)*hp(i)
         l0=1
         if(k.gt.1) l0=np(k-1)+1
         call sums7(k,l0,np(k),i,h2,s7)
         tie_n=tie_n+1
         tie_who(tie_n)=i
         tie_own(:,tie_n)=(/vxdot(i),vydot(i),vzdot(i)/)
         c(k)=0.d0
         rr=0.d0
         if(s7(1).gt.0.d0) then
            c(k)=am(i)/s7(1)
            va=s7(2:4)/s7(1)
            amn=s7(5:7)/s7(1)
         else
!           (all its neighbours are tied themselves: it goes on by itself)
            va=(/vxo(i),vyo(i),vzo(i)/)
            amn=(/vxdot(i),vydot(i),vzdot(i)/)
         endif
!        its acceleration in the step, what is left of its own one, and its velocity among its neighbours in the middle of the change
         f=s*rate(i)
         f=1.d0/(1.d0+f*f)
         tie_mean(1,tie_n)=amn(1)+f*(vxdot(i)-amn(1))
         tie_mean(2,tie_n)=amn(2)+f*(vydot(i)-amn(2))
         tie_mean(3,tie_n)=amn(3)+f*(vzdot(i)-amn(3))
         ex(1)=(((va(1)+s*amn(1))+f*((vxo(i)-va(1))+s*(vxdot(i)-amn(1))))-vxo(i))/s
         ex(2)=(((va(2)+s*amn(2))+f*((vyo(i)-va(2))+s*(vydot(i)-amn(2))))-vyo(i))/s
         ex(3)=(((va(3)+s*amn(3))+f*((vzo(i)-va(3))+s*(vzdot(i)-amn(3))))-vzo(i))/s
         if(s7(1).gt.0.d0) then
            rr(1)=vxdot(i)-ex(1)
            rr(2)=vydot(i)-ex(2)
            rr(3)=vzdot(i)-ex(3)
         endif
         wm(1)=(vxo(i)+hs*ex(1))-(va(1)+hs*amn(1))
         wm(2)=(vyo(i)+hs*ex(2))-(va(2)+hs*amn(2))
         wm(3)=(vzo(i)+hs*ex(3))-(va(3)+hs*amn(3))
!        (the energy of its motion that this takes away)
         r(1:3,k)=rr
         r(4,k)=(rr(1)*wm(1)+rr(2)*wm(2))+rr(3)*wm(3)
         fmost(1)=max(fmost(1),abs(c(k)*rr(1)),abs(c(k)*rr(2)),abs(c(k)*rr(3)))
         fmost(2)=max(fmost(2),abs(c(k)*r(4,k)))
!        (the neighbours read the accelerations of this step: those of the tied ones are written, but nobody takes them)
         vxdot(i)=ex(1)
         vydot(i)=ex(2)
         vzdot(i)=ex(3)
         do l=l0,np(k)
            j=jl(l)
            if(iplace(j).eq.0 .and. .not.u(j).lt.uc(k)) then
               nr=nr+1
               iplace(j)=nr
            endif
         enddo
      enddo

!     what they get from the tied ones, in fixed point: the order of the sums does not matter
      if(fmost(1).gt.1.d-290) then
         do m=1,2
            scal(m)=0.d0
            rscal(m)=0.d0
            if(fmost(m).gt.1.d-290) then
               scal(m)=2.d0**(50-exponent(fmost(m)))
               rscal(m)=1.d0/scal(m)
            endif
         enddo
         allocate(rs(4,nr))
         rs=0_8
         do k=1,nl
            if(.not.use(k)) cycle
            i=lk(k)
            h2=hp(i)*hp(i)
            l0=1
            if(k.gt.1) l0=np(k-1)+1
            do l=l0,np(k)
               j=jl(l)
               if(iplace(j).lt.0 .or. u(j).lt.uc(k)) cycle
               r2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
               wq=1.d0-r2/(4.d0*h2)
               do m=1,4
                  v=(c(k)*wq)*r(m,k)
                  rs(m,iplace(j))=rs(m,iplace(j))+int(v*scal(1+m/4)+sign(0.5d0,v),8)
               enddo
            enddo
         enddo
         if(allocated(tie_by)) then
            if(size(tie_by).lt.nr) deallocate(tie_by,tie_heat)
         endif
         if(.not.allocated(tie_by)) allocate(tie_by(nr+1000),tie_heat(nr+1000))
      endif
      do k=1,nl
         if(.not.use(k)) cycle
         l0=1
         if(k.gt.1) l0=np(k-1)+1
         do l=l0,np(k)
            j=jl(l)
            m=iplace(j)
            if(m.le.0) cycle
            if(allocated(rs)) then
               rr(1)=dble(rs(1,m))*rscal(1)
               rr(2)=dble(rs(2,m))*rscal(1)
               rr(3)=dble(rs(3,m))*rscal(1)
               vxdot(j)=vxdot(j)+rr(1)
               vydot(j)=vydot(j)+rr(2)
               vzdot(j)=vzdot(j)+rr(3)
!              (that energy, less what this gives to its own kinetic energy beyond the work that is counted in it)
               tie_m=tie_m+1
               tie_by(tie_m)=j
               tie_heat(tie_m)=dble(rs(4,m))*rscal(2)-hs*((rr(1)*rr(1)+rr(2)*rr(2))+rr(3)*rr(3))
               udot(j)=udot(j)+tie_heat(tie_m)
            endif
            iplace(j)=0
         enddo
      enddo
      do k=1,nl
         if(use(k)) iplace(lk(k))=0
      enddo
      return
      contains
!     the sums over the neighbours of particle i, jl(l0..l1): 32 side by side, then two by two (the order of the device)
      subroutine sums3(k,l0,l1,i,h2,o)
      integer, intent(in) :: k,l0,l1,i
      real*8, intent(in) :: h2
      real*8, intent(out) :: o(3)
      real*8 q(32,3),r2,wq
      integer l,j,m
      q=0.d0
      do l=l0,l1
         m=mod(l-l0,32)+1
         j=jl(l)
         r2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
         wq=1.d0-r2/(4.d0*h2)
         q(m,1)=q(m,1)+wq
         q(m,2)=q(m,2)+wq*am(j)
         q(m,3)=q(m,3)+(wq*am(j))*u(j)
      enddo
      call pairs(q,3,o)
      end subroutine sums3

      subroutine sums7(k,l0,l1,i,h2,o)
      integer, intent(in) :: k,l0,l1,i
      real*8, intent(in) :: h2
      real*8, intent(out) :: o(7)
      real*8 q(32,7),r2,w
      integer l,j,m
      q=0.d0
      do l=l0,l1
         m=mod(l-l0,32)+1
         j=jl(l)
         if(iplace(j).lt.0 .or. u(j).lt.uc(k)) cycle
         r2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
         w=am(j)*(1.d0-r2/(4.d0*h2))
         q(m,1)=q(m,1)+w
         q(m,2)=q(m,2)+w*vxo(j)
         q(m,3)=q(m,3)+w*vyo(j)
         q(m,4)=q(m,4)+w*vzo(j)
         q(m,5)=q(m,5)+w*vxdot(j)
         q(m,6)=q(m,6)+w*vydot(j)
         q(m,7)=q(m,7)+w*vzdot(j)
      enddo
      call pairs(q,7,o)
      end subroutine sums7

      subroutine pairs(q,nq,o)
      integer, intent(in) :: nq
      real*8, intent(inout) :: q(32,nq)
      real*8, intent(out) :: o(nq)
      integer w,l,m
      w=16
      do while(w.gt.0)
         do l=1,nq
            do m=1,w
               q(m,l)=q(m,l)+q(m+w,l)
            enddo
         enddo
         w=w/2
      enddo
      o(:)=q(1,:)
      end subroutine pairs

      integer function hcell(ix,iy,iz)
      integer, intent(in) :: ix,iy,iz
      integer(8) :: h
      h=int(ix,8)*73856093_8
      h=ieor(h,int(iy,8)*19349663_8)
      h=ieor(h,int(iz,8)*83492791_8)
      hcell=int(iand(h,int(ncell-1,8)))
      end function hcell
      end

!***********************************************************************
!     The end of a step, after tstep: the longer step, made by the device already or here.  sdev: the device goes on by itself, and the arrays of the CPU are not wanted
      subroutine tie_end(sdev)
      use tie_mod
      include 'starsmasher.h'
      logical sdev
      integer nt
      real*8 dtshort
      dtshort=dt
      if(sdev) then
         tie_n=0
         nt=0
         if(tie_dev) then
            dt=tie_devdt
            nt=tie_devn
         endif
      else
         call tie_step
         nt=tie_n
      endif
      tie_dev=.false.
      tie_s(1)=tie_s(1)+1
      if(nt.gt.0) then
         tie_s(2)=tie_s(2)+1
         tie_s(3)=tie_s(3)+nt
         tie_nmax=max(tie_nmax,nt)
      endif
      tie_sum(1)=tie_sum(1)+dt
      tie_sum(2)=tie_sum(2)+dtshort
      if(nt.gt.0 .and. myrank.eq.0) write(69,'(a,es10.3,a,f7.3,a,i0,a)') 'ntie: dt=',dt,' is ',dt/dtshort,&
           ' times the shortest limit; ',nt,' particles go with their neighbours'
      end

!     after the corrector: the next prediction of the velocity of a tied particle is made with what it had in this step (tie_mean: the mean acceleration of its neighbours, and the part of its own that
!     the step has left), whatever nvpred is; and that of the u of its neighbours without the energy that they have got with their part of the force: they get it once
      subroutine tie_after
      use tie_mod
      use velpred_mod, only: vpax,vpay,vpaz,vqax,vqay,vqaz
      include 'starsmasher.h'
      integer k,i
      do k=1,tie_n
         i=tie_who(k)
         vxdot(i)=tie_mean(1,k)
         vydot(i)=tie_mean(2,k)
         vzdot(i)=tie_mean(3,k)
         if(.not.allocated(vpax)) cycle
         tie_old(:,k)=(/vpax(i),vpay(i),vpaz(i)/)
         vpax(i)=tie_mean(1,k)
         vpay(i)=tie_mean(2,k)
         vpaz(i)=tie_mean(3,k)
         vqax(i)=tie_mean(1,k)
         vqay(i)=tie_mean(2,k)
         vqaz(i)=tie_mean(3,k)
      enddo
      do k=1,tie_m
         udot(tie_by(k))=udot(tie_by(k))-tie_heat(k)
      enddo
      tie_m=0
      end

!     after that prediction: the accelerations that are remembered are its own.  (Not if those of before have been forgotten, vp_forget: a run that starts from the file that has just been written has
!     only the mean one)
      subroutine tie_remember
      use tie_mod
      use velpred_mod, only: vp_on,vp_n,vpax,vpay,vpaz,vqax,vqay,vqaz
      include 'starsmasher.h'
      integer k,i
      if(vp_on .and. vp_n.ge.2) then
         do k=1,tie_n
            i=tie_who(k)
            vpax(i)=tie_own(1,k)
            vpay(i)=tie_own(2,k)
            vpaz(i)=tie_own(3,k)
            vqax(i)=tie_old(1,k)
            vqay(i)=tie_old(2,k)
            vqaz(i)=tie_old(3,k)
         enddo
      endif
      tie_n=0
      end

!     the end of the run, or of a part of it: what it did
      subroutine tie_report
      use tie_mod
      include 'starsmasher.h'
      if(myrank.ne.0 .or. tie_s(1).eq.0) return
      write(69,'(a,i0,a,i0,a,f8.2,a,i0,a,f7.3,a)') 'ntie: ',tie_s(1),' steps, ',tie_s(2),&
           ' of them with particles that go with their neighbours, ',dble(tie_s(3))/dble(max(1_8,tie_s(2))),&
           ' in the mean and at most ',tie_nmax,'; the steps were ',tie_sum(1)/max(tie_sum(2),1.d-300),&
           ' times the shortest limit in the mean'
      end
