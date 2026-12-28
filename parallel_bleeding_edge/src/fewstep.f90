!***********************************************************************
!     nfew>0: the few particles with the shortest limits make short steps of their own, and all the others and the gravity one long step.
!
!     In a collision the step of all the particles is set by a few of them: hot ones where the stars touch, light ones that fall into a star, the centre of the smaller star.  With nfew these
!     particles (F below, at most about nfew of them) make several short steps between x(n) and x(n+1), and the others one step that is up to fewratio times as long as the shortest limit: it is
!     the shortest limit of those that are not in F.
!
!     What makes it safe: everything that the pairs of F (those with at least one particle of F) exchange is made with the short steps, on both sides of each pair, so that the momentum and, with
!     nheatbal=1, the sum of the kinetic and the internal energy are kept to the last digits, as they are with one step for all.  The particles of F and those around them are called the cluster.
!
!     The kick at x(n) goes from the middle of the step before to the middle of the next one.  For the pairs of F of the interval before (after) it is half of the last (first) short step there:
!     with A the acceleration that the pairs of F give, prev and now for the two intervals, T1 and T2 the two halves of the long steps, it is
!
!        dv = T1*(a-Aprev) + dlast/2*Aprev + T2*(a-Anow) + dfirst/2*Anow,
!
!     and the same for du (few_kick).  What the cluster gets besides, the long force (the gravity and the pairs without F), is not a kick for it but a constant acceleration in the short steps, that
!     of x(n); at x(n+1) it gets half of the interval times what has changed.  (As a kick it made the particles of the cluster swing against the pairs of F, and the viscosity took energy from that
!     in every interval.)  The work of its part that comes from pairs is added up in the short steps and paid by the heat once, with the kick at x(n+1): paid in every short step it left a light
!     and cold particle without heat, although most of it comes back with that kick.
!
!     Who is in F: those whose limit (tie_limit, that of dtlimit.inc) is below the long step; and
!      - those that swing among their neighbours faster than one over the long step.  The limit of a particle has its own kernel and pressure in it, not those of its neighbours: a light particle
!        among heavier ones, whose smoothing lengths change as it comes and goes, is accelerated by the ratio of the masses more than they are (few_stiff).  The short steps follow the fastest swing;
!      - those that a particle with a limit below a quarter of the long step is near to, or comes near to in the interval (few_meet): the steps of two particles that act on each other should
!        not differ by more than a factor of 4 (Saitoh and Makino 2009).  At most one in 64 of nfew particles may have a limit as short as that, the long step is shorter if there are more.
!     The long step is the (nfew+1)-th shortest limit (the lower edge of a bin of 1/64 of an octave, so that the device finds the same), and it is made only if it is 1.2 times the shortest one.
!
!     In the short steps the particles of F have their own smoothing lengths, densities and pressures at every place.  Those around them keep the smoothing length and the factors of x(n), but their
!     pressure goes with their internal energy, and with the density that the particles of F make: a light particle that a heavier one comes near to would have a pressure over rho**2 that is too large
!     by the ratio of their masses without it, and be thrown out.  (That density does not fall when those of F go away: the smoothing length does not grow either.)  And the Omega that the part of
!     the smoothing length in the force of a pair is divided by goes with F too, and does not fall either: it is small for a particle with few neighbors where their count changes with h, and one of
!     F that comes there would be pushed, and push it, by that much too hard.
!
!     The step in which a checkpoint is made or the run ends is a usual one, for all the particles.  So is the one of a file, and a long step ends before its time (few_until), where the CPUs end the
!     step for it.  The GPU makes the file from what it holds, as if the run went on with the usual step, and goes on with the long one: the files do not change the run (gi_file in gpusph.f90), unless
!     they are closer together than four long steps: then these are cut there too.
!
!     It is for one process, nheatbal=1, nav=3, hfloor=0 and no relaxation (main.f); with a point particle all the steps are usual ones.  On the GPU it needs the settings with which the particles
!     stay there (those of nfast=1); the kernels k_few_* of SPHgrav_lib2/sph_gpu.cu make what the routines of this file make on the CPUs (ngpusph=0).  All the sums that the threads share are made
!     in fixed point, so that the bits do not depend on their number.
!***********************************************************************
      module few_mod
      implicit none
!     a short step is at most few_cour times the shortest limit in F; a long step is made if it is few_gain times the usual one; how much the steps of two particles that act on each other may differ
      real*8, parameter :: few_cour=0.5d0,few_gain=1.2d0,few_near=4.d0
!     nfew=-1: from how many particles on
      integer, parameter :: few_least=500000
!     up to how many particles make short steps (nfew; 0: off), and whether the device makes them
      integer, save :: few_most=0
      logical, save :: few_card=.false.

!     on the device (gi_few_cb in gpusph.f90, gpu_sph_int_few): it goes on by itself with the long step few_ddt, in which few_dnf particles make short ones (few_ddev); there were short steps in
!     the interval that ends now (few_dold), and the CPU has to end the step that follows (few_dcpu)
      logical, save :: few_ddev=.false.,few_dold=.false.,few_dcpu=.false.
!     the device has made the forces of this step (gpusph_forces)
      logical, save :: few_dfrc=.false.
      integer, save :: few_dnf=0
      real*8, save :: few_ddt=0.d0

!     F for the interval that begins now (few_mark=1, few_nf of them) and for the one before (few_old, few_was); the shortest limit, and one over the time of the fastest swing if that is shorter
      integer, save :: few_nf=0
      integer, allocatable, save :: few_mark(:),few_old(:)
      logical, save :: few_was=.false.
      real*8, save :: few_dtmin=0.d0,few_swing=0.d0
!     the cluster: its particles (those of F first, few_na in all), the place of a particle in it, and the lists of the pairs of F: those of the k-th one are few_cl(few_fst(k)+1..few_fst(k+1))
      integer, save :: few_na=0
      integer, allocatable, save :: few_id(:),few_pl(:),few_cl(:),few_fst(:)
!     the accelerations and du/dt that the pairs of F give at x(n), for F of the next interval and of the last one, and the v, du/dt and u of all the forces of x(n)
      real*8, allocatable, save :: few_an(:,:),few_ap(:,:),few_un(:),few_up(:),few_vs(:,:),few_ud(:),few_u0(:)
!     the long force that the cluster of the last interval had (few_lw=1): the gravity, the acceleration and du/dt of the pairs without F, the velocity they were made with, the work not paid yet
      integer, allocatable, save :: few_lw(:)
      real*8, allocatable, save :: few_go(:,:),few_lp(:,:),few_lq(:),few_lv(:,:),few_le(:)
!     how fast the gravity of the cluster changed in the last interval
      real*8, allocatable, save :: few_dg(:,:)
!     the first and the last short step; the cluster at the end of the interval, that the next step begins with (few_end)
      real*8, save :: few_first=0.d0,few_last=0.d0
      logical, save :: few_end=.false.
      real*8, allocatable, save :: few_x(:,:),few_v(:,:),few_u(:),few_vp(:,:),few_us(:),few_h(:)

!     for the log: the steps, those with short ones, the sums of F, of the cluster, of the short steps; how often the rule for u was needed in a long and in a short step; the sums of the steps and
!     of the shortest limits
      integer(8), save :: few_n(7)=0_8
      real*8, save :: few_sum(2)=0.d0

!     sums that do not depend on the order in which the threads add to them: w(1) counts units of 2**-24, w(2) of 2**-52
      real*8, parameter :: few_hi=16777216.d0,few_lo=4503599627370496.d0
      logical, save :: few_odd=.false.                 ! a number was not finite, or far too large
      contains
      subroutine few_put(w,v)
      integer(8) w(2),k
      real*8, intent(in) :: v
      real*8 r
      if(.not.abs(v).lt.1.d11) then
!$omp atomic write
         few_odd=.true.
         return
      endif
      r=v
      if(abs(v).ge.0.5d0) then
         k=nint(v*few_hi,8)
         r=v-dble(k)/few_hi
!$omp atomic
         w(1)=w(1)+k
      endif
      k=nint(r*few_lo,8)
!$omp atomic
      w(2)=w(2)+k
      end subroutine few_put

      real*8 function few_got(w)
      integer(8), intent(in) :: w(2)
      few_got=dble(w(1))/few_hi+dble(w(2))/few_lo
      end function few_got

!     u after a change by d: it cannot become negative (rule 1 of heatbal.f90)
      real*8 function few_heat(u,d)
      real*8, intent(in) :: u,d
      few_heat=u+d
      if(few_heat.lt.0.5d0*u) few_heat=0.25d0*u*u/(u-few_heat)
      end function few_heat
      end module few_mod

!***********************************************************************
!     the start of a run: can nfew be used here, and by whom (main.f)
      subroutine few_begin
      use few_mod
      include 'starsmasher.h'
      logical ok,card
      integer iu
      few_most=0
      few_card=.false.
      if(nfew.eq.0) return
      ok=nheatbal.eq.1 .and. nintvar.eq.2 .and. nrelax.eq.0 .and. nav.eq.3 .and. nblock.eq.0 .and. nprocs.eq.1 .and.&
           hfloor.eq.0.d0 .and. cn2.ge.1.d29 .and. cn4.ge.1.d29 .and. .not.dtforce.gt.0.d0 .and. nstartramp.ne.1 .and. .not.periodic
      card=ngpusph.eq.7 .and. ngpusphprec.eq.2 .and. ngravdevtree.eq.1 .and. ngravtree.eq.2 .and. ngravoverlap.ne.0 .and.&
           neos.eq.1 .and. ngr.ne.0 .and. ngpuperrank.eq.1
!     -1: only on a GPU, and with so many particles that the short steps take a small part of the time.  (With few of them there is little to gain, and the energy, which moves by some 1e-5 with the steps
!     of all, by some 1e-4 or, where stars merge, 1e-3)
      if(nfew.eq.-1) then
         nfew=0
         if(ok .and. card .and. n.ge.few_least) nfew=-85
         if(nfew.eq.0) then
            if(myrank.eq.0) write(69,'(a,i0,a)') 'nfew=-1: nfew=0 (it is -85 for one process with one GPU and at least ',few_least,&
                 ' particles)'
            return
         endif
      endif
      if(ok .and. (card .or. ngpusph.eq.0)) then
         few_card=card
         few_most=nfew
         if(nfew.lt.0) few_most=max(64,n/(-nfew))
         if(myrank.eq.0) write(69,'(a,i0,a,f5.2,a)') 'nfew: up to about ',few_most,&
              ' particles make short steps where they ask for them, and the step of the others is up to ',fewratio,' times as long'
         if(ntie.gt.0 .and. myrank.eq.0) write(69,'(a)') 'nfew: ntie=0 (the light particles that ntie is about make short steps)'
         ntie=0
      else
         nfew=0
         if(myrank.ne.0) return
         do iu=6,69,63
            if(.not.ok) then
               write(iu,'(2a)') 'nfew is only for one process, nheatbal=1, nintvar=2, nav=3 and hfloor=0, without a relaxation, ',&
                    'block steps, a periodic box, cn2, cn4, dtforce and nstartramp: nfew=0'
            else
               write(iu,'(2a)') 'nfew needs the forces on the CPUs (ngpusph=0), or on one GPU ngpusph=7, ngpusphprec=2, ',&
                    'ngravdevtree=1, ngravtree=2 and neos=1 (nfast=1 sets them): nfew=0'
            endif
         enddo
      endif
      end

!     the memory of all this
      subroutine few_room
      use few_mod
      include 'starsmasher.h'
      if(allocated(few_mark)) return
      allocate(few_mark(nmax),few_old(nmax),few_id(nmax),few_pl(nmax),few_fst(nmax+1),few_cl(0))
      allocate(few_an(3,nmax),few_ap(3,nmax),few_un(nmax),few_up(nmax),few_vs(3,nmax),few_ud(nmax),few_u0(nmax))
      allocate(few_lw(nmax),few_go(3,nmax),few_lp(3,nmax),few_lq(nmax),few_lv(3,nmax),few_le(nmax),few_dg(3,nmax))
      allocate(few_x(3,nmax),few_v(3,nmax),few_u(nmax),few_vp(3,nmax),few_us(nmax),few_h(nmax))
      few_mark=0
      few_pl=0
      few_lw=0
      few_le=0.d0
      end

!***********************************************************************
!     After tstep: the step for all but the particles of F.  sdev: the device has gone on by itself; wanted (gi_wanted in gpusph.f90): is a step that ends at this time to be a usual one?
      subroutine few_choose(sdev,wanted)
      use few_mod
      use tie_mod, only: tie_rate,tie_limit
      include 'starsmasher.h'
      logical sdev
      logical, external :: wanted
      real*8 uijmax(nmax)
      common/uijmax/ uijmax
      real*8, external :: few_until,few_kth
      real*8, allocatable, save :: dl(:),s(:)
      real*8 dtn,dtl,dtshort
      integer i
      dtshort=dt
      if(few_card) then
         call few_after(sdev)
      else
         call few_room
         if(.not.allocated(dl)) allocate(dl(nmax),s(nmax))
         few_old(1:n)=few_mark(1:n)
         few_was=few_nf.gt.0
         few_mark(1:n)=0
         few_nf=0
         few_dtmin=dt
         few_swing=0.d0
         if(dth.gt.0.d0 .and. .not.wanted(t+0.5d0*dt)) then
!$omp parallel do schedule(static) private(i)
            do i=1,n
               dl(i)=0.d0
               if(u(i).ne.0.d0) dl(i)=tie_limit(tie_rate(cn1,hp(i),vx(i),vy(i),vz(i),uijmax(i)),cn3,u(i),udot(i))
            enddo
!           (not with a point mass, dl=0)
            if(abs(minval(dl(1:n))-dt).le.1.d-9*dt) then
               call few_stiff(s,dt**4)
               few_swing=sqrt(sqrt(maxval(s(1:n))))
               if(few_swing*1.001d0*dt.le.1.d0) few_swing=0.d0
               do i=1,n
                  if(s(i).gt.0.d0) dl(i)=min(dl(i),max(1.d0/sqrt(sqrt(s(i))),1.001d0*dt))
               enddo
               s(1:n)=dl(1:n)
               dtn=min(few_kth(s,n,min(few_most,n-1)+1),fewratio*dt)
               s(1:n)=dl(1:n)
               dtn=min(dtn,few_near*few_kth(s,n,min(max(8,few_most/64),n-1)+1))
!              (F is that of dtn, and the step may be shorter)
               dtl=min(dtn,few_until(dt,0.d0))
               if(dtl.gt.few_gain*dt .and. .not.wanted(t+0.5d0*dtl)) then
                  do i=1,n
                     if(dl(i).lt.dtn) few_mark(i)=1
                  enddo
                  call few_meet(dl,dtn)
                  few_nf=sum(few_mark(1:n))
                  dt=dtl
                  few_n(2)=few_n(2)+1
                  few_n(3)=few_n(3)+few_nf
               endif
            endif
         endif
      endif
      few_n(1)=few_n(1)+1
      few_sum(1)=few_sum(1)+dt
      few_sum(2)=few_sum(2)+dtshort
      if(dt.gt.dtshort .and. myrank.eq.0) write(69,'(a,es10.3,a,f6.2,a,i0,a)') 'nfew: dt=',dt,' is ',dt/dtshort,&
           ' times the shortest limit: ',merge(few_dnf,few_nf,few_card),' particles make shorter steps'
      end

!     how long a step can be from x(n) on (t, where the usual step is d), so that the usual one behind it is the first to end after the time of the next file, or of the end of the run.  g>0: the GPU
!     makes the files, that of this step too, and wants a step of the length g.  It may go over the time of a file, which is then written at its end, if the files are at least four such steps apart: a
!     file is late by a quarter of dtout at most, and none is left out (output writes one for each step)
      real*8 function few_until(d,g)
      include 'starsmasher.h'
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,reentryfactor
      real*8 d,g,tw
      integer k
      tw=min(tf,abs(tjumpahead))
      k=nout
      if(g.gt.0.d0 .and. t+0.5d0*d.ge.dble(nout)*dtout) k=nout+1
      if(dtout.gt.0.d0 .and. (g.le.0.d0 .or. dtout.lt.4.d0*g)) tw=min(tw,dble(k)*dtout)
      few_until=tw-t-0.25d0*d
      end

!     the k-th smallest of a(1..m), and of that the lower edge of its bin (tie_bin); a is put in another order
      real*8 function few_kth(a,m,k)
      use tie_mod, only: tie_bin,tie_edge
      implicit none
      integer m,k,l,r,i,j
      real*8 a(m),p,w
      l=1
      r=m
      do while(l.lt.r)
         p=a(k)
         i=l
         j=r
         do while(i.le.j)
            do while(a(i).lt.p)
               i=i+1
            enddo
            do while(p.lt.a(j))
               j=j-1
            enddo
            if(i.le.j) then
               w=a(i)
               a(i)=a(j)
               a(j)=w
               i=i+1
               j=j-1
            endif
         enddo
         if(j.lt.k) l=i
         if(k.lt.i) r=j
      enddo
      few_kth=tie_edge(tie_bin(a(k)))
      end

!     how fast each particle swings among its neighbours if they stay where they are: st is sc times the sum of k**2, k the curvature along the line of the two of what each neighbour gives it with
!     its own kernel.  The largest frequency is the fourth root of that sum, within 0.8 to 1.2 (compared with the whole matrix)
      subroutine few_stiff(st,sc)
      use few_mod, only: few_put,few_got
      include 'starsmasher.h'
      real*8 st(*),sc
      integer(8), allocatable, save :: w(:,:)
      integer i,j,in
      real*8 r2,h2,k,uq,cw,cg
      real*8, external :: few_slope
      if(.not.allocated(w)) allocate(w(2,nmax))
!$omp parallel do schedule(static) private(i)
      do i=1,n
         w(:,i)=0_8
      enddo
!$omp parallel do schedule(dynamic,64) private(i,j,in,r2,h2,k,uq,cw,cg)
      do i=1,n
         if(u(i).eq.0.d0) cycle
         h2=hp(i)**2
         cw=am(i)*por2(i)/(hp(i)*h2*h2)
         cg=por2(i)*bonet_omega(i)
         if(ngr.ne.0) cg=cg+0.5d0*bonet_psi(i)
         cg=-am(i)*cg/(bonet_0mega(i)*h2)
         do in=1,nn(i)
            j=list(first(i)+in)
            if(j.eq.i .or. u(j).eq.0.d0) cycle
            r2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
            if(r2.ge.4.d0*h2 .or. r2.eq.0.d0) cycle
            uq=sqrt(r2)/hp(i)
            k=cw*few_slope(dwtab,uq)+cg/am(j)*few_slope(dgtab,uq)
            call few_put(w(1,j),min(1.d9,k*k*sc))
         enddo
      enddo
!$omp parallel do schedule(static) private(i)
      do i=1,n
         st(i)=few_got(w(:,i))/sc
      enddo
      end

!     d(uq f)/d(uq) of a table f(uq**2)
      real*8 function few_slope(tab,uq)
      include 'starsmasher.h'
      real*8 tab(*),uq,a,b,xq,fa,fb
      integer it
      a=max(0.d0,uq-0.005d0)
      b=min(2.d0,uq+0.005d0)
      xq=ctab*a*a
      it=int(xq)+1
      fa=a*(tab(it)+(xq-dble(it-1))*(tab(it+1)-tab(it)))
      xq=ctab*b*b
      it=min(int(xq)+1,ntab)
      fb=b*(tab(it)+(xq-dble(it-1))*(tab(it+1)-tab(it)))
      few_slope=(fb-fa)/(b-a)
      end

!     those that a particle with a limit l below d/few_near is near to, or comes near to in the time d if both go on as they are, are in F too
      subroutine few_meet(l,d)
      use few_mod
      include 'starsmasher.h'
      real*8 l(nmax),d
      integer i,j,k,nv
      integer, allocatable :: iv(:)
      real*8 dx,dy,dz,ux,uy,uz,s,far
!     (a hair less than the quarter: where the step is four times the shortest limit the particle that has this one is not to be there or not by the last bit of a number)
      far=d/few_near*(1.d0-1.d-9)
      nv=0
      do i=1,n
         if(few_mark(i).eq.1 .and. l(i).lt.far) nv=nv+1
      enddo
      if(nv.eq.0) return
      allocate(iv(nv))
      nv=0
      do i=1,n
         if(few_mark(i).eq.1 .and. l(i).lt.far) then
            nv=nv+1
            iv(nv)=i
         endif
      enddo
!$omp parallel do schedule(static) private(i,j,k,dx,dy,dz,ux,uy,uz,s)
      do i=1,n
         if(u(i).eq.0.d0 .or. few_mark(i).eq.1) cycle
         do k=1,nv
            j=iv(k)
            dx=x(i)-x(j)
            dy=y(i)-y(j)
            dz=z(i)-z(j)
            ux=vx(i)-vx(j)
            uy=vy(i)-vy(j)
            uz=vz(i)-vz(j)
            s=min(d,max(0.d0,-(dx*ux+dy*uy+dz*uz)/max(ux*ux+uy*uy+uz*uz,1.d-300)))
            if((dx+s*ux)**2+(dy+s*uy)**2+(dz+s*uz)**2.lt.4.d0*max(hp(i),hp(j))**2) then
               few_mark(i)=1
               exit
            endif
         enddo
      enddo
      end

!***********************************************************************
!     Before the corrector (and hb_heat): what the pairs of F give at x(n), and what the corrector will write over
      subroutine few_sums
      use few_mod
      include 'starsmasher.h'
      integer i
      if(few_card) then
         if(few_dcpu) call few_fetch
         return
      endif
      if(few_was) then
         call few_pairs(few_old,few_ap,few_up)
      else
         few_ap(:,1:n)=0.d0
         few_up(1:n)=0.d0
      endif
      if(few_nf.gt.0) then
         call few_pairs(few_mark,few_an,few_un)
      else
         few_an(:,1:n)=0.d0
         few_un(1:n)=0.d0
      endif
      do i=1,n
         few_vs(1,i)=vx(i)
         few_vs(2,i)=vy(i)
         few_vs(3,i)=vz(i)
         few_ud(i)=udot(i)
         few_u0(i)=u(i)
      enddo
      end

!     the CPU ends a step after an interval in which the device has made short steps: what few_kick needs of that interval
      subroutine few_fetch
      use few_mod
      include 'starsmasher.h'
      integer, allocatable, save :: who(:)
      real*8, allocatable, save :: p(:,:),pl(:,:)
      integer i,k,m,made
      call few_room
      if(.not.allocated(who)) allocate(who(nmax),p(4,nmax),pl(14,nmax))
!     (who: with a minus the particles that made the short steps)
      call gpu_sph_few_old(nmax,m,who,p,pl,few_last,made)
      few_old(1:n)=0
      do k=1,m
         if(who(k).lt.0) few_old(-who(k))=1
      enddo
      few_lw(1:n)=0
      if(made.eq.1) then
         few_ap(:,1:n)=0.d0
         few_up(1:n)=0.d0
         do k=1,m
            i=abs(who(k))
            few_ap(:,i)=p(1:3,k)
            few_up(i)=p(4,k)
         enddo
      else
!        (the device has not made the sums of their pairs: it was not to go on by itself in this step, or it has had an error)
         call gpu_sph_bring
         call few_lists
         call few_pairs(few_old,few_ap,few_up)
      endif
      few_an(:,1:n)=0.d0
      few_un(1:n)=0.d0
      do k=1,m
         i=abs(who(k))
         few_lw(i)=1
         few_lp(:,i)=pl(1:3,k)
         few_go(:,i)=pl(4:6,k)
         few_lv(:,i)=pl(7:9,k)
         few_lq(i)=pl(10,k)
         few_le(i)=pl(14,k)
      enddo
      do i=1,n
         few_vs(1,i)=vx(i)
         few_vs(2,i)=vy(i)
         few_vs(3,i)=vz(i)
         few_ud(i)=udot(i)
      enddo
      few_was=.true.
      few_nf=0
      end

!     the accelerations and du/dt that the pairs of the particles with mark=1 give at x(n), with the numbers that uvdots had
      subroutine few_pairs(mark,ac,ud)
      use few_mod, only: few_put,few_got,few_dfrc
      include 'starsmasher.h'
      integer(8), allocatable, save :: w(:,:,:)
      integer mark(*)
      real*8 ac(3,*),ud(*)
      integer i,j,in
      real*8 cx,cy,cz,dv,fb,ci,w0,o(3)
      logical got
      if(.not.allocated(w)) allocate(w(2,3,nmax))
!$omp parallel do schedule(static) private(i)
      do i=1,n
         w(:,:,i)=0_8
         ud(i)=0.d0
      enddo
!$omp parallel do schedule(dynamic,64) private(i,j,in,cx,cy,cz,dv,fb,ci,w0,o,got)
      do i=1,n
         if(u(i).eq.0.d0) cycle
         got=.false.
         do in=1,nn(i)
            j=list(first(i)+in)
            if(j.eq.i .or. u(j).eq.0.d0) cycle
            if(mark(i).eq.0 .and. mark(j).eq.0) cycle
            if(.not.got) then
               call getderivs(i,cx,cy,cz,dv)
               ci=sqrt(gam*por2(i)*rho(i))
               fb=abs(dv)/(abs(dv)+sqrt(cx**2+cy**2+cz**2)+0.00001d0*ci/hp(i))
!              (OM0_LEAST of sph_gpu.cu: the forces of the device have no part of the smoothing length there)
               w0=bonet_omega(i)
               if(few_dfrc .and. abs(bonet_0mega(i)*hp(i)).lt.1.d-4) w0=0.d0
               got=.true.
            endif
            call few_term(x(i)-x(j),y(i)-y(j),z(i)-z(j),vx(i)-vx(j),vy(i)-vy(j),vz(i)-vz(j),&
                 hp(i),por2(i),ci,fb,w0,bonet_0mega(i),am(j),o)
            call few_put(w(1,1,i),o(1)*(x(i)-x(j))*(-am(j)))
            call few_put(w(1,2,i),o(1)*(y(i)-y(j))*(-am(j)))
            call few_put(w(1,3,i),o(1)*(z(i)-z(j))*(-am(j)))
            call few_put(w(1,1,j),o(1)*(x(i)-x(j))*am(i))
            call few_put(w(1,2,j),o(1)*(y(i)-y(j))*am(i))
            call few_put(w(1,3,j),o(1)*(z(i)-z(j))*am(i))
            ud(i)=ud(i)+o(2)
         enddo
      enddo
!$omp parallel do schedule(static) private(i,j)
      do i=1,n
         do j=1,3
            ac(j,i)=few_got(w(:,j,i))
         enddo
      enddo
      end

!     the term of a particle (its own kernel, as in uvdots) on a neighbour of the mass amj: o(1) the force over dx (without the masses), o(2) du/dt of the particle, o(3) the viscosity
      subroutine few_term(dx,dy,dz,dvx,dvy,dvz,hi,p2,ci,fb,om,om0,amj,o)
      include 'starsmasher.h'
      real*8 dx,dy,dz,dvx,dvy,dvz,hi,p2,ci,fb,om,om0,amj,o(3)
      real*8 r2,h2,xq,fq,dw,dg,divin,ub,pij,cs
      integer it
      o=0.d0
      h2=hi*hi
      r2=dx*dx+dy*dy+dz*dz
      if(.not.r2.lt.4.d0*h2) return
      xq=ctab*r2/h2
      it=int(xq)+1
      fq=xq-dble(it-1)
      dw=(dwtab(it)+fq*(dwtab(it+1)-dwtab(it)))/(hi*h2*h2)
      dg=(dgtab(it)+fq*(dgtab(it+1)-dgtab(it)))/h2
      divin=dx*dvx+dy*dvy+dz*dvz
      pij=0.d0
      if(divin.lt.0.d0 .and. r2.gt.0.d0) then
         ub=divin/(ci*sqrt(r2))*fb
         pij=p2*(-2.d0*alpha+2.d0*beta*ub)*ub
      endif
      cs=p2*(-om/(om0*amj)*dg+dw)+0.5d0*pij*dw
      o(1)=cs
      o(2)=amj*cs*divin
      o(3)=pij
      end

!***********************************************************************
!     After the corrector: the kick of the particles that have a pair of F before or after x(n), and the interval with the short steps
      subroutine few_kick(dthnew)
      use few_mod
      use heatbal_mod
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 dthnew,w1,w2,s,ah(3),aj(3),dv(3),e,c,w,g(3),lp(3)
      integer i,k
      few_end=.false.
      if(few_card .and. .not.few_dcpu) return
      if(.not.few_was .and. few_nf.eq.0) return
      few_first=0.d0
      if(few_nf.gt.0) few_first=dt/max(ceiling(dt/(few_cour*few_dtmin)),ceiling(dt*few_swing))
!     (what a pair of F has instead of the usual half: the difference)
      w1=0.5d0*few_last-dth
      w2=0.5d0*few_first-dthnew
      if(.not.few_was) w1=0.d0
      if(few_nf.eq.0) w2=0.d0
      s=dth+dthnew
      call few_list
!$omp parallel do schedule(static) private(i,ah,aj,dv,w,e,c,g,lp)
      do i=1,n
         if(u(i).eq.0.d0) cycle
         if(few_lw(i).eq.0 .and. few_pl(i).eq.0 .and. all(few_ap(:,i).eq.0.d0) .and. few_up(i).eq.0.d0) cycle
!        (hbx.. of heatbal.f90: the acceleration without the gravity)
         ah=(/hbx(i),hby(i),hbz(i)/)
         g=(/vxdot(i),vydot(i),vzdot(i)/)-ah
         aj=s*ah+w1*few_ap(:,i)
         if(few_pl(i).gt.0) aj=aj+w2*ah
         dv=aj+s*g
         lp=0.d0
         if(few_lw(i).eq.1) lp=w1*few_lp(:,i)
         dv=dv+lp
         if(few_lw(i).eq.1) dv=dv+w1*few_go(:,i)
         if(few_pl(i).gt.0) dv=dv+w2*g
         vx(i)=vxo(i)+dv(1)
         vy(i)=vyo(i)+dv(2)
         vz(i)=vzo(i)+dv(3)
         c=0.d0
         if(few_lw(i).eq.1) c=w1*few_lq(i)
         if(few_pl(i).gt.0) c=c+w2*(few_ud(i)-few_un(i))
         c=(c+(w1*few_up(i)+w2*few_un(i)))/s
         w=uo(i)+s*(few_ud(i)+c)
         if(w.lt.0.5d0*uo(i)) w=0.25d0*uo(i)*uo(i)/(uo(i)-w)
!        the heat pays for the work of the pairs (heatbal.f90), and for that of the constant part of the short steps
         e=aj(1)*(vxo(i)+0.5d0*dv(1)-few_vs(1,i))+aj(2)*(vyo(i)+0.5d0*dv(2)-few_vs(2,i))+aj(3)*(vzo(i)+0.5d0*dv(3)-few_vs(3,i))
         if(few_lw(i).eq.1) e=e+lp(1)*(vxo(i)+0.5d0*dv(1)-few_lv(1,i))+lp(2)*(vyo(i)+0.5d0*dv(2)-few_lv(2,i))+&
              lp(3)*(vzo(i)+0.5d0*dv(3)-few_lv(3,i))
         if(few_lw(i).eq.1) e=e+few_le(i)
         if(e.gt.0.5d0*w) then
            e=0.5d0*w
!$omp atomic
            few_n(6)=few_n(6)+1
         endif
         u(i)=w-e
!        (what the next prediction of u goes on with, as on the device: without what comes only once.  hb_heat has taken this particle for one that gets the whole kick of its acceleration)
         udot(i)=(u(i)-uo(i))/s-c
      enddo
!     what the interval that begins now needs of the long force
      do k=1,few_na
         i=few_id(k)
         g=(/vxdot(i)-hbx(i),vydot(i)-hby(i),vzdot(i)-hbz(i)/)
!        (not more than the change itself: the next step can be much longer than the last one)
         few_dg(:,i)=0.d0
         if(few_lw(i).eq.1) few_dg(:,i)=(g-few_go(:,i))/(2.d0*max(dth,dthnew))
         few_go(:,i)=g
         few_lp(:,i)=(/hbx(i),hby(i),hbz(i)/)-few_an(:,i)
         few_lq(i)=few_ud(i)-few_un(i)
         few_lv(:,i)=few_vs(:,i)
      enddo
      few_lw(1:n)=0
      do k=1,few_na
         few_pl(few_id(k))=0
         few_lw(few_id(k))=1
      enddo
      if(few_nf.gt.0) call few_inner(dthnew)
      end

!     the cluster: F, and the particles that can be in a pair with one of them in the interval
      subroutine few_list
      use few_mod
      include 'starsmasher.h'
      integer i,j,l
      few_na=0
      if(few_nf.eq.0) return
      do i=1,n
         if(few_mark(i).eq.1) then
            few_na=few_na+1
            few_id(few_na)=i
            few_pl(i)=few_na
         endif
      enddo
      call few_find
      do l=1,few_fst(few_nf+1)
         j=few_cl(l)
         if(few_pl(j).eq.0) then
            few_na=few_na+1
            few_id(few_na)=j
            few_pl(j)=few_na
         endif
         few_cl(l)=few_pl(j)
      enddo
      few_n(4)=few_n(4)+few_na
      end

!     the particles within 2.3 of the larger smoothing length of the k-th one of F, or that can come as near as that in the interval: few_cl(few_fst(k)+1..few_fst(k+1)), in the order of their
!     numbers whatever the number of threads is (each thread has the next part of the particles)
      subroutine few_find
      use few_mod
      use omp_utils
      include 'starsmasher.h'
      integer, parameter :: ncell=2**18
      integer, allocatable, save :: head(:)
      type few_pair
         integer :: n=0
         integer, allocatable :: k(:),j(:)
      end type few_pair
      type(few_pair), allocatable :: p(:)
      integer, allocatable :: nxt(:),who(:),np(:)
      integer nf,i,j,k,l,e,ic,jx,jy,jz,ix,iy,iz,nth,ith
      real*8 hm,vm,cell,lo3(3),hi3(3),rj
      nf=few_nf
      if(.not.allocated(head)) allocate(head(0:ncell-1))
      hm=0.d0
      vm=0.d0
      lo3=1.d300
      hi3=-1.d300
      do k=1,nf
         i=few_id(k)
         hm=max(hm,hp(i))
         vm=max(vm,sqrt(vx(i)**2+vy(i)**2+vz(i)**2))
         lo3=min(lo3,(/x(i),y(i),z(i)/))
         hi3=max(hi3,(/x(i),y(i),z(i)/))
      enddo
!     F in cells, each particle in the 27 around its own
      cell=2.3d0*1.3d0*hm+2.d0*vm*dt
      allocate(nxt(27*nf),who(27*nf),np(nf+1))
      head=0
      e=0
      do k=1,nf
         i=few_id(k)
         ix=floor((x(i)-lo3(1))/cell)
         iy=floor((y(i)-lo3(2))/cell)
         iz=floor((z(i)-lo3(3))/cell)
         do jz=iz-1,iz+1
            do jy=iy-1,iy+1
               do jx=ix-1,ix+1
                  ic=fcell(jx,jy,jz)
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
      nth=max_threads()
      allocate(p(0:nth-1))
!$omp parallel private(ith,j,rj,e,k)
      ith=thread_id()
      allocate(p(ith)%k(4096),p(ith)%j(4096))
!$omp do schedule(static)
      do j=1,n
         if(u(j).eq.0.d0) cycle
         rj=2.3d0*max(hp(j),hm)+(vm+sqrt(vx(j)**2+vy(j)**2+vz(j)**2))*dt
         if(x(j).lt.lo3(1)-rj .or. y(j).lt.lo3(2)-rj .or. z(j).lt.lo3(3)-rj) cycle
         if(x(j).gt.hi3(1)+rj .or. y(j).gt.hi3(2)+rj .or. z(j).gt.hi3(3)+rj) cycle
         if(rj.gt.cell) then
            do k=1,nf
               call look(k,j,p(ith))
            enddo
         else
            e=head(fcell(floor((x(j)-lo3(1))/cell),floor((y(j)-lo3(2))/cell),floor((z(j)-lo3(3))/cell)))
            do while(e.ne.0)
               call look(who(e),j,p(ith))
               e=nxt(e)
            enddo
         endif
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
      do k=1,nf
         np(k+1)=np(k+1)+np(k)
      enddo
      few_fst(1:nf+1)=np(1:nf+1)
      if(np(nf+1).gt.size(few_cl)) then
         deallocate(few_cl)
         allocate(few_cl(np(nf+1)+np(nf+1)/4))
      endif
      do ith=0,nth-1
         if(.not.allocated(p(ith)%k)) cycle
         do l=1,p(ith)%n
            k=p(ith)%k(l)
            np(k)=np(k)+1
            few_cl(np(k))=p(ith)%j(l)
         enddo
      enddo
      return
      contains
      subroutine look(k,j,o)
      integer, intent(in) :: k,j
      type(few_pair) :: o
      integer, allocatable :: a(:)
      integer i,m
      real*8 r2,reach
      i=few_id(k)
      if(i.eq.j) return
      r2=(x(i)-x(j))**2+(y(i)-y(j))**2+(z(i)-z(j))**2
      reach=2.3d0*max(hp(i),hp(j))+sqrt((vx(i)-vx(j))**2+(vy(i)-vy(j))**2+(vz(i)-vz(j))**2)*dt
      if(r2.ge.reach*reach) return
      if(o%n.eq.size(o%k)) then
         m=2*o%n
         allocate(a(m))
         a(1:o%n)=o%k(1:o%n)
         call move_alloc(a,o%k)
         allocate(a(m))
         a(1:o%n)=o%j(1:o%n)
         call move_alloc(a,o%j)
      endif
      o%n=o%n+1
      o%k(o%n)=k
      o%j(o%n)=j
      end subroutine look
      integer function fcell(ix,iy,iz)
      integer, intent(in) :: ix,iy,iz
      integer(8) :: h
      h=int(ix,8)*73856093_8
      h=ieor(h,int(iy,8)*19349663_8)
      h=ieor(h,int(iz,8)*83492791_8)
      fcell=int(iand(h,int(ncell-1,8)))
      end function fcell
      end

!***********************************************************************
!     From x(n) to x(n+1) with the short steps: the cluster only.  t2 is half of the long step
      subroutine few_inner(t2)
      use few_mod
      use tie_mod, only: tie_rate,tie_limit
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 t2
!     places, velocities (in the middle of the short steps), internal energies, smoothing lengths, P/rho**2, sound, Balsara's factor, omega and Omega, densities
      real*8, allocatable, save :: xx(:,:),vv(:,:),uu(:),hh(:),p2(:),cc_(:),fb(:),om(:),om0(:),rr(:)
!     the accelerations and du/dt of the pairs of F and (al, ul) of everything, the limits, the constant force; for those around F: P/rho**2 over u and the sound over its root at x(n), what F gave
!     to their densities and their Omega then and gives now, over those of x(n), and the Omega of now
      real*8, allocatable, save :: aa_(:,:),ud(:),al(:,:),ul(:),dl(:),gk(:,:),lp(:,:),lv(:,:),lq(:),le(:)
      real*8, allocatable, save :: pr(:,:),rg(:,:),rs(:,:),omt(:)
      integer(8), allocatable, save :: iw(:,:,:)
      integer i,k,m,na,nf,nstep
      real*8 tau,d,dn,lim,s,aj(3),vb(3),vs(3),us,w,e,c,dx,dy,dz,rho0,u0,p0
      if(.not.allocated(xx)) then
         allocate(xx(3,nmax),vv(3,nmax),uu(nmax),hh(nmax),p2(nmax),cc_(nmax),fb(nmax),om(nmax),om0(nmax),rr(nmax))
         allocate(aa_(3,nmax),ud(nmax),al(3,nmax),ul(nmax),dl(nmax),gk(3,nmax),lp(3,nmax),lv(3,nmax),lq(nmax),le(nmax))
         allocate(pr(2,nmax),rg(2,nmax),rs(2,nmax),omt(nmax),iw(2,4,nmax))
      endif
      na=few_na
      nf=few_nf
      do k=1,na
         i=few_id(k)
         xx(:,k)=(/x(i),y(i),z(i)/)
         vv(:,k)=(/vx(i),vy(i),vz(i)/)
         uu(k)=u(i)
         hh(k)=hp(i)
         p2(k)=por2(i)
         cc_(k)=sqrt(gam*por2(i)*rho(i))
         pr(:,k)=(/p2(k),cc_(k)/)
         om(k)=bonet_omega(i)
         om0(k)=bonet_0mega(i)
!        (hardly a neighbor where its count changes with h: no part of the smoothing length in its pairs, as on the device)
         if(k.gt.nf .and. abs(om0(k)*hh(k)).lt.1.d-4) om(k)=0.d0
         omt(k)=om0(k)
         rr(k)=rho(i)
         gk(:,k)=few_go(:,i)
         lp(:,k)=few_lp(:,i)
         lv(:,k)=few_lv(:,i)
         lq(k)=few_lq(i)
         le(k)=0.d0
         al(:,k)=few_an(:,i)+gk(:,k)+lp(:,k)
         ul(k)=few_un(i)+lq(k)
      enddo
!     (Balsara's factor of those around F: that of x(n))
!$omp parallel do schedule(static) private(k,i,dx,dy,dz,w)
      do k=nf+1,na
         i=few_id(k)
         call getderivs(i,dx,dy,dz,w)
         fb(k)=abs(w)/(abs(w)+sqrt(dx**2+dy**2+dz**2)+0.00001d0*cc_(k)/hp(i))
      enddo
      call few_ring(rg)
      d=few_first
      tau=0.d0
      nstep=0
      do
!$omp parallel do schedule(static) private(k)
         do k=1,na
            xx(:,k)=xx(:,k)+d*vv(:,k)
         enddo
         tau=tau+d
         nstep=nstep+1
         if(tau.ge.dt*(1.d0-1.d-9)) exit
!        the forces of the pairs of F at these places, with v and u predicted to this time
!$omp parallel do schedule(static) private(k)
         do k=1,na
            iw(:,:,k)=0_8
         enddo
         call few_ring(rs)
!$omp parallel do schedule(static) private(k,us)
         do k=nf+1,na
            if(u(few_id(k)).eq.0.d0) cycle
            us=few_heat(uu(k),0.5d0*d*ul(k))/few_u0(few_id(k))
            p2(k)=pr(1,k)*us
            p2(k)=p2(k)/max(1.d0,1.d0+(rs(1,k)-rg(1,k)))
            omt(k)=om0(k)*max(1.d0,abs(1.d0+(rs(2,k)-rg(2,k))))
            cc_(k)=pr(2,k)*sqrt(us)
         enddo
         lim=1.d30
!$omp parallel do schedule(dynamic,4) private(k,i,us,rho0,u0,p0,w) reduction(min:lim)
         do k=1,nf
            i=few_id(k)
            call few_dens(k)
            us=few_heat(uu(k),0.5d0*d*ul(k))
!           (pressure_one works on the arrays of the particles)
            rho0=rho(i)
            u0=u(i)
            p0=por2(i)
            rho(i)=rr(k)
            u(i)=us
            call pressure_one(i,w)
            p2(k)=por2(i)
            rho(i)=rho0
            u(i)=u0
            por2(i)=p0
            cc_(k)=sqrt(gam*p2(k)*rr(k))
            call few_forces(k,us,dl(k))
            lim=min(lim,dl(k))
         enddo
!$omp parallel do schedule(static) private(k,m)
         do k=1,na
            do m=1,3
               aa_(m,k)=few_got(iw(:,m,k))
            enddo
            ud(k)=few_got(iw(:,4,k))
         enddo
!        the next short step, and the kick from the middle of this one to the middle of that (as in heatbal.f90, the constant force included; its work is added up)
         dn=dt-tau
         m=max(1,ceiling(dn/(few_cour*lim)-1.d-6),ceiling(dn*few_swing-1.d-6))
         if(nstep.gt.2000) m=1
         dn=dn/m
         s=0.5d0*(d+dn)
!$omp parallel do schedule(static) private(k,aj,vs,vb,w,e,c)
         do k=1,na
            aj=s*aa_(:,k)
            vs=vv(:,k)+0.5d0*d*al(:,k)
            vb=vv(:,k)+0.5d0*(aj+s*(gk(:,k)+lp(:,k)))
            w=few_heat(uu(k),s*(ud(k)+lq(k)))
            e=aj(1)*(vb(1)-vs(1))+aj(2)*(vb(2)-vs(2))+aj(3)*(vb(3)-vs(3))
            le(k)=le(k)+s*(lp(1,k)*(vb(1)-lv(1,k))+lp(2,k)*(vb(2)-lv(2,k))+lp(3,k)*(vb(3)-lv(3,k)))
            c=0.5d0*w
            if(e.gt.c) then
               e=c
!$omp atomic
               few_n(7)=few_n(7)+1
            endif
            uu(k)=w-e
            vv(:,k)=vv(:,k)+aj+s*(gk(:,k)+lp(:,k))
            al(:,k)=aa_(:,k)+gk(:,k)+lp(:,k)
            ul(k)=ud(k)+lq(k)
         enddo
         d=dn
      enddo
      few_last=d
      few_n(5)=few_n(5)+nstep
      if(few_odd) then
         print '(a,i0,a,i0,a)',' StarSmasher: NaN or infinity in the short steps of iteration ',nit,' (',nstep,' of them)'
         call flush(6)
         call mpi_abort(mpi_comm_world,3,i)
      endif
!     the state at x(n+1), and v and u predicted for it: the constant force goes from the middle of the interval to its end, the pairs of F from the middle of the last short step
      do k=1,na
         i=few_id(k)
         few_le(i)=le(k)
         few_x(:,k)=xx(:,k)
         few_v(:,k)=vv(:,k)
         few_u(k)=uu(k)
         few_h(k)=hh(k)
         few_vp(:,k)=vv(:,k)-t2*(few_an(:,i)+gk(:,k)+lp(:,k))+0.5d0*d*al(:,k)
         if(k.le.nf) few_vp(:,k)=few_vp(:,k)+t2*((/vxdot(i),vydot(i),vzdot(i)/)+dt*few_dg(:,i))
         few_us(k)=few_heat(uu(k),0.5d0*d*ul(k))
      enddo
      few_end=.true.
      return
      contains

!     what F gives to the densities of those around it, over those densities at x(n), and to their Omega.  A particle with few neighbors where the count changes with h has a small Omega, and one
!     of F that comes there in the interval would be pushed, and push it, with the Omega of x(n), by that much too hard
      subroutine few_ring(r)
      real*8, intent(inout) :: r(:,:)
      integer k,l,m,j
      real*8 q2,xq,w
      do k=nf+1,na
         iw(:,1:2,k)=0_8
      enddo
!$omp parallel do schedule(dynamic,16) private(k,l,m,j,q2,xq,w)
      do k=1,nf
         do l=few_fst(k)+1,few_fst(k+1)
            m=few_cl(l)
            if(m.le.nf) cycle
            q2=((xx(1,k)-xx(1,m))**2+(xx(2,k)-xx(2,m))**2+(xx(3,k)-xx(3,m))**2)/hh(m)**2
            if(.not.q2.lt.4.d0) cycle
            xq=ctab*q2
            j=int(xq)+1
            w=am(few_id(k))*(wtab(j)+(xq-dble(j-1))*(wtab(j+1)-wtab(j)))/(hh(m)**3*rr(m))
            call few_put(iw(1,1,m),w)
            w=-(dgdhtab(j)+(xq-dble(j-1))*(dgdhtab(j+1)-dgdhtab(j)))
            if(w.ne.0.d0 .and. om(m).ne.0.d0) call few_put(iw(1,2,m),w/(hh(m)*om0(m)))
         enddo
      enddo
      do k=nf+1,na
         r(1,k)=few_got(iw(:,1,k))
         r(2,k)=few_got(iw(:,2,k))
         iw(:,1:2,k)=0_8
      enddo
      end subroutine few_ring

!     the smoothing length and the density of the particle k of F
      subroutine few_dens(k)
      integer, intent(in) :: k
      integer l,m,it,j
      real*8 h,h2,sg,dg,q2,xq,fq,hn,wr,wo
      h=hh(k)
      do it=1,40
         h2=h*h
         sg=gtab(1)
         dg=0.d0
         do l=few_fst(k)+1,few_fst(k+1)
            m=few_cl(l)
            q2=((xx(1,k)-xx(1,m))**2+(xx(2,k)-xx(2,m))**2+(xx(3,k)-xx(3,m))**2)/h2
            if(.not.q2.lt.4.d0) cycle
            xq=ctab*q2
            j=int(xq)+1
            fq=xq-dble(j-1)
            sg=sg+(gtab(j)+fq*(gtab(j+1)-gtab(j)))
            dg=dg-(dgdhtab(j)+fq*(dgdhtab(j+1)-dgdhtab(j)))
         enddo
         dg=dg/h
         if(.not.dg.gt.1.d-10) then
            if(sg.lt.nnopt) hn=1.1d0*h
            if(sg.ge.nnopt) hn=0.95d0*h
         else
            hn=h-(sg-nnopt)/dg
         endif
         hn=min(max(hn,0.8d0*h),1.2d0*h)
         hn=min(hn,1.15d0*hp(few_id(k)))
         if(abs(hn-h).le.1.d-9*h) then
            h=hn
            exit
         endif
         h=hn
      enddo
      hh(k)=h
      h2=h*h
      wr=am(few_id(k))*wtab(1)
      wo=am(few_id(k))*dwdhtab(1)
      dg=-dgdhtab(1)
      do l=few_fst(k)+1,few_fst(k+1)
         m=few_cl(l)
         q2=((xx(1,k)-xx(1,m))**2+(xx(2,k)-xx(2,m))**2+(xx(3,k)-xx(3,m))**2)/h2
         if(.not.q2.lt.4.d0) cycle
         xq=ctab*q2
         j=int(xq)+1
         fq=xq-dble(j-1)
         wr=wr+am(few_id(m))*(wtab(j)+fq*(wtab(j+1)-wtab(j)))
         wo=wo+am(few_id(m))*(dwdhtab(j)+fq*(dwdhtab(j+1)-dwdhtab(j)))
         dg=dg-(dgdhtab(j)+fq*(dgdhtab(j+1)-dgdhtab(j)))
      enddo
      rr(k)=wr/(h*h2)
      om(k)=wo/(h2*h2)
      om0(k)=dg/h
      if(om0(k).eq.0.d0) then
         om0(k)=1.d-4
         om(k)=0.d0
      endif
      end subroutine few_dens

!     the terms of the particle k of F: its own, and those of the ones around it that are not in F; and its limit
      subroutine few_forces(k,us,dlk)
      integer, intent(in) :: k
      real*8, intent(in) :: us
      real*8, intent(out) :: dlk
      integer l,m,j
      real*8 dx,dy,dz,q2,xq,fq,dw,vk(3),vm(3),cu(3),dv,h5,o(3),uj,f(3),hu
      real*8, external :: steepfac
      vk=vv(:,k)+0.5d0*d*al(:,k)
      cu=0.d0
      dv=0.d0
      h5=hh(k)**5
      do l=few_fst(k)+1,few_fst(k+1)
         m=few_cl(l)
         dx=xx(1,k)-xx(1,m)
         dy=xx(2,k)-xx(2,m)
         dz=xx(3,k)-xx(3,m)
         q2=(dx*dx+dy*dy+dz*dz)/hh(k)**2
         if(.not.q2.lt.4.d0) cycle
         vm=vk-(vv(:,m)+0.5d0*d*al(:,m))
         xq=ctab*q2
         j=int(xq)+1
         fq=xq-dble(j-1)
         dw=am(few_id(m))*(dwtab(j)+fq*(dwtab(j+1)-dwtab(j)))
         cu(1)=cu(1)+dw*(dz*vm(2)-dy*vm(3))
         cu(2)=cu(2)+dw*(dx*vm(3)-dz*vm(1))
         cu(3)=cu(3)+dw*(dy*vm(1)-dx*vm(2))
         dv=dv-dw*(dx*vm(1)+dy*vm(2)+dz*vm(3))
      enddo
      cu=cu/(rr(k)*h5)
      dv=dv/(rr(k)*h5)
      fb(k)=abs(dv)/(abs(dv)+sqrt(cu(1)**2+cu(2)**2+cu(3)**2)+0.00001d0*cc_(k)/hh(k))
      f=0.d0
      hu=0.d0
      uj=0.d0
      do l=few_fst(k)+1,few_fst(k+1)
         m=few_cl(l)
         dx=xx(1,k)-xx(1,m)
         dy=xx(2,k)-xx(2,m)
         dz=xx(3,k)-xx(3,m)
         vm=vk-(vv(:,m)+0.5d0*d*al(:,m))
         q2=dx*dx+dy*dy+dz*dz
         if(q2.lt.4.d0*hh(k)**2) then
            call few_term(dx,dy,dz,vm(1),vm(2),vm(3),hh(k),p2(k),cc_(k),fb(k),om(k),om0(k),am(few_id(m)),o)
            f=f-am(few_id(m))*o(1)*(/dx,dy,dz/)
            hu=hu+o(2)
            uj=max(uj,(p2(k)+0.5d0*o(3))*rr(k))
            call few_put(iw(1,1,m),am(few_id(k))*o(1)*dx)
            call few_put(iw(1,2,m),am(few_id(k))*o(1)*dy)
            call few_put(iw(1,3,m),am(few_id(k))*o(1)*dz)
         endif
         if(m.gt.nf .and. q2.lt.4.d0*hh(m)**2) then
            call few_term(-dx,-dy,-dz,-vm(1),-vm(2),-vm(3),hh(m),p2(m),cc_(m),fb(m),om(m),omt(m),am(few_id(k)),o)
            f=f-am(few_id(m))*o(1)*(/dx,dy,dz/)
            call few_put(iw(1,1,m),am(few_id(k))*o(1)*dx)
            call few_put(iw(1,2,m),am(few_id(k))*o(1)*dy)
            call few_put(iw(1,3,m),am(few_id(k))*o(1)*dz)
            call few_put(iw(1,4,m),o(2))
         endif
      enddo
      call few_put(iw(1,1,k),f(1))
      call few_put(iw(1,2,k),f(2))
      call few_put(iw(1,3,k),f(3))
      call few_put(iw(1,4,k),hu)
      if(cnsteep.gt.0.d0) then
         q2=steepfac(hh(k),om(k),rr(k))
         if(q2.gt.1.d0) uj=q2*max(uj,p2(k)*rr(k))
      endif
      dlk=tie_limit(tie_rate(cn1,hh(k),vk(1),vk(2),vk(3),uj),cn3,us,hu)
      end subroutine few_forces
      end

!     after the predictor of the next step: the cluster is where the short steps have left it.  (Those around F have the slow part of the prediction from the usual predictor)
      subroutine few_over
      use few_mod
      include 'starsmasher.h'
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      double precision divv(nmax)
      common/commdivv/divv
      integer i,k
      if(.not.few_end) return
      few_end=.false.
      do k=1,few_na
         i=few_id(k)
         if(k.gt.few_nf) few_vp(:,k)=few_vp(:,k)+(/vx(i)-vxo(i),vy(i)-vyo(i),vz(i)-vzo(i)/)
         x(i)=few_x(1,k)
         y(i)=few_x(2,k)
         z(i)=few_x(3,k)
         vxo(i)=few_v(1,k)
         vyo(i)=few_v(2,k)
         vzo(i)=few_v(3,k)
         uo(i)=few_u(k)
         vx(i)=few_vp(1,k)
         vy(i)=few_vp(2,k)
         vz(i)=few_vp(3,k)
         u(i)=few_us(k)
!        (the solve of the smoothing lengths starts from hp*(1+divv*dt/3): those of F are what they are at x(n+1) already)
         hp(i)=few_h(k)
         if(k.le.few_nf) divv(i)=0.d0
      enddo
      end

!***********************************************************************
!     The device: after tstep, the long step that it goes on with (sdev), or the CPU ends the step
      subroutine few_after(sdev)
      use few_mod
      include 'starsmasher.h'
      logical sdev
      few_dcpu=.false.
      if(sdev) then
         few_dold=few_ddev
         if(few_ddev) then
            dt=few_ddt
            few_n(2)=few_n(2)+1
         endif
      else
!        (the CPU ends the step, with the shortest limit; if the device has begun a long one nobody reads what it made)
         if(few_ddev) call gpu_sph_few_undo
         few_dcpu=few_dold
         few_dold=.false.
      endif
      few_ddev=.false.
      end

!     the end of the run
      subroutine few_report
      use few_mod
      include 'starsmasher.h'
      integer(8) s(6)
      if(myrank.ne.0 .or. few_n(1).eq.0) return
      if(few_card) then
         call gpu_sph_few_stats(s)
         few_n(3:5)=s(1:3)
         few_n(7)=s(4)
      endif
      write(69,'(a,i0,a,i0,a,f8.1,a,f9.1,a,f6.2,a,f7.3,a)') 'nfew: ',few_n(1),' steps, ',few_n(2),' of them with short ones: ',&
           dble(few_n(3))/dble(max(1_8,few_n(2))),' particles in the mean, ',dble(few_n(4))/dble(max(1_8,few_n(2))),&
           ' with those around them, ',dble(few_n(5))/dble(max(1_8,few_n(2))),' short steps in each; the steps were ',&
           few_sum(1)/max(few_sum(2),1.d-300),' times the shortest limit in the mean'
      if(few_card) then
         write(69,'(a,i0,a,i0,a)') 'nfew: no room for the pairs in ',s(5),' steps (they were usual ones); in ',s(6),&
              ' the last short step was longer than its limit'
!        (few_n(6) would only be for the steps that the CPUs have ended)
         if(few_n(7).gt.0) write(69,'(a,i0,a)') 'nfew: the internal energy of a particle was kept from falling below 0 ',&
              few_n(7),' times in a short step'
      elseif(few_n(6)+few_n(7).gt.0) then
         write(69,'(a,i0,a,i0,a)') 'nfew: the internal energy of a particle was kept from falling below 0 ',&
              few_n(6),' times at the end of a step and ',few_n(7),' times in a short one'
      endif
      end
