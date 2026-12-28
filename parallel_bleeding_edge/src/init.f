      subroutine init
c     initialization of run (new or restart)
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      common/centersofmass/xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2

      integer i,nchk,nrelaxold,nnoptold,navold,ngrold
      integer corepts
      real*8 hcoold,hfloorold,tfold,dtoutold,
     $     alphaold,betaold,trelaxold
      logical restart
      character*3 iname
      namelist /initt/ iname
      common /inittcom/ iname
      integer corepts1
      common/core/corepts1
      real*8 divv(nmax)
      common/commdivv/divv
      real*8 amass1,amass2
      common/forcompbest/ amass1,amass2
      real*8 tfcap,tfrestart
      integer ndtoutafter
      common/destroyedcom/tfcap,tfrestart,ndtoutafter
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,
     $     reentryfactor
      real*8 xcm,ycm,zcm,vxcm,vycm,vzcm,amtot
      real*8 erad,tjumpaheadold
      common/lostenergy/ erad
      integer iostatus,ncoolingold
      real*8 epoteat,ekineat,einteat
      common /eatenenergy/ epoteat,ekineat,einteat
      integer lastnumstars
      common /starcount/ lastnumstars

      erad=0d0
      epoteat=0d0
      ekineat=0d0
      einteat=0d0
c     changetf's count of stars at its last call: 2 for a new run, or from the
c     restart file below (0 there means unknown, and changetf then takes the
c     count it finds on its first call)
      lastnumstars=2

c     read in hosts, find gravhost:
c      call rank_setup
c     set up hydro communicator:
c      call hydrocomm_setup
c     initialize "my" (parallel) arrays:
c      call myinit

c     get parameters from input file:
      call get_input
      call energy_setup

c     compute look-up tables:
      call tabulinit

      if(myrank.eq.0) write(69,*)'nav, nintvar, neos, ncooling=',
     $     nav,nintvar,neos,ncooling

      punit=gravconst*(munit/runit**2)**2

      if(myrank.eq.0) then
         write(69,*) 'These are the code units being used:'
         write(69,*) '   mass unit=',munit,'g'
         write(69,*) '   radius unit=',runit,'cm'
         write(69,*) '   gravitational constant=',gravconst,
     $        'cm^3/(g s^2)'
         write(69,*) '   pressure unit=',punit,'dyne/cm^2'
      endif  

c     check for existence of restart dump file:
      inquire(file='restartrad.sph',exist=restart)

c     if dump file exists, read it and restart from it:
      if(restart)then
         if(myrank.eq.0) then
            write(69,*)'init: continuing run'
            write(69,*)'init: reading restart dump file ...'
         endif
         corepts=0

         open(12,file='restartrad.sph',form='unformatted')
c     (the following read sequence must match exactly the write sequence
c     used in subroutine dump)
         read(12,iostat=iostatus) ntot,nnoptold,hcoold,hfloorold,sep0,tfold,
     $        dtoutold,nout,nit,t,navold,alphaold,betaold,tjumpaheadold,
     $        ngrold,nrelaxold,trelaxold,dt,omega2,ncoolingold,erad,
     $        lastnumstars,epoteat,ekineat,einteat
c     A file written before these four entries changed meaning has ndisplace
c     and displace{x,y,z} there.  Every run but INAME='bhe' wrote 0 for all
c     four, which reads as no swallowed energy and an unknown star count.
         if(iostatus.ne.0) then
            lastnumstars=0
            epoteat=0d0
            ekineat=0d0
            einteat=0d0
            if(myrank.eq.0) write(69,*)
     $           'Will try to read restartrad.sph again: trelaxold=',
     $           trelaxold
            close(12)
            open(12,file='restartrad.sph',form='unformatted')
            read(12,iostat=iostatus) ntot,nnoptold,hcoold,hfloorold,sep0,tfold,
     $           dtoutold,nout,nit,t,navold,alphaold,betaold,tjumpaheadold,
     $           ngrold,nrelaxold,trelaxold,dt,omega2,ncoolingold,erad
         endif
         if(iostatus.ne.0) then
            ncoolingold=0
            if(myrank.eq.0) write(69,*)
     $           'Will try to read restartrad.sph again: trelaxold=',
     $           trelaxold
            close(12)
            open(12,file='restartrad.sph',form='unformatted')
            read(12,iostat=iostatus) ntot,nnoptold,hcoold,hfloorold,sep0,tfold,
     $           dtoutold,nout,nit,t,navold,alphaold,betaold,tjumpaheadold,
     $           ngrold,nrelaxold,trelaxold,dt,omega2
         endif

         if(nnoptold.ne.nnopt) then
            if(myrank.eq.0) then
               write(69,*) 'NOTE: Currently nnopt=',nnopt
               write(69,*) '      The NNOPT in restartrad.sph=',nnoptold
               write(69,*) '      Changing NNOPT to be',nnoptold
            endif
            nnopt=nnoptold
         endif

c     changetf's end for a jump-ahead run whose star was destroyed (see
c     there) was saved as tf; it applies again if the star is still gone
         tfrestart=tfold

         if(dtoutold.ne.dtout) then
            if(myrank.eq.0)write(69,*)'nout from restartrad.sph is',nout
            nout = t/dtout-1
            if(myrank.eq.0)write(69,*)'nout changed to',nout
         endif

         if(tjumpahead.gt.0) tjumpahead=-tjumpahead ! negative tjumpahead is so that tjumpahead will not be changed by changetf just because old eint value is not known in changetf

         if(t.ge.abs(tf)) then
c     In case the user is restarting but hasn't made the final time late enough for anything to happen:
            tf=sign(max(abs(tfold),abs(tf)),tf)
            if(myrank.eq.0) write(69,*) 'Reset final time to TF=',tf
         endif
         
         if(myrank.eq.0) then
            write(69,*) myrank,'tjumpahead=',tjumpahead,'tf=',tf
         endif

c         if(nrelaxold.eq.0) then
c            iname='hyp'
c            open(16,file='m1m2rp.sph')
c            read(16,*) amass1,amass2
c            close(16)
cc            write(69,*) 'amass1,amass2=',amass1,amass2
c         endif
         omeg=sqrt(omega2)
         if(myrank.eq.0) write(69,*)'restartrad: omeg=',omeg

         if(ncoolingold.eq.0) then
            do i=1,ntot
               read(12) x(i),y(i),z(i),am(i),hp(i),rho(i),
     $              vx(i),vy(i),vz(i),vxdot(i),vydot(i),vzdot(i),
     $              u(i),udot(i), !gx(i),gy(i),gz(i),
     $              grpot(i),meanmolecular(i),cc(i),divv(i)
               ueq(i)=0d0
               tthermal(i)=1d30
            enddo
         else
            do i=1,ntot
               read(12) x(i),y(i),z(i),am(i),hp(i),rho(i),
     $              vx(i),vy(i),vz(i),vxdot(i),vydot(i),vzdot(i),
     $              u(i),udot(i), !gx(i),gy(i),gz(i),
     $              grpot(i),meanmolecular(i),cc(i),divv(i),
     $              ueq(i),tthermal(i)
            enddo
         endif
         read(12) nchk
         close(12)

         corepts1=(corepts+1)/2
         n=ntot-corepts
         if(nrelax.ge.2) then

c     use these lines of code if doing binaries for triple collisions:
            n1=1
            do while(cc(n1).eq.cc(1))
               n1=n1+1
               if(u(n1).eq.0.d0) goto 168
            enddo
 168        continue
            n1=n1-1
            if(myrank.eq.0) write(69,*)
     $         'number of particles in star 1 is n1=',n1
         else
            n1=ntot
         endif
         
c         if(nrelax.eq.1 .and. tresplintmuoff.gt.t) then
c            if(myrank.eq.0) write(69,*)'calling splinesetup...'
c            call splinesetup
c         endif

c         if(trelax.ne.trelaxold) then
c            if(myrank.eq.0) write(69,*)'***using trelax=',trelaxold
c            trelax=trelaxold
c         endif
c         if(nrelax.ne.nrelaxold) then
c            if(myrank.eq.0) write(69,*)'***using nrelax=',nrelaxold
c            nrelax=nrelaxold                  
c         endif
         if(nrelax.ne.2 .and. nrelaxold.eq.2) then
            nout=0
            nit=0
            t=0.d0
            if(treloff.le.0) then
               if(myrank.eq.0) then
                  write(69,*)
     $                 'assuming a dynamical calculation is starting.'
                  write(69,*)'resetting nout=nit=t=0'
                  write(69,*)'setting trelax=1.d30'
               endif
               trelax=1.d30
               if(alpha.le.0.d0 .and. beta.le.0.d0) then
                  alpha=1.d0
                  beta=2.d0
                  if(myrank.eq.0) then
                     write(69,*)'resetting alpha,beta=',alpha,beta
                  endif
               endif
            endif
         endif

         if(omega2.eq.0.d0 .or. (nrelax.eq.3 .and. treloff.le.0))
     $        gonedynamic=.true.
c     ...but a relaxation that has not yet reached treloff is still a relaxation.
c     Leaving gonedynamic set here would stop the branch in main.f from ever firing
c     when t later crosses treloff, because that branch is guarded by
c     .not.gonedynamic.  The drag would then stay on for the rest of the run.  This
c     is the same failure as the one handled below, but for a run resumed *before*
c     treloff rather than after it, and the fix below cannot catch it because at
c     resume time t is still less than treloff.
         if(nrelax.ne.0 .and. t.lt.treloff .and. trelax.lt.1.d29)
     $        gonedynamic=.false.
         if(myrank.eq.0) write(69,*)'gonedynamic=',gonedynamic

c     A run resumed from a restart dump has gonedynamic set just above, before
c     the main loop ever runs.  The branch in main.f that ends a relaxation is
c     guarded by .not.gonedynamic, so on a restart it never fires and therefore
c     never sets trelax=1.d30.  Meanwhile relax.f is called unconditionally
c     whenever nrelax.ne.0, and applies the drag using the trelax read from
c     sph.input.  The result is that a run resumed past treloff is silently
c     damped for the rest of its life: the kinetic energy decays as
c     exp(-2t/trelax) instead of evolving freely.  Switch the drag off here,
c     exactly as main.f would have done on crossing treloff.
         if(gonedynamic .and. nrelax.ne.0 .and. t.ge.treloff
     $        .and. trelax.lt.1.d29) then
            if(myrank.eq.0) then
               write(69,*)'init: resuming at t=',t,' past treloff=',treloff
               write(69,*)'init: the relaxation is over, so the drag is off:'
               write(69,*)'init: trelax',trelax,'-> 1.d30'
            endif
            trelax=1.d30
         endif
         if(myrank.eq.0) write(69,*)'n=',n,'ntot=',ntot
         
         if(nchk.ne.ntot) stop 'init: problem with dump file ???'
         
         if(myrank.eq.0) write(69,*) 'about to call stride_setup'
         
         call stride_setup
         
         dth=0.5d0*dt

         call gravquant         ! must call for inital set up
         
c         call cpu_time(time1)
c         call linkedlists
c         call cpu_time(time2)
c         if(myrank.eq.0) write(69,*) 'linkedlists lasted',time2-time1
c         do i=n_lower,n_upper
c            call newnene(i)
c         enddo
c         call cpu_time(time1)
c         if(myrank.eq.0) write(69,*) 'newnene calls lasted',time1-time2

         call pressure
      
         if(nrelaxold.ge.2) then
            if(nrelax.lt.2) then
               if(myrank.eq.0) write(69,*) 
     $               'did you mean to have nrelax>=2?'
c               stop
            endif
            call getcoms
            if(.not.gonedynamic) then
               if(myrank.eq.0) write(69,*) 'sep0=',sep0
               sepfinal=sep0
               if(myrank.eq.0) write(69,*) 'sepfinal=',sepfinal
c     use the following lines if want to restart a scanning run into a fixed
c     separation run that relaxes until t=treloff before going
c     dynamic:
ccccccccccccccc               treloff=dble(nint(t))
               sep0=dabs(xcm2-xcm1)
               sepfinal=sep0
               if(myrank.eq.0) write(69,*) 'sep0 & sepfinal set to',sep0
            endif

c     trelax=0 asks for the drag timescale to come from the model.  It cannot
c     be derived here the way it is for a single star, because the star is no
c     longer alone in the box and the derivation in relax.f would measure the
c     pair.  The value settled when the run was set up travels in the dump
c     header, so take it from there.  A run already released into a dynamical
c     calculation recorded 1.d30, which is the right answer for it as well.
            if(trelax.eq.0.d0) then
               trelax=trelaxold
               if(myrank.eq.0) then
                  write(69,*) 'init: trelax=0 on a resumed binary, so the'
                  write(69,*) 'init: value in the dump is reused: trelax=',
     $                 trelax
               endif
            endif

            hfloor=hfloorold
            if(myrank.eq.0) write(69,*) 'set hfloor=hfloorold=',hfloor

         endif
   
         if(myrank.eq.0) write(69,*)'init:         ... done(ish)'
         
c     otherwise create new data set:
      else
         nout=0
         nit=0
c         write(69,*) "setting t=0", myrank
         t=0.d0
c     initialize output parameters:
c     get 3-letter code for type of initial condition from init file
         open(12,file='sph.init',err=100,STATUS='OLD')
         read(12,initt)
         close(12)
         if(myrank.eq.0) write(69,*)'init: new run, iname=',iname
c     start-up timestep ramp: by default (nstartramp<0) on for a new
c     shock-tube run, i.e. a periodic box read with iname='pbx' and no
c     relaxation, and off otherwise.  A restart never ramps (tstep.f).
         if(nstartramp.lt.0) then
            if(iname.eq.'pbx' .and. nrelax.eq.0) then
               nstartramp=1
            else
               nstartramp=0
            endif
         endif
c     Only the stellar-evolution parent knows how to build ln A, because it has
c     the profile's own density at each particle's radius to define the entropy
c     from.  The routines that construct a polytrope keep their density in a
c     local variable and then rescale u by a constant factor afterwards, which
c     a logarithm cannot survive, so converting there is a real change rather
c     than a line.  Every other name reads u from an existing dump and carries
c     whatever variable produced it, which is consistent exactly when that run
c     also used nintvar=3 -- the dump does not record which variable it holds,
c     so that is the caller's to get right, as it already is for nintvar=1.
         if(nintvar.eq.3 .and.
     $        (iname.eq.'1es' .or. iname.eq.'1mc' .or. iname.eq.'meq'
     $        .or. iname.eq.'res' .or. iname.eq.'grs')) then
            if(myrank.eq.0) then
               write(69,*)'nintvar=3 cannot be built by iname=',iname
               write(69,*)'use iname=erg, or start from a dump that was'
               write(69,*)'itself made with nintvar=3.'
            endif
            stop 'nintvar=3 needs iname=erg or a nintvar=3 dump'
         endif
         if(iname.eq.'1es') then
            call polyes
         else if (iname.eq.'1mc') then
            call polymces
         else if (iname.eq.'2cr') then
            call corotating
         elseif(iname.eq.'bps')then
            call bps            !binary plus single
         elseif(iname.eq.'bph')then
            call bpbh           !binary plus black hole
         elseif(iname.eq.'hyp')then
            call hyperbolic
         elseif(iname.eq.'hbs')then
            call hyperbolic_binary_single
         elseif(iname.eq.'erg')then
            call parent
            if(myrank.eq.0) write(69,*)'init: tf=',tf,dtout
         elseif(iname.eq.'meq')then
            call multiequalmass
            if(myrank.eq.0) write(69,*)'init: tf=',tf,dtout
         elseif(iname.eq.'res')then
            call rescale
            if(myrank.eq.0) write(69,*)'init: tf=',tf,dtout
         elseif(iname.eq.'tri')then
            call triple
         elseif(iname.eq.'bhe')then
            call smbh
         elseif(iname.eq.'rin')then
            call readin
         elseif(iname.eq.'grs')then
            call grsph
         elseif(iname.eq.'txt')then
            call asciiimage
         elseif(iname.eq.'pbx')then
            call periodicbox
         else
            if(myrank.eq.0) write(69,*)'init: unknown name',iname
            stop
         endif
      endif

      if(n.gt.nmax)then
         if(myrank.eq.0) write(69,*)'init: increase nmax to',n
         stop
      endif

      if(myrank.eq.0)then
         xcm=0d0
         ycm=0d0
         zcm=0d0
         vxcm=0d0
         vycm=0d0
         vzcm=0d0
         amtot=0d0
         do i=1,ntot
            xcm=xcm+am(i)*x(i)
            ycm=ycm+am(i)*y(i)
            zcm=zcm+am(i)*z(i)
            vxcm=vxcm+am(i)*vx(i)
            vycm=vycm+am(i)*vy(i)
            vzcm=vzcm+am(i)*vz(i)
            amtot=amtot+am(i)
         enddo
         xcm=xcm/amtot
         ycm=ycm/amtot
         zcm=zcm/amtot
         vxcm=vxcm/amtot
         vycm=vycm/amtot
         vzcm=vzcm/amtot
         write(69,*)'total mass=',amtot
         write(69,'(a,9g15.7)')'center of mass position=',xcm,ycm,zcm
         write(69,'(a,9g15.7)')'center of mass velocity=',vxcm,vycm,vzcm
      endif
         
      do i=n+1,ntot
         nn(i)=0
      enddo

c     write run parameters:
c here !!!!!
      if(myrank.eq.0) then
         write(69,*)'init: t=',t,' nit=',nit
         write(69,101) n,nnopt,hco,mco,hfloor,dtout,nout,tf,sep0,nav,
     $     alpha,beta,ngr,nrelax,trelax,dt,ntot-n
 101     format (' init: parameters for this ideal + radiation run:',/,
     $        ' n=',i7,' nnopt=',i4,' hco=',g12.4,' mco=',g12.4,' hfloor=',g12.4,/,
     $        ' dtout=',g10.3,' nout=',i4,' tf=',g10.3,/,
     $        ' sep0=',g12.4,/,
     $        ' nav=',i2,' alpha=',f6.2,' beta=',f6.2,/,
     $        ' ngr=',i3,/,
     $        ' nrelax=',i2,' trelax=',g12.4,
     $        ' dt=',g12.4,
     $        ' corepts=',i2,/)
         if(nintvar.eq.1) then
            if(iswitchtou.eq.1) then
               write(69,*)'integrating entropic variable a, then u'
            else
               write(69,*)'integrating entropic variable a'
            endif
         elseif(nintvar.eq.3) then
            if(iswitchtou.eq.1) then
               write(69,*)'integrating buoyancy ln A, then u'
            else
               write(69,*)'integrating buoyancy ln A'
            endif
         elseif(nintvar.eq.2)then
            write(69,*)'integrating energy density u'
         else
            write(69,*)'must integrate a, ln A or u',
     $           ' (12 for a then u, 32 for ln A then u)'
            stop
         endif
         if(neos.eq.0) then
            write(69,*)'polytropic equation of state'
         elseif(neos.eq.1)then
            write(69,*)'ideal gas + radiation pressure eos'
         elseif(neos.eq.2)then
            write(69,*)'tabulated equation of state'
            if(nintvar.ne.2) then
               write(69,*)'must integrate u'
               stop
            endif
         else
            write(69,*)'invalid neos=',neos
            stop
         endif
c     The buoyancy is defined from the ideal gas plus radiation equation of
c     state and has no meaning without it: a polytrope has no temperature to
c     invert for, and the tabulated eos is not analytic.  Stop rather than
c     integrate a quantity that is not the entropy of the gas being modelled.
         if(nintvar.eq.3 .and. neos.ne.1) then
            write(69,*)'nintvar=3 (buoyancy ln A) needs neos=1, not',neos
            stop 'nintvar=3 needs neos=1'
         endif
c     Radiative cooling adds heat outside the dissipation that balAV3 turns
c     into d(lnA)/dt, so the two have not been made consistent yet.
         if(nintvar.eq.3 .and. ncooling.ne.0) then
            write(69,*)'nintvar=3 with ncooling is not implemented'
            stop 'nintvar=3 needs ncooling=0'
         endif
         if(nusegpus.eq.0)then
            write(69,*)'cpus will be used for any gravity'
         else
            write(69,*)'gpus will be used for gravity'
         endif
         if(nselfgravity.eq.1)then
            write(69,*)'the gas is self-gravitating'
         else
            write(69,*)'the gas is *not* self-gravitating'
         endif
         write(69,*)'courant numbers=',cn1,cn2,cn3,cn4,cn5,cn6,cn7
         if(reat.ge.0.d0) write(69,*)'eating radius reat=',reat
         write(69,*)'init:            ... done'
         if(ncooling.eq.0)then
            write(69,*) 'no radiative cooling'
         else
            write(69,*) 'radiative cooling will be implemented'
         endif
      endif

      return

c     error condition:
 100  stop 'init:  error reading input file sph.init ???'
      end
************************************************************************
c      subroutine rank_setup
c      include 'starsmasher.h'
c      integer i,j
c      logical strideexists,notfound,notinstride
c      character*15 allhosts(nhmax),hosts(nhmax)
c      real*8 allstride(nhmax)
c
c      gravhost=-1
c      inquire(file='stride.in',exist=strideexists)
c      if(strideexists)then
c         open(23,file='stride.in',status='old')
c         do i=1,nhmax
c            read(23,*,end=33) allhosts(i),allstride(i)
c         enddo
c 33      continue
c         close(23)
c         if(myrank.eq.0) write(69,*) 'read stride.in file',nprocs
c         scalesum=0.d0
c         open(24,file='hosts',status='old')
c         do i=1,nprocs
c            read(24,*) hosts(i)
c            notfound=.true.
c            notinstride=.true.
c            j=1
c            do while(notfound.and.j.le.nhmax)
c               if(hosts(i).eq.allhosts(j))then
c                  stride(i)=allstride(j)
c                  scalesum=scalesum+stride(i)
c                  if(stride(i).gt.0) lasthydroproc=i-1
c                  notfound=.false.
c                  notinstride=.false.
c               else
c                  j=j+1
c               endif
c            enddo
c            if(notinstride)then
c               write(69,*)'need to put ',hosts(i),' in stride.in'
c               stop
c            endif
c            if(hosts(i).eq.'toe') gravhost=i-1
c         enddo
c         close(24)
c      else
c         scalesum=0.d0
c         open(24,file='hosts',status='old')
c         do i=1,nprocs
c            read(24,*) hosts(i)
c            if(hosts(i).eq.'toe') then
c               stride(i)=0
c               gravhost=i-1
c            else
c               stride(i)=1
c               scalesum=scalesum+stride(i)
c               lasthydroproc=i-1
c            endif
c         enddo
c         close(24)
c      endif
c      
c      return
c      end
************************************************************************
c      subroutine hydrocomm_setup
cc     make new mpi_comm for machines doing hydro calculations
cc     (exclude toe if it's stride value is 0)
c      include 'starsmasher.h'
c      integer color
c      if(gravhost.gt.0 .and. stride(gravhost+1).eq.0)then
c         color=1
c      endif
c      
c      end
************************************************************************
      subroutine get_input
      include 'starsmasher.h'
      logical autotf,autojump
      common/autotfblock/autotf,autojump
      real*8 tfcap,tfrestart
      integer ndtoutafter
      common/destroyedcom/tfcap,tfrestart,ndtoutafter
      common/orbitalelements/e0,semimajoraxis,impactparameter,vinf2
      real*8 bbh_m1,bbh_m2,bbh_rp,bbh_semimajoraxis,bbh_vinf2,
     $     bbh_e0,bbh_trueanomaly,bbh_argperi,bbh_inclination,bbh_longitude
      common/bbhinfo/bbh_m1,bbh_m2,bbh_rp,bbh_semimajoraxis,bbh_vinf2,
     $     bbh_e0,bbh_trueanomaly,bbh_argperi,bbh_inclination,bbh_longitude
      real*8 rhocgs,mucgs
      common/ueqstuff/rhocgs,teq,mucgs
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,
     $     reentryfactor
      logical fileexists
      integer ierr,hdf5avail
      namelist/input/ tf,dtout,n,nnopt,nav,navsw,nriemann,alpha,beta,ngr,hco,
     $     mco,hfloor,
     $     nrelax,trelax,sep0,impactparameter,e0,semimajoraxis,vinf2,
     $     equalmass,treloff,tresplintmuoff,nitpot,tscanon,sepfinal,
     $     nintvar,tswitchtou,ngravprocs,ngpuperrank,qthreads,gflag,mbh,runit,munit,
     $     dynhco,hcomin,hcomax,hcopnorm,
     $     nblock,nbinmax,dtmaxblk,dtforce,nblockfull,nblimit,
     $     nstartramp,twozone,rtwozone,
     $     gravconst,
     $     cn1,cn2,cn3,cn4,cn5,cn6,cn7,nvpred,hnewton,cnsteep,nheatbal,
     $     ntie,tielight,nfew,fewratio,
     $     computeexclusivemode,ppn,
     $     omega_spin,neos,nselfgravity,gam,reat,starmass,starradius,
     $     ncooling,teq,tjumpahead,startfile1,startfile2,eosfile,
     $     opacityfile,profilefile,nkernel,ngravhilo,throwaway,
     $     ngravtree,ngravtreeauto,treeacc,nleafgrav,ngravoverlap,ngravrebuild,ngravorder,ngravdevtree,
     $     ngravevery,gravevtol,ngravbal,nfast,
     $     internal_energy_fraction,
     $     startfile3,binaryfile,triplefile,bpbhfile,
     $     imagefile,advectedfile,
     $     stellarevolutioncodetype,
     $     bbh_m1,bbh_m2,bbh_rp,bbh_semimajoraxis,bbh_vinf2,
     $     bbh_e0,bbh_trueanomaly,bbh_argperi,bbh_inclination,
     $     bbh_longitude,rp,rjump,rjumpfactor,rjumppercent,ndtoutafter,
     $     reentryfactor,
     $     hgroup,ngpusph,ngpusphcheck,ngpusphskin,ngpusphprec,ngpuclass,
     $     boxx,boxy,boxz,nhdf5
      
      character*9 slurm_gpu_count_str
      integer slurm_gpu_count,actual_gpu_count,itreeok


      semimajoraxis=0.d0 ! orbital semimajor axis.  0 means unset, so that it is deduced from the others
      impactparameter=-1.d30 ! impact parameter at infinity, an alternative to rp, converted to it using angular momentum
      rp=-1.d30 ! separation at closest approach.  Set any two of rp, vinf2, e0 and semimajoraxis and the rest follow
      e0=-1.d30 ! orbital eccentricity: 1 is parabolic, above 1 hyperbolic, below 1 bound
      vinf2=1.d30 ! square of the relative speed at infinity.  1d30 means unset, so it is deduced from the others

      bbh_m1=-1d0 ! first mass of a compact-object binary.  Required, and only used, when bbh_m2 is positive
      bbh_m2=-1d0 ! second mass of a compact-object binary.  Negative means unset, giving a single point mass of mass mbh
      bbh_semimajoraxis=0.d0 ! semimajor axis of the compact-object binary.  0 means unset
      bbh_rp=-1.d30 ! separation at closest approach for the compact-object binary
      bbh_e0=-1.d30 ! eccentricity of the compact-object binary
      bbh_vinf2=1.d30 ! square of the relative speed at infinity for the compact-object binary.  1d30 means unset
      bbh_trueanomaly=0d0 ! true anomaly of the compact-object binary, in degrees
      bbh_argperi=0d0 ! argument of periapsis of the compact-object binary, in degrees
      bbh_inclination=0d0 ! inclination of the compact-object binary, in degrees
      bbh_longitude=0d0 ! longitude of the ascending node of the compact-object binary, in degrees

c     set some default values, so that they don't necessarily have to be set in the sph.input file:
      tf=50000                 ! desired final time to stop simulation
      dtout=100                ! how often an out*.sph files should be dumped
      n=100000                 ! desired number of particles.  if n<0 then |n|=number of particles *per solar mass*.  used only if making a new star.
      gflag=1                   ! set to 0 for g function from appendix of gaburov et al. (2010); set to 1 for a g function that works better when there are black holes, or 2 for G=(1-q^3)^2 with q=r/2h, which decreases strictly with r so that the h solution has no flat stretches. It gives about 3*nnopt neighbours within 2h, so it needs about half the nnopt of gflag=1 for the same neighbour count
      nnopt=22+gflag                 ! controls neighbor number.  leave it at 22 to get almost 40 neighbors.
      nav=3                    ! artificial viscosity (av) flag.  3: hybrid balsara-monaghan av with alpha and beta.  4: dissipation from a riemann solver between each pair of particles, with no alpha or beta
      navsw=1                  ! nav=4 only: 0 for no switch, 1 to multiply the dissipation by balsara's switch of particle i (as nav=3 does), 2 to apply it to approaching pairs only, 3 for both
      nriemann=1               ! nav=4 only: 1 for the star pressure from toro's adaptive guess and one halley step in p**((gamma-1)/(2 gamma)), which cannot fall to the pressure floor as a newton step in p can, with any pair whose p*-p*_0 comes out with the wrong sign solved to convergence.  0 to iterate newton to convergence
      alpha=1                  ! av coefficient for term linear in mu
      beta=2                   ! av coefficient for mu^2 term
      ngr=3                    ! gravity flag.  leave it at 3.  if your want no gravity, ngr=0 might still work.
      hco=-1d30                ! softening/smoothing length for compact object or core particle (<0 for auto-set)
      mco=-1d30                ! mass of compact object or core particle
      dynhco=0                 ! 0: point particles (u=0) keep the constant softening hco. 1: their softening is solved from eq.(A1) like an SPH smoothing length. 2: as 1 but smoothly limited to [hcomin,hcomax]. 3: every particle's h=(htilde^p+hfloor^p)^(1/p) with htilde from eq.(A1), and point particles also capped at hcomax
      hcomin=0d0               ! dynhco=2: lower limit on a point particle's softening length (<=0: no limit)
      hcomax=0d0               ! dynhco=2 or 3: upper limit on a point particle's softening length (<=0: no limit)
      hcopnorm=8d0             ! dynhco=2 or 3: sharpness p of the smooth limits h=((h_dyn^p+hcomin^p)^(-1)+hcomax^(-p))^(-1/p)
      nblock=0                 ! 0: one shared timestep. 1: block (power-of-2) timesteps, for dynamical runs only (see the docs for the settings it needs)
      nbinmax=20               ! nblock=1: smallest step is dtmaxblk/2**nbinmax
      dtmaxblk=-1d0            ! nblock=1: largest step (<=0: use dtout)
      nblimit=2                ! nblock=1: a step may be at most 2**nblimit times a neighbour's
      nblockfull=0             ! nblock=1 testing: 1 recomputes h and hydro for all particles every substep
      twozone=0                ! 1: when building a star from a profile, give equal masses to particles beyond 90% of the radius where A=P/rho^(5/3) first decreases outward (two-zone scheme).  0: n ~ rho**equalmass throughout
      rtwozone=0d0             ! twozone=1 only: >0 places the transition at this radius instead of finding it from A.  <=0: 90% of the first radius beyond 10% of the star's where A=P/rho^(5/3) decreases outward
      dtforce=-1d0             ! testing only: >0 forces the shared timestep to this value
      nstartramp=-1            ! 1: a new run from t=0 takes a first step 1/64 of what the timestep limits give, then at most doubles each step (for initial discontinuities).  0: off.  <0: on only for a new shock-tube run (iname='pbx', nrelax=0)
      hfloor=0d0               ! hp(i) = hptilde(i) + hfloor, where hp(i)=smoothing length and hptilde(i) is used in eq.(A1) of GLPZ 2010.  With dynhco=3 instead the smooth floor hp(i)=(hptilde(i)^p+hfloor^p)^(1/p), p=hcopnorm
      nrelax=1                 ! relaxation flag.  0=dynamical calculation, 1=relaxation of single star, 2=relaxation of binary in corotating frame with centrifugal force, 3=calculation rotating frame with centrifugal and coriolis forces
      trelax=1.d30             ! drag timescale.  0 derives it from the model, a very large value disables the drag
      sep0=200                 ! initial separation of two stars in a binary or collision calculation, and the separation a scan starts from and holds until tscanon
      equalmass=0              ! particle mass is proportional to rho^(1-equalmass), so equalmass=1 has equal mass particles and equalmass=0 is for constant number density.
      treloff=0                ! time the drag switches off and the run turns dynamical.  It ends a scan as well, since a scan runs until min(tf,treloff).  0 asks for it to be derived as 10*trelax, which for a single star needs trelax=0 as well
      tresplintmuoff=0.        ! time to stop resplinting the mean molecular weight.  leave this at 0.
      nitpot=1                 ! number of iterations between evaluation of the gravitational potential energy.
      tscanon=0                ! time that the scan of a binary starts.  The separation is held at sep0 until then, which gives the stars time to settle into the shape the corotating frame asks for
      sepfinal=1.d30           ! final separation for the scan of a binary, reached at min(tf,treloff).  The scan is exponential in separation, so it changes by a fixed fraction per unit time.  Set it equal to sep0 for a corotating run that does not scan
      nintvar=2                ! 1=integrate entropic variable a, 2=integrate internal energy u, 3=integrate buoyancy ln A (needs neos=1), 12=a then u, 32=ln A then u
      tswitchtou=-1.d0         ! nintvar=12 or 32: time to hand over to u.  <0 means use treloff.
      ngravprocs=0             ! the number of gravity processors (must be <= min(nprocs,ngravprocsmax))
      ngpuperrank=1            ! direct gravity on the gpus: how many gpus each gravity process uses.  1: one each.  N>1: the process with local number r uses gpus r*N .. r*N+N-1, which each take a share of the particles; the result has the same bits for any N.  0: all the gpus of the node divided among the gravity processes.  Works with ngravoverlap=1 and with ngravtree=2 (the leaves of the tree are divided among the gpus); the tree on the cpus (ngravtree=1) does not use gpus
      qthreads=0               ! number of gpu threads per particle. typically set to 1, 2, 4, or 8.  set to a negative value to optimize the number of threads by timing.  set to 0 to guess the best number of threads without timing.
      mbh=10d0                 ! mass of the point mass used as the second object when startfile2 is absent
      runit=6.957d10          ! number of cm in the unit of length.  use 6.957d10 if want MESA solar radius.
      munit=1.9884098706980504d33          ! number of g in unit of mass.  use 1.9884098706980504E+033 if want MESA solar mass.
      gravconst=6.67430d-08    ! newton's gravitational constant in cgs.  2018 CODATA value; older StarSmasher runs used 6.67390d-08
!     the courant numbers cn1, cn2, cn3, and cn4 are for sph particles:
!     dt_sph=1/(1/dt1 + 1/dt2 + 1/dt3 + 1/dt4)
      cn1=.3d0                 ! dt1=cn1*h/v_signal
      cn2=1.d30                ! dt2=cn2*(h/|a-a_smoothed|)^0.5 (a_smoothed is made only if cn2 or cn4 < 1d29)
      cn3=0.1d0                ! dt3=cn3*u/|du/dt|
      cn4=1.d30                ! dt4=cn4*v_signal/|a-a_smoothed| (a_smoothed is made only if cn2 or cn4 < 1d29)
!     the courant numbers cn5, cn6, and cn7 are for a particle i that is a compact object (co):
!     dt_co=1/(1/dt5 + 1/dt6)
      cn5=0.02d0               ! dt5=cn5*r_ij/v_ij (minimized over all other particles j)
      cn6=0.02d0               ! dt6=cn6*(r_ij/a_ij)^.5 (minimized over all other particles j)
      cn7=4.d0                 ! r_ij=(x_ij^2+y_ij^2+z_ij^2+cn7*h_i^2)^.5
      nvpred=1 ! from how many of the last accelerations the velocities at the half step, where the forces are found, are predicted: 1, 2 or 3.  With 2 and 3 the weights are such that the energy that the prediction gives to the oscillations of the particles cancels at the first order or at the first two (velpred.f90): where the energy error of a run is large (1.d-3) it becomes some twenty times smaller for the same step, where it is below 1.d-4 it stays about as it is, and the step can be longer
      hnewton=0.d0 ! the smoothing length of a particle is the root of an equation, found with Newton steps until one is shorter than 2.d-6 of it.  With hnewton>0 (3.d-4 is the value to try) a step shorter than hnewton times the smoothing length is the last one: what is left after a Newton step is about its square, 1.d-7, so the smoothing lengths are as accurate as before with fewer sums over the neighbours, and they differ in the last digits.  At most 1.d-3.  0, the default: off
      cnsteep=0.d0 ! with cnsteep>0 (0.6d0 is the value to use) dt1 is min(cn1,cnsteep/w)*h/v_signal, where w*v_signal/h is the rate at which the particle swings in its own density: at most cnsteep radians in a step.  In an even density w is about 1 or less and nothing changes.  A light particle that the viscosity has heated far more than the others, where two stars touch, pushes all its neighbours to the edge of its kernel: its density then changes steeply with its place, w is from 3 to 15, and with the step of cn1 alone it gains energy at every step until the code stops.  w is found from s=3+dln(rho)/dln(h) (steepfac of balAV3.f).  0, the default: off
      nheatbal=0 ! 1: what the motion of a particle gets from the pressure and the viscosity in a step is taken from its internal energy exactly.  The code finds du/dt with the predicted velocity, while the work of the forces is made with the velocity in the middle of the change that the corrector makes; the difference comes from nothing, and a light hot particle that swings among its neighbours by a good part of a radian in a step gains energy from it at every step, until the code stops.  With 1 each particle pays for the difference, so the kinetic and the internal energy together change only by the gravity, whatever the length of the step.  Use it with cnsteep=0.6d0: with nvpred=3, cn1=0.4d0 and cn3=0.6d0 then keep the energy as well as shorter steps do without it.  For nintvar=2, shared steps and no cooling.  0, the default: off (heatbal.f90)
      ntie=0 ! with ntie>0 (256 is the value to use) the few light particles that ask for the shortest steps go with the flow of their neighbours instead.  The viscosity heats some of the lightest particles of two stars that touch to a hundred times the temperature of the gas around them; they fall into the stars like that, each swings in the small hole that its pressure keeps open, and one of them, 5.d-9 of the mass, can make the step of all the others four or five times shorter until the end of the run.  At most ntie particles are looked at in a step, those with the shortest limits; one that is lighter than tielight times the mean mass of its neighbours moves with them, and among them to the place where their pressure leaves it at rest, without swinging about it; they get its momentum and, as heat, the energy of that motion.  Mass, momentum and energy are kept as without it.  For nheatbal=1, no relaxation.  At most 1024.  0, the default: off (tie.f90)
      tielight=0.1d0 ! with ntie>0: a particle is light if its mass is less than tielight times the mean mass of its neighbours
      nfew=0 ! with nfew not 0 (-85 is the value to use, or -1: -85 on one gpu from 500000 particles on, where it is worth most, and 0 elsewhere) the few particles that ask for the shortest steps make short steps of their own, and all the others a longer one.  In the code all the particles make the step of the one with the shortest limit; where two stars meet nearly head-on some hundreds of hot particles make it five to ten times shorter than the others need, and in a calm collision one particle is enough to make it twice as short.  Below 0: one particle in so many (-85: 1.2 per cent of them, at least 64); above 0: about nfew of them.  The long step is the shortest limit of the particles that are not among these, and at most fewratio times the shortest one of all.  Every pair with one of the few in it goes through the short steps, on both sides, with its density and smoothing length found again; the gravity and the other pairs make the long step.  Mass, momentum and energy are kept as without it.  For nheatbal=1, nintvar=2 and nav=3, one process, no relaxation; on one gpu with ngpusph=7, ngpusphprec=2, ngravdevtree=1, ngravtree=2 and neos=1 (nfast=1 sets all of these), or with the SPH on the cpus (ngpusph=0), where it pays only if the steps become more than twice as long.  ntie is not used then.  0, the default: off (fewstep.f90)
      fewratio=8.d0 ! with nfew: the step of the most is at most this many times the shortest limit of all, from 1.5 to 16.  The shorter, the more exact: the energy changes with about the square of the long step
!     the final timestep dt is the minimum of dt_sph and dt_co for all particles i
      computeexclusivemode=0   ! set this to 1 if on machine like grapefree with gpus in compute exclusive mode; set this to 0 on supercomputers like lincoln
      omega_spin=0.d0 ! angular rotation rate of star, used in nrelax=1 relaxations to give a rigidly rotating model
      ppn=16 ! cpu cores per node, used to spread the gravity processes over nodes
      neos=1 ! 0 for polytropic equation of state (eos), 1 for ideal gas + radiation pressure, 2 for tabulated eos
      nselfgravity=1 ! 0 if just do gravity to point particles, 1 if self-gravitating
      gam=5.d0/3.d0 ! leave this set at a reasonable value even if using neos=1 or 2 (because the value of gam is used in estimating the local sound speed in balav3.f)
      reat=-1.d0 ! radius within which a point mass swallows SPH particles.  Negative disables eating
      starmass=1d0 ! mass of the polytrope to build, in solar masses
      starradius=1d0 ! radius of the polytrope to build, in solar radii
      ncooling=0 ! 0 if no cooling, otherwise radiative cooling
      nkernel=2 ! smoothing kernel: 0=cubic spline, 1=Wendland 3,3, 2=Wendland C4
      ngravhilo=1 ! GPU gravity only: 1 sends each position to the card as a float plus the float's remainder, so separations keep single precision however far the pair is from the reference point (the gas centre of mass), and with block timesteps the rounding of a pair's force cancels between its two particles.  0 sends the float alone, at the same cost for the whole system and about 15% less for the active particles of block steps, but a star far from that point loses digits in its close separations, and with nblock=1 momentum and angular momentum drift
      ngravtree=0 ! gravity solver.  0: direct sum, on the gpus if there are any.  1: tree on the cpus, O(N log N), using the threads of every rank and no gpu.  2: the same tree walked on the gpus (CUDA build, nleafgrav<=32).  -1: chosen once, from the number of particles, the threads, the ranks and the gpus, as the fastest: see ngravtreeauto.  The tree needs nselfgravity=1 (set when it is used) and does not conserve momentum and angular momentum to machine precision
      ngravtreeauto=-1 ! ngravtree=-1 only.  -1 (the default): with a gpu, the tree walked on the gpu (2) from the number of particles at which it is faster than the direct sum (0), a limit measured for the SPH that goes with the gravity (ngpusph as written, or the one the direct sum would have with ngpusph=-1; it depends on the threads per rank: see the line in log0.sph, and the user guide); below the smallest star measured (9966 particles) the choice of the earlier versions (the direct sum), and with ngpuperrank=0 the limits of the earlier versions (the direct sum below 299000).  With three or more gpus (ranks x ngpuperrank) the tree from 9966 particles with one rank and from 99954 with several.  A value of 0 or more: the direct sum is used below this number of particles and the tree walked on the gpu from it up, whatever the SPH.  With no gpu, the tree on the cpus (1).  0 is used for ngr=0, no self-gravity or an invalid tree setting.  The choice and why are written in log0.sph.  Measured on two kinds of node (a Threadripper with a RTX 4070 Ti SUPER, an EPYC with RTX PRO 6000 Blackwell): other hardware may need another value
      treeacc=0.45d0 ! opening angle theta of the tree (ngravtree=1 or 2): a node is used as a whole if theta^2 r^2 > (size_A + size_B)^2 and the nodes are farther apart than their softening lengths.  Smaller is more accurate and slower; 0 gives the direct sum
      nleafgrav=24 ! most particles in a leaf of the gravity tree (ngravtree=1 or 2; at most 32 for 2, a leaf being one warp of the gpu); the particles of a leaf share one Taylor series of the far field
      ngravoverlap=-1 ! 1 lets the gpus work while the cpus do something else, 0 does not; -1: 1, except for the direct sum on more than one gpu (ngravprocs>1 or ngpuperrank not 1), where it costs a little.  ngravtree=0: the far tiles start on the gpus before the smoothing lengths are solved; the result differs from 0 in the last bits of the force.  ngravtree=2: the visit of the tree is queued when the tree is made and collected after the pair loop; the same bits as 0.  Not used with nblock=1 for ngravtree=0, or with ngravtree=1
      ngravrebuild=1 ! ngravtree=1 or 2: how often the structure of the gravity tree (which particles share a node, and which node is the parent of which) is made, in steps.  1: every step, the default: the option is off unless it is written in sph.input, because it is faster only with few cpu threads for each gpu (see below) and changes the last digits.  k from 2 to 16: every k steps; in between the old structure is used with the positions, masses and smoothing lengths of the step (the sizes and moments of the nodes are made again each step, so the nodes only get less compact: more of them are opened, the accuracy of treeacc is kept).  The steps of a cycle use the structure made in its first one, at most k-1 steps old.  The structure is also made at the first step after the checkpoint restartrad.sph is written (every 1000 steps), so a run that goes on and one that starts from that file give the same bits; the result does not depend on how often out*.sph are written.  The result differs from k=1 in the last digits of the forces, and does not depend on the number of threads, the gpus or ngravoverlap.  It makes the step of the gpu shorter only where the cpus are what the gpu waits for, that is with few threads for each gpu: the whole collision of two Suns was 19% shorter with 8 threads on an H100 and on an L40S, and the same within 1% with 63 threads on an H100.  -1: automatic, 16 for the tree on the gpus (ngravtree=2) with at most 32 threads for each gpu and 1 otherwise, written in log0.sph; the result then depends on the number of threads only through that limit.  With the tree made on the gpu (ngravdevtree=1) see there; -1 is then 16.  Not used with block steps (nblock=1) or the direct sum (ngravtree=0), which give 1
      ngravorder=3 ! ngravtree=1 or 2: the order of the series of the far field, 3 or 4.  4 adds the octupole of the nodes and one more derivative of their force: at the same treeacc the errors are 4 to 7 times smaller, and with treeacc=0.60 the forces are still more accurate than those of 3 at 0.45 while the gravity takes less time.  Changes the result at the level of the error of the tree
      ngravdevtree=0 ! ngravtree=2 only.  1: the tree too is made on the gpu, not by the cpus, in the steps in which the SPH of the gpu holds all the particles (ngpusph with bit 1, one gpu, one rank, shared steps); the cpus make it otherwise.  The gpu does not wait for the cpus, whose number no longer matters for the gravity.  Another tree (its nodes are the cells of a space-filling curve) with other last digits: the forces are as accurate as those of a tree of the cpus with a treeacc 10% larger.  Its structure is the order of the particles along the curve, in which the gpu searches the neighbours too: with ngravrebuild=k that order is made every k steps, whatever the number of threads
      gravevtol=1.d-3 ! ngravevery>1 only: the relative error of the predicted gravity (root mean square) at which it is found again before ngravevery steps have passed.  0: no such limit
      ngravevery=1 ! how often the gravity is found, in steps.  1: every step, the default: the option is off unless written.  k (2 to 16): in one step of every k, and in the others each particle takes the straight line in time through its last two values; the step that finds the gravity again also gives the particles the velocity that the line made them lose (any gravity, shared steps, nrelax 0 or 1).  ngravevery*cn1 is at most 1.25, 4 steps with cn1=0.3: a larger value is made smaller, because a star gains energy when the lines are followed for longer.  Changes the result at the level of the error of the tree
      ngravbal=0 ! 1: the net force and the net torque that the gravity of a tree (ngravtree=1 or 2) gives the whole system, which are errors, are taken away from it in every step by the smallest possible correction, the acceleration of a rigid body, which does not deform a star.  The centre of mass stays where it is and the angular momentum is conserved much better.  It needs one process and shared steps (nblock=0).  0: the default, the bits of the version without the option
      teq=100d0 ! background temperature the cooling relaxes towards, in K.  Only used when ncooling>0
      tjumpahead=1d30 ! time after which a wide orbit is skipped rather than integrated, by advancing it analytically around the Kepler two-body solution.  The default never fires; any other value is honoured
      ndtoutafter=100 ! once a jump-ahead run (automatic jumping on) has lost its star, leaving a point mass as the only body, run on for this many dtout and stop, unless tf comes first
      rjump=1d30 ! fixed separation of the two stars beyond which a bound, receding orbit is skipped ahead by jumpahead, which advances it analytically around the Kepler two-body solution.  The default never fires.  Set this or rjumpfactor, not both, to turn on automatic jumping
      rjumpfactor=0d0 ! the alternative to rjump: a value above 0 makes the jump separation rjumpfactor times the larger tidal radius R*(M_other/M)^(1/3) of the two bodies, where R encloses rjumppercent percent of a body's mass.  It is remeasured at every output, so a star puffed up by earlier passages must recede farther before it jumps.  The default never fires
      rjumppercent=95d0 ! the percentage of a body's mass enclosed by the radius R in the tidal radius that rjumpfactor multiplies.  Only used when rjumpfactor is set.  Must be above 0 and at most 100
      reentryfactor=1d0 ! after a jump the star is put back on the infalling branch of its orbit at reentryfactor times the separation it jumped from.  1 is what the published runs did: the tides the star feels on re-entry are no stronger than when it jumped.  Must be above 0 and at most 1.  A jump whose re-entry separation would lie inside periastron stops the run
      startfile1='sph.start1u' ! first body of the encounter, in out*.sph format, usually the last snapshot of a relaxation
      startfile2='sph.start2u' ! second body, same format as startfile1.  If absent, a single point mass of mass mbh is used
      startfile3='sph.start3u' ! third body of a triple, same format as startfile1
      binaryfile='input.bs'    ! text file describing the binary, read by bps and 2cr
      triplefile='input.3s'    ! text file describing the third body, read by bhe and tri
      bpbhfile='sph.bpbh'      ! text file giving the orientation angles and black hole mass, read by bph
      imagefile='sph.image'    ! ASCII picture that txt turns into a particle layout
      advectedfile='sph.passivelyAdvected' ! per-particle passively advected quantities, read by hyp when present
      eosfile='sph.eos' ! tabulated equation of state, read when neos selects a table
      opacityfile='sph.opacity' ! tabulated opacities, read when cooling needs them
      profilefile='eg.last1.muse_s2mm' ! stellar-evolution profile that erg builds its star from
      throwaway=.true. ! when skipping ahead, discard the debris and the material the accretor has taken, keeping only the surviving body and the point masses
      internal_energy_fraction=0d0 ! how much of a particle's specific internal energy counts toward unbinding it when compbest3 sorts particles into components.  0 leaves it out, as Nandez, Ivanova & Lombardi (2014) argue for; 1 counts all of it, as in Kremer et al. (2022)
      stellarevolutioncodetype=1 ! which code wrote profilefile, since the column layouts differ
      boxx=0d0 ! period in x of a periodic box running from -boxx/2 to boxx/2.  0 leaves x open
      boxy=0d0 ! period in y, as for boxx
      boxz=0d0 ! period in z, as for boxx
      hgroup=32 ! neighbour search of the smoothing-length solve.  N>0: one search of the tree for each group of N particles that are consecutive in the tree (N at most 256), which is faster; 0: one search for each particle.  The results are the same bits for any N and any number of threads, but a build that fuses multiplications and additions (MARCH, aarch64) can differ in the last bit of a sum.  Not used in periodic boxes, with dynhco>0 or with block steps that divide the particles between the ranks
      nhdf5=0 ! snapshot format: 0 writes out*.sph only, 1 writes out*.h5 (HDF5) as well, 2 writes out*.h5 only.  1 and 2 need a build made with make HDF5=1.  2 leaves no out*.sph, which startfile1 and splash read, so use it only to analyse a run.  restartrad.sph is always written in the native format

      ngpusph=0 ! SPH work done on the GPUs, a bit mask: 0, 1, 3 or 7; or -1.  0 (the default): all on the CPUs, the code as it was.  -1 chooses from the configuration (see below); it is off unless asked for, and with a CUDA build it is the value recommended for speed, together with ngravtree=-1.  Bit 1 (value 1): the smoothing lengths, the densities and the other sums of the SPH and the neighbour lists are solved and made on the GPU, with the same bits as the CPU (the sums are made in the order of the particle index, in double precision without fused multiply-add).  Bit 4 (value 4, ngpusph=7): the candidate lists of the smoothing-length search are kept on the GPU between steps (Verlet lists, the margin is ngpusphskin) and the results are the bits of ngpusph=3.  Bit 2 (value 2, always with bit 1, so ngpusph=3): the pair sums of the forces (div v and curl v, the accelerations, du/dt, with Balsara's viscosity) are made on the GPU too, with the terms and the order of the sums of the CPU, so that the bits are those of the CPU except where a pair approaches and the root of its viscosity term is taken (sqrt on the GPU, pow on the CPU).  What the GPU cannot do is done by the CPUs for the whole step and a line of log0.sph says why (CPU build, Metal build, MARCH, periodic box, dynhco>0, nav=4 or nintvar=3 for the forces, block steps and the first step of a run for bit 1); a particle with more than 128 candidates is solved by 32 threads of the GPU together, and by the CPU if it has more than 2048  -1: chosen once, when the number of particles is known, from nothing but the configuration (never a time), as the fastest: no GPU, MARCH, a periodic box or dynhco>0: 0; nav=4 or nintvar=3: 1; the tree on the GPU or on the CPUs, or no gravity: 7; the direct sum on two GPUs (ranks x ngpuperrank = 2): 7 below 450000 particles and 1 from there; on three or more GPUs: 7; with ngpuperrank=0 (not measured): 1; the direct sum on one GPU: 7 with at most 8 threads per rank (and below the smallest star measured, 9966 particles, 0 with 32 threads or more); with 9 to 31 threads 7 below 450000 particles and 0 from there; with 32 to 47 threads 7 below 150000 particles and 0 from there; with 48 threads or more 7 below 75000 particles and 0 from there; these two limits are for a GPU of the strong class, and for one of the mid class (ngpuclass) they are 75000 and 40000.  With ngravtree=-1 too (and ngravtreeauto=-1) the two are chosen together, as the fastest pair (see ngravtree).  The choice and why are written in log0.sph.  Measured on two kinds of node (a Threadripper with a RTX 4070 Ti SUPER, an EPYC with RTX PRO 6000 Blackwell), the limits of the direct sum on one GPU then moved after a check on a third (a Xeon 8480C with a H100) and were made to depend on the class of the GPU (the number of its multiprocessors, ngpuclass; the Threadripper is the only mid one); with three or more GPUs the choice was measured on 4 H100 and on 8 RTX PRO 6000 only: other hardware may need other rules
      ngpusphcheck=0 ! 0, 1, 2 or 3 (a bit mask).  Bit 1 (value 1): whatever ngpusph=1 puts on the GPU is also done on the CPUs and compared, and the run stops at the first particle that differs.  Bit 2 (value 2): the forces of ngpusph=3 are also made by the CPUs, on the same data, and the differences are written to log0.sph at each step (the run goes on with the CPU results).  A diagnostic, slower than either alone
      ngpusphskin=0.3d0 ! margin of the Verlet lists of bit 4 of ngpusph (ngpusph=7), as a fraction of the search radius: the candidates of the smoothing-length search are kept this much further out and used while they are complete (a larger margin makes them last longer and the lists longer).  The results do not depend on it
      ngpusphprec=0 ! the precision of the SPH made on the GPU (ngpusph=3 or 7).  0: double.  1: the terms of the pairs of the forces are made in single precision (the differences of positions and velocities in double precision, rounded to float; the sums in double precision), the smoothing lengths and the densities stay in double precision.  2: these are in single precision too, with div v and curl v; a position is given to the kernels as the sum of two floats, so the distance of two particles is right to the last bit of a float, and the integration, the pressure and the energies stay in double precision.  With one GPU, ngravtree=2 and ngravdevtree=1 the particles then stay on the GPU from one step to the next, and the number of threads hardly matters.  About 1e-6 of the acceleration of a particle is lost: the results are not the bits of 0, and they are the same bits in every run.  Never the default: qualified with the tolerances (accelerations 1e-4, du/dt 1e-3 of the largest, energy, momentum and angular momentum drifts within 2 times the CPU's)
      ngpuclass=-1 ! the class of the GPU for the limits of the automatic ngpusph=-1 with the direct sum on one GPU and 32 or more threads per rank (see ngpusph).  -1 (the default): from the number of multiprocessors that the GPU says it has (rank 0 reads it; the smallest of the GPUs it sees): mid (1) below 100, strong (2) from 100 up or when the number cannot be read (a RTX 4070 Ti SUPER has 66, a H100 132, a RTX PRO 6000 Blackwell 188).  1 or 2: the class written by hand, so that the choice is the same on machines of different kinds, or to try the other one.  The number of multiprocessors is a coarse hint of the speed of the GPU, and the limits of the two classes were measured on three machines only (one mid, two strong): other hardware may need other limits.  When the class decides, the line of log0.sph of the choice says the class and the number read

      nfast=0 ! 1: the settings for shorter runs that the documentation advises for collisions and encounters of stars, all together, in place of the defaults: ngravtree=2, nleafgrav=24, ngravorder=4, treeacc=0.60, ngravrebuild=-1, ngpusph=7, hnewton=3.d-4, cnsteep=0.6, nvpred=3, nheatbal=1, cn1=0.4 (0.6/alpha with alpha above 1.5), cn3=0.6, ntie=256 and, with a gpu, nfew=-1 (both with nrelax=0), ngravevery=3, gravevtol=1.d-3, ngravbal=1, ngpusphprec=2 and ngravdevtree=1.  Any of them that is written in sph.input keeps the value written there.  Without an NVIDIA gpu ngravtree=1 and the SPH stays on the cpus; with nintvar=1 or cooling, where nheatbal cannot be used, cn1=0.3 (0.3/alpha with alpha above 1), cn3=0.3 and ngravevery=4; with block steps (nblock=1) those that need shared steps (nvpred, nheatbal, cn1, cn3, ntie, nfew, ngravevery, gravevtol, ngravbal) stay at their defaults.  The results are not the bits of the defaults, and as accurate (see the page on the settings for shorter runs).  0: the default, every option as it is written

      open(12,file='sph.input',err=100,STATUS='OLD')
      read(12,input)
c     nfast=1: the settings for shorter runs take the places of the defaults, and sph.input is read again: what is written there wins
      if(nfast.ne.0 .and. nfast.ne.1) stop 'init: nfast must be 0 or 1'
      if(nfast.eq.1) then
         itreeok=0
         call gpu_tree_available(itreeok)
         if(itreeok.eq.1) then
            ngravtree=2
            ngpusph=7
            ngpusphprec=2
            ngravdevtree=1
         else if(nselfgravity.ne.0) then
            ngravtree=1
         endif
         nleafgrav=24
         ngravorder=4
         treeacc=0.60d0
         ngravrebuild=-1
         hnewton=3.d-4
         if(cn4.ge.1.d29) cnsteep=0.6d0
         if(nblock.eq.0) then
            nvpred=3
            if(nintvar.eq.2 .and. ncooling.eq.0) then
               nheatbal=1
               cn1=min(0.4d0,0.6d0/max(1.d0,alpha))
               cn3=0.6d0
               ngravevery=3
               if(nrelax.eq.0) ntie=256
               if(nrelax.eq.0 .and. itreeok.eq.1) nfew=-1
            else
               cn1=0.3d0/max(1.d0,alpha)
               cn3=0.3d0
               ngravevery=4
            endif
            gravevtol=1.d-3
            ngravbal=1
         endif
         rewind(12)
         read(12,input)
      endif
      if(rjump.lt.1.d30 .and. rjumpfactor.gt.0.d0)
     $     stop 'init: set rjump or rjumpfactor in sph.input, not both'
      if(rjumppercent.le.0.d0 .or. rjumppercent.gt.100.d0)
     $     stop 'init: rjumppercent must be above 0 and at most 100'
      if(reentryfactor.le.0.d0 .or. reentryfactor.gt.1.d0)
     $     stop 'init: reentryfactor must be above 0 and at most 1'
      if(hgroup.lt.0 .or. hgroup.gt.256)
     $     stop 'init: hgroup must be between 0 and 256'
      if(ngpusph.ne.-1 .and. ngpusph.ne.0 .and. ngpusph.ne.1 .and. ngpusph.ne.3 .and. ngpusph.ne.7)
     $     stop 'init: ngpusph must be -1, 0, 1, 3 or 7 (bit 2, the forces, needs bit 1; bit 4 needs bits 1 and 2)'
      if(ngpusphprec.lt.0 .or. ngpusphprec.gt.2) stop 'init: ngpusphprec must be 0, 1 or 2'
      if(ngpusphskin.le.0.d0 .or. ngpusphskin.gt.2.d0)
     $     stop 'init: ngpusphskin must be above 0 and at most 2'
      if(ngpusphcheck.lt.0 .or. ngpusphcheck.gt.3)
     $     stop 'init: ngpusphcheck must be between 0 and 3'
c     snapshots in HDF5 need the writer, which only make HDF5=1 builds in;
c     ignoring the request in silence would leave a run with no snapshots
      if(nhdf5.lt.0 .or. nhdf5.gt.2)
     $     stop 'init: nhdf5 must be 0, 1 or 2'
      if(nhdf5.gt.0 .and. hdf5avail().eq.0)
     $     stop 'init: nhdf5>0 needs a build with make HDF5=1'
c     dynamic softening: the limits apply only with dynhco=2 and at least one
c     of them set.  Otherwise dynhco=2 runs exactly as dynhco=1.
      hcolim=dynhco.eq.2 .and. (hcomin.gt.0.d0 .or. hcomax.gt.0.d0)
c     block timesteps: every particle counts as active until the block
c     stepper starts (the start-up force calculation needs all of them)
      actblk=.true.
      refblk=.false.
      blkdist=.false.
      blkrestart=.false.
      blksync=.false.
      blkfull=.false.
      close(12)

c     periodic box: the nearest-image separations assume no gravity (which
c     would need an Ewald sum)
      periodic=boxx.gt.0.d0 .or. boxy.gt.0.d0 .or. boxz.gt.0.d0
      if(periodic .and. ngr.ne.0) then
         if(myrank.eq.0) write(69,*)
     $        'init: a periodic box needs ngr=0'
         stop 'init: periodic box needs ngr=0'
      endif

c     A tjumpahead the user has actually chosen is stored negated, which is how
c     changetf is told to leave it alone.  Without that, changetf clears the
c     jump time at the first output dump and the jump never happens.  The
c     default of 1d30 is left positive, so a run that never asked for a jump
c     behaves exactly as before.  Negating again on a restart is harmless
c     because the value is already negative by then.
      if(tjumpahead.gt.0.d0 .and. tjumpahead.lt.1.d30)
     $     tjumpahead=-tjumpahead

c     nintvar=12 asks for the entropic variable a while the drag is on, because
c     it is exactly conserved there and so adds no entropy noise, and then for
c     the specific internal energy u, because a is not conserved once shocks
c     matter.  Run as nintvar=1 and record that a handover is still due.
      gam1maxdev=0.d0
      iswitchtou=0
      if(nintvar.eq.12) then
         nintvar=1
         iswitchtou=1
      endif
c     nintvar=32 is the same bargain with the buoyancy ln A, which is the true
c     entropy of an ideal gas plus radiation rather than the entropy of a
c     gam-law gas, and so does not need Gamma_1 to stay near gam.  The digits
c     read in order, as for 12: 3 first, then 2.
      if(nintvar.eq.32) then
         nintvar=3
         iswitchtou=1
      endif

      call set_nusegpus         ! if using gpus, this sets nusegpus=1 *and* nselfgravity=1

c     the tree gravity (gravtree.f90) is collected as the gpu's is: nusegpus=1 and
c     self-gravity, every rank (up to ngravprocsmax of them) does the gravity of its
c     own range of particles
      if(ngravtree.lt.-1 .or. ngravtree.gt.2) stop 'init: ngravtree must be -1, 0, 1 or 2'
      if(ngravtreeauto.lt.-1) stop 'init: ngravtreeauto must be -1 or not negative'
      if(ngpuclass.ne.-1 .and. ngpuclass.ne.1 .and. ngpuclass.ne.2) stop 'init: ngpuclass must be -1, 1 or 2'
      if(ngpuperrank.lt.0) stop 'init: ngpuperrank must not be negative'
      if(ngravhilo.ne.0 .and. ngravhilo.ne.1) stop 'init: ngravhilo must be 0 or 1'
      if(ngravoverlap.lt.-1 .or. ngravoverlap.gt.1) stop 'init: ngravoverlap must be -1, 0 or 1'
      if(ngravrebuild.eq.0 .or. ngravrebuild.lt.-1 .or. ngravrebuild.gt.16) stop 'init: ngravrebuild must be -1 or from 1 to 16'
      if(ngravorder.ne.3 .and. ngravorder.ne.4) stop 'init: ngravorder must be 3 or 4'
      call gt_order(ngravorder,treeacc,max(nleafgrav,1),max(nnopt,1))
      if(ngravdevtree.ne.0 .and. ngravdevtree.ne.1) stop 'init: ngravdevtree must be 0 or 1'
      if(ngravevery.lt.1 .or. ngravevery.gt.16) stop 'init: ngravevery must be from 1 to 16'
      if(ngravbal.lt.0 .or. ngravbal.gt.1) stop 'init: ngravbal must be 0 or 1'
      if(gravevtol.lt.0.d0) stop 'init: gravevtol must not be negative'
      if(nvpred.lt.1 .or. nvpred.gt.3) stop 'init: nvpred must be 1, 2 or 3'
      if(hnewton.lt.0.d0 .or. hnewton.gt.1.d-3) stop 'init: hnewton must be from 0 to 1.d-3'
      if(cnsteep.ne.0.d0 .and. cnsteep.lt.0.1d0) stop 'init: cnsteep must be 0 (off) or at least 0.1'
      if(nheatbal.lt.0 .or. nheatbal.gt.1) stop 'init: nheatbal must be 0 or 1'
      if(ntie.lt.0 .or. ntie.gt.1024) stop 'init: ntie must be from 0 to 1024'
      if(ntie.gt.0 .and. .not.(tielight.gt.0.d0 .and. tielight.le.0.5d0)) stop 'init: tielight must be above 0 and at most 0.5'
      if(nfew.gt.0 .and. nfew.lt.64)
     $     stop 'init: nfew must be 0 (off), at least 64, or below 0 (one particle in so many; -85 is the value to use)'
      if(nfew.lt.-1 .and. nfew.gt.-10) stop 'init: nfew=-k means one particle in k, and k must be at least 10'
      if(nfew.ne.0 .and. .not.(fewratio.ge.1.5d0 .and. fewratio.le.16.d0)) stop 'init: fewratio must be from 1.5 to 16'
      if(cnsteep.ne.0.d0 .and. cn4.lt.1.d29) stop 'init: cnsteep does not work with cn4'
c     ngravtree=-1 (automatic): which of 0, 1 and 2 is used is decided in gravtree_auto, called by the first gravquant, when the number of
c     particles is known; here only whether there is a gpu that can walk the tree is found (ngravgpuok, in the block below)
      ngravgpuok=0
      itreeok=0
      if(ngravtree.eq.-1) call gpu_tree_available(itreeok)
      if(ngravtree.eq.2) then
c     the visit of the tree on the gpus needs the library with CUDA (the cpu build and the Metal one say no)
         call gpu_tree_available(itreeok)
         if(nusegpus.eq.0 .or. itreeok.eq.0) then
            write(69,*) 'ngravtree=2 needs the build with CUDA (make gpu, on a node with NVIDIA gpus)'
            stop 'init: ngravtree=2 needs the CUDA build'
         endif
         if(nleafgrav.gt.32) stop 'init: ngravtree=2 needs nleafgrav<=32 (a leaf is one warp of the gpu)'
      endif
      if(ngravtree.gt.0) then
         nusegpus=1
         nselfgravity=1
c     ngravtree=1 does the gravity on the cpus: every rank (up to ngravprocsmax) does its range.  ngravtree=2 is on the gpus as the
c     direct sum is: the number of gravity processes is found below, from the gpus of the node
         if(ngravtree.eq.1) ngravprocs=min(nprocs,ngravprocsmax)
         if(treeacc.lt.0.d0) stop 'init: treeacc must not be negative'
         if(nleafgrav.lt.1) stop 'init: nleafgrav must be at least 1'
      endif

c      call system('env')

      if(nusegpus.gt.0 .and. ngravtree.ne.1) then
         call get_gpu_count(actual_gpu_count,myrank)
         call getenv('SLURM_GPUS_ON_NODE', slurm_gpu_count_str)
!     Convert the string to an integer
         read(slurm_gpu_count_str, *, IOSTAT=ierr) slurm_gpu_count
c         write(200+myrank,*) slurm_gpu_count, ierr
         if(ngravtree.eq.-1 .and.
     $        ((ierr == 0 .and. slurm_gpu_count.gt.0) .or.
     $        actual_gpu_count.gt.0)) then
            ngravgpuok=1
c     a gpu build whose library cannot walk the tree (Metal) keeps the direct sum
            if(itreeok.eq.0) ngravgpuok=2
         endif
         if (ierr == 0 .and. slurm_gpu_count.gt.0) then
            if(ngravprocs.eq.0 .or. abs(ngravprocs).gt.slurm_gpu_count)then
               ngravprocs=-slurm_gpu_count
            endif
         else
            if(actual_gpu_count.le.0) then
               actual_gpu_count=max(abs(ngravprocs),1)
            endif
            if(ngravprocs.eq.0 .or.
     $           abs(ngravprocs).gt.actual_gpu_count)then
               ngravprocs=-actual_gpu_count
            endif
         endif
      endif

c      write(300+myrank,*)'ngravprocs=',ngravprocs

      if(nitpot.ne.1 .and. ngr.ne.0) then
         if(myrank.eq.0) then
            write(69,*)'Gravitational potential energy is calculated at'
            write(69,*)'every iteration: the variable NITPOT is'
            write(69,*)'deprecated, and the value you set for it will'
            write(69,*)'no effect.'
         endif
      endif

      if(startfile2.ne.'sph.start2u') then
         inquire(file=startfile2,exist=fileexists)
         if(.not. fileexists) then
            write(69,*) 'startfile2 given in sph.input does not exist'
            call mpi_finalize(ierr)            
            stop
         endif
      endif

      if(myrank.eq.0 .and. ncooling.gt.0) write(69,*)
     $     'background temperature teq=',teq

      if(cn1.lt.0.d0 .or. cn2.lt.0.d0 .or. cn3.lt.0.d0 .or.
     $     cn4.lt.0.d0 .or. cn5.lt.0.d0 .or. cn6.lt.0.d0 .or.
     $     cn7.lt.0.d0) then
         write(69,*) 'strange cn:',cn1,cn2,cn3,cn4,cn5,cn6,cn7
         stop
      endif

      if(ngr.ne.0 .and. nusegpus.eq.0) then
         ngravprocs=nprocs
         if(myrank.eq.0) then
            write(69,*)'using cpus to calculate gravity w/ ngravprocs=',
     $           ngravprocs
         endif
      endif

c      if(myrank.eq.0 .and. ngr.gt.0 .and. ngravprocs.eq.0) then
c         write(69,*) 'need to have at least one gravity process'
c         write(69,*) 'make sure ngravprocs is set in sph.input'
c         stop
c      endif

      if(ngr.eq.0 .and. ngravprocs.ne.0) then
         ngravprocs=0
         if(myrank.eq.0)
     $        write(69,*)'because ngr=0, we are setting ngravprocs=0'
      endif

      autotf=.false.
      autojump=rjump.lt.1.d30 .or. rjumpfactor.gt.0.d0
      if(myrank.eq.0 .and. rjumpfactor.gt.0.d0) write(69,*)
     $     'rjump will be',rjumpfactor,'times the larger tidal radius',
     $     ' from the radius enclosing',rjumppercent,'% of the mass'
      if(myrank.eq.0 .and. (autojump .or. abs(tjumpahead).lt.1.d30))
     $     write(69,*)'a jump will put the star back at',reentryfactor,
     $     'times the separation it jumped from'
      tfcap=1.d30
      tfrestart=1.d30
      if(tf.lt.0.d0 .or. autojump) then
         autotf=tf.lt.0.d0
         tf=abs(tf)
      endif
c     ecc*.sph and jumpahead*.sph are opened in energy_setup, numbered like
c     energy*.sph and log*.sph

      return

 100  stop 'init: error reading input file sph.input'

      end
************************************************************************
      subroutine auto_limits(nmeas,ntree,nsph7,gcls)
c     The measured limits of the automatic choices, in numbers of particles.  Source: the step time of ngravtree 0
c     and 2 x ngpusph 0, 1 and 7 for relaxed Suns of 9966, 19938, 30090, 50160 and 99954 particles (and the stars and collisions of 199908 to 499860 particles)
c     with 7, 16, 32 and 63 threads per rank, on a RTX 4070 Ti SUPER with a Threadripper 7980X and on a RTX PRO 6000 with an EPYC 9335; the limits of
c     the direct sum on one GPU (nsph7) were then moved after a check on a third machine, a H100 with a Xeon 8480C (20 cells of 19938 to 499860
c     particles with 16, 32, 48 and 63 threads, the four pairs of ngravtree 0 or 2 and ngpusph 0 or 7).
c     The rule knows how fast the GPU is only by its class (auto_gpuclass: mid or strong, from the number of multiprocessors), and only for the limits of the direct sum on one GPU with 32 threads or more (nsph7(3,1) and nsph7(4,1)):
c     each limit is a number that gives the smallest loss in the worst cell of the machines of its class (the mid class has one machine, the strong one two).
c     c: the class of the threads per rank: 1: at most 8, 2: 9 to 31, 3: 32 to 47, 4: 48 or more.  g: the GPUs the gravity processes use (ranks x
c     ngpuperrank): 1: one GPU, 2: two GPUs (2 ranks of 8 threads, or one rank of 16 with ngpuperrank=2), 3: three or more GPUs with one rank (4 and 8 GPUs measured), 4: three or more with several ranks (4 and 8 GPUs measured),
c     5: ngpuperrank=0 (all the devices of the node divided among the ranks): not measured, the limits of the earlier versions (tree from 299000, ngpusph=1 for the direct sum).
c       nmeas: the smallest star measured; below it the choice stays what the earlier versions gave
c       ntree(r,c,g): the tree walked on the GPU is faster than the direct sum from this number of particles up, when the SPH is done as in row r:
c         r=1 ngpusph=-1 as well (the pair is the fastest together: the tree with the SPH on the GPU, 7), r=2 ngpusph=0, r=3 ngpusph=1, r=4 ngpusph=3 or 7
c       nsph7(c,g): the direct sum: ngpusph=7 below this number of particles, from it up 0 (the SPH on the CPUs) with one GPU, 1 with two; with three or more GPUs 7 whatever the number of particles
c       gcls: the class of the GPU (auto_gpuclass): 1 mid, 2 strong.  Only nsph7(3,1) and nsph7(4,1) depend on it (the SPH on the CPUs against the SPH on the GPU, one GPU, 32 threads or more)
      integer nmeas,ntree(4,4,5),nsph7(4,5),gcls
      integer i,j
      nmeas=9966
c     one GPU: with the SPH on the GPU (rows 1 and 4) the tree wins from the smallest star measured, up to 16% (7 threads); with ngpusph=1 from 25000; with
c     the SPH on the CPUs (row 2) the tree wins only from 75000 with 48 or more threads (n100, 63 threads: 13.8 against 16.6 ms on the Threadripper 7980X) and not before
c     450000 with fewer (the direct sum is 1 to 7% faster up to 399816 particles)
      do j=1,4
         ntree(1,j,1)=9966
         ntree(2,j,1)=450000
         ntree(3,j,1)=25000
         ntree(4,j,1)=9966
      enddo
      ntree(2,4,1)=75000
c     two GPUs (2 ranks of 8 threads, 1 rank of 16 with ngpuperrank=2): the tree wins from 19938 particles with the SPH on the GPU (10%; at 9966 the direct
c     sum is 7% faster with 2x8 threads and the same with 1x16), from 450000 with ngpusph=0 or 1 (at 199908 to 399816 the direct sum is 1.5 to 6% faster)
      do j=1,4
         ntree(1,j,2)=15000
         ntree(2,j,2)=450000
         ntree(3,j,2)=450000
         ntree(4,j,2)=15000
      enddo
c     three or more GPUs with one rank (class 3, ngpuperrank=3 or more): the tree from the smallest star measured, 9966 particles, whatever ngpusph is, and ngpusph=7 for the direct sum.  Measured, mean step of the window, one repetition, one rank with
c     all the GPUs and 63 threads, on 4 H100 (a node with two Xeon 8480C) and on 8 RTX PRO 6000 (an EPYC 9335): 4 GPUs, 9966 particles (mean of three repetitions) 3.41 ms with the tree and 7, 3.77 with the direct sum and 7, 4.92 (one repetition) with the direct sum and 1 (what the
c     earlier versions chose); 99954 particles 6.34, 11.25 and 11.41; 199908 (a Sun of 99954 particles split in two) 11.02, 22.18 and 20.90; 499860 17.34, 53.57 and 52.60; 8 GPUs, 99954 particles 7.81, 8.46 and 9.70; 499860 16.91, 27.06 and 26.48.
c     The tree is ahead from 99954 particles with 7, 16 and 32 threads too (4 GPUs, 7 threads, 99954 particles: 10.02, 13.63 and 32.92).  At 9966 particles (three repetitions) it is 9% to 11% ahead with 7, 32 and 63 threads and 4 GPUs (2.92 ms against 3.23, 2.83 against 3.07, 3.41 against 3.77), and 20% behind with 16 (4.25 ms
c     against 3.54 with the direct sum and 7).  The direct sum with 7 against 1: 3.77 against 4.92 ms at 9966 particles and 4.02 against 5.24 at 30090 (4 GPUs, 63 threads), from 99954 to 199908 particles 1 is ahead by at most 6% (the star of
c     199908 particles 20.90 against 22.18) and 7 by up to 23% (the start of the collision of 199908 particles 19.36 against 23.83), and 1 is ahead by 2% (63 threads) to 5% (32 threads) at 499860 with 4 GPUs, while with 8 GPUs and 16 threads 7 is far
c     ahead (499860 particles 30.34 ms against 52.01)
      do j=1,4
         do i=1,4
            ntree(i,j,3)=9966
         enddo
      enddo
c     three or more GPUs with several ranks (class 4): the tree from 99954 particles, the second smallest star measured, whatever ngpusph is, and ngpusph=7 for the direct sum.  Each rank builds the whole tree, so the tree is ahead later than with one rank:
c     (mean step, one repetition; three for the cells of 8 ranks) 4 ranks of 15 threads with a GPU each (4 H100): the direct sum with 7 takes 3.22 ms at 30090 particles against 3.51 with the tree, 9.11 against 8.72 at 99954, 22.56 against 16.44 at 199908 (the star) and 62.04 against 35.20 at 499860;
c     2 ranks of 2 GPUs and 31 threads: the tree is ahead from 30090 particles (3.23 ms against 3.61); 8 ranks of 7 threads with a GPU each (8 RTX PRO 6000): the direct sum is ahead up to 199908 particles (99954: 5.96 ms against 7.29 with the
c     tree; 199908: 12.86 against 14.01) and the tree at 499860 (23.77 against 27.39).  The limit 99954 loses 22% in the last cell (8 ranks, 99954 particles) and 12% at 30090 particles with 2 ranks of 2 GPUs
      do j=1,4
         do i=1,4
            ntree(i,j,4)=99954
         enddo
      enddo
c     ngpuperrank=0 (class 5): not measured, the limits of the earlier versions
      do j=1,4
         do i=1,4
            ntree(i,j,5)=299000
         enddo
      enddo
c     the direct sum on one GPU: ngpusph=7 below the limit and 0 (the SPH on the CPUs) from it up, and always 7 with at most 8 threads.  With 9 to 31 threads the limit is
c     450000 (399816, 16 threads: 70.7 ms with 7, 91.3 with 0; 499860: 105.0 and 100.0).  With 32 threads or more it depends on how fast the GPU is against the CPUs: it is lower for
c     the mid class (the RTX 4070 Ti SUPER, 66 multiprocessors, with a Threadripper 7980X) than for the strong one (the RTX PRO 6000 Blackwell, 188, with an EPYC 9335, and the H100, 132,
c     with a Xeon 8480C); the class is the number of multiprocessors (auto_gpuclass).  Strong class, 32 to 47 threads: 150000 (99954 particles: EPYC 14.3 ms with 0 and 10.6 with 7,
c     H100 20.1 and 16.1; 199908: H100 37.4 and 42.0; 499860: 0 wherever it was measured; any limit from 99955 to 199908 loses nothing in these cells).  Strong, 48 threads or more: 75000
c     (50160 particles: H100 63 threads 8.0 and 5.4, 48 threads 9.2 and 5.35; 99954: EPYC 63 threads 9.6 and 10.8, H100 63 threads 15.8 and 15.9 and 48 threads 16.6 and 15.6: from 50161 to 99954
c     the worst cell is the H100 at 48 threads, 6.2%, from 99955 up the EPYC loses 12.5%).  Mid class: 32 to 47 threads 75000 (50160 particles: Threadripper 9.3 and 7.9; 99954: 17.6 and 22.8),
c     48 threads or more 40000 (30090 particles, 63 threads: 4.6 and 4.3; 50160: 6.8 and 8.0; at 48 threads, the mean of three repetitions: 19938 particles 3.7 and 3.3, 50160 7.5 and 8.2, 99954 15.9 and 23.0;
c     199908 particles at 32 threads: 45.8 and 65.6).  The H100 times are the mean step, the others the median of the repetitions
      nsph7(1,1)=2000000000
      nsph7(2,1)=450000
      nsph7(3,1)=150000
      nsph7(4,1)=75000
      if(gcls.eq.1) then
         nsph7(3,1)=75000
         nsph7(4,1)=40000
      endif
c     two GPUs: 7 up to 450000, 1 from there (the CPUs never: 500000 particles, 1 rank of 16 threads: 56.8 ms with 1, 62.9 with 7, 110.7 with 0)
      do j=1,4
         nsph7(j,2)=450000
      enddo
c     three or more GPUs (classes 3 and 4): ngpusph=7 whatever the number of particles (see the cells above)
      do j=1,4
         nsph7(j,3)=2000000000
         nsph7(j,4)=2000000000
      enddo
c     ngpuperrank=0 (class 5): not measured, ngpusph=1 whatever the number of particles
      do j=1,4
         nsph7(j,5)=0
      enddo
      return
      end
************************************************************************
      subroutine auto_class(nthr,tcl,gcl)
c     the classes of the limits of auto_limits: threads per rank, and the GPUs of the gravity processes (ranks x ngpuperrank): 1 one, 2 two, 3 three or more with one rank, 4 three or more with several ranks, 5 ngpuperrank=0 (all the devices of the node divided among the processes; not measured)
      include 'starsmasher.h'
      integer nthr,tcl,gcl
      tcl=1
      if(nthr.ge.48) then
         tcl=4
      else if(nthr.ge.32) then
         tcl=3
      else if(nthr.ge.9) then
         tcl=2
      endif
      gcl=5
      if(ngpuperrank.ge.1) then
         gcl=3
         if(nprocs.gt.1) gcl=4
         if(nprocs*ngpuperrank.eq.1) gcl=1
         if(nprocs*ngpuperrank.eq.2) gcl=2
      endif
      return
      end
************************************************************************
      subroutine auto_gpuclass(gcls,nsm,desc)
c     the class of the GPU for the limits of auto_limits: 1 mid, 2 strong.  ngpuclass=1 or 2 (sph.input) says it; -1, the default, reads the number of multiprocessors of the GPU (get_gpu_sm_count:
c     the smallest of the GPUs the process sees): mid below nsmstrong=100 (1 to 99), strong from there up and when the number cannot be read (0).  Only rank 0 reads it, as init asks it for the number of GPUs;
c     the choice of rank 0 is the one all the ranks take (sph_auto broadcasts it), the other ranks take the strong class and their choice is overwritten.  nsm: the number read (0 if it was written or
c     could not be read); desc: what the log line says (blank if it is not rank 0)
      include 'starsmasher.h'
      integer gcls,nsm,nsmstrong
      parameter(nsmstrong=100)
      character*(*) desc
      character*24 ssm
      character*8 scl
      nsm=0
      gcls=2
      desc=' '
      if(ngpuclass.eq.1 .or. ngpuclass.eq.2) then
         gcls=ngpuclass
         scl='strong'
         if(gcls.eq.1) scl='mid'
         desc='(class '//trim(scl)//', written in ngpuclass)'
      else if(myrank.eq.0) then
         call get_gpu_sm_count(nsm,myrank)
         if(nsm.ge.1 .and. nsm.lt.nsmstrong) gcls=1
         scl='strong'
         if(gcls.eq.1) scl='mid'
         if(nsm.ge.1) then
            write(ssm,'(i0)') nsm
            desc='of class '//trim(scl)//' ('//trim(ssm)//' SMs)'
         else
            desc='of class strong (SMs not known)'
         endif
      endif
      return
      end
************************************************************************
      subroutine sph_forced(sforce,why)
c     ngpusph=-1: what the build and the physics fix, whatever the speed:  sforce=0: the CPUs do all of the SPH (no GPU code in this build or no GPU,
c     a build whose CPU code fuses multiplications and additions (MARCH), a periodic box, dynhco>0);  sforce=1: nav=4 or nintvar=3 (their forces stay on
c     the CPUs);  -1: the speed decides.  why says which.  (The GPU of the node is asked by rank 0 only, as init does: the choice of rank 0 is the one
c     all the ranks take.)
      include 'starsmasher.h'
      include 'mpif.h'
      integer sforce,ok,ngpu
      character*160 why
      call gpu_sph_available(ok)
      ngpu=0
      if(ok.ne.0 .and. myrank.eq.0) call get_gpu_count(ngpu,myrank)
      sforce=0
      why=' '
      if(ok.eq.0 .or. (myrank.eq.0 .and. ngpu.le.0)) then
         why='no GPU code in this build or no GPU'
      else if(ok.eq.2) then
         why='the CPU code of this build fuses multiplications and additions (MARCH)'
      else if(periodic) then
         why='periodic box'
      else if(dynhco.ne.0 .or. hcolim) then
         why='dynhco>0'
      else if(nav.eq.4 .or. nintvar.eq.3) then
         sforce=1
         why='nav=4 or nintvar=3 (the forces stay on the CPUs)'
      else
         sforce=-1
      endif
      return
      end
************************************************************************
      subroutine gravtree_auto
c     ngravtree=-1: chooses the gravity once, when the number of particles ntot is known (the first gravquant), from nothing but ntot, the threads
c     per rank, the ranks and the GPUs, so that the choice is the same in every run and every restart (never from a time measured).  The choice of
c     rank 0 is the one all the ranks take.  The settings that get_input makes for the value chosen are made here.
c       no gravity (ngr=0), no self-gravity (nselfgravity=0), or a tree that cannot be made (treeacc, nleafgrav): 0, the direct sum
c       no gpu (cpu build, or no gpu on the node): 1, the tree on the cpus
c       a gpu that cannot walk the tree (the Metal build), or nleafgrav>32 (a leaf is a warp of the gpu): 0
c       otherwise ngravtreeauto>=0, written by the user: 0 below ngravtreeauto particles, 2 (the tree walked on the gpus) from it up;
c         ngravtreeauto=-1 (the default): the faster of the two, from the limits measured in auto_limits, which depend on where the SPH is done:
c         if ngpusph is written, or fixed by the build and the physics (sph_forced), the limit of that SPH, and with ngpusph=-1 too the limit
c         of the pair (tree, SPH on the GPU) against the direct sum with the SPH that sph_auto gives it; below the smallest star measured
c         (nmeas) the direct sum, as before
      include 'starsmasher.h'
      include 'mpif.h'
      integer choice,ierr,nthr,row,tcl,gcl,nfrom,sforce,nmeas,ntree(4,4,5),nsph7(4,5)
!$    integer omp_get_max_threads
      character*240 why
      character*160 swhy
      character*40 desc,sdesc
      character*24 snum,sthr,sfrom
      character*48 sgcl
      character*420 msg
      nthr=1
!$    nthr=omp_get_max_threads()
      write(snum,'(i0)') ntot
      write(sthr,'(i0)') nthr
      choice=0
      if(ngr.eq.0) then
         why='ngr=0 (no gravity)'
      else if(nselfgravity.ne.1) then
         why='nselfgravity=0 (the tree needs self-gravity)'
      else if(treeacc.lt.0.d0 .or. nleafgrav.lt.1) then
         why='treeacc or nleafgrav not valid for a tree'
      else if(ngravgpuok.eq.0) then
         choice=1
         why='N='//trim(snum)//' and no GPU available'
      else if(ngravgpuok.eq.2) then
         why='N='//trim(snum)//' and a GPU that cannot walk the tree (Metal)'
      else if(nleafgrav.gt.32) then
         why='N='//trim(snum)//', a GPU, but nleafgrav>32 does not fit the tree on the GPU'
      else if(ngravtreeauto.ge.0) then
         write(sfrom,'(i0)') ngravtreeauto
         if(ntot.lt.ngravtreeauto) then
            why='N='//trim(snum)//' < ngravtreeauto='//trim(sfrom)//' and a GPU'
         else
            choice=2
            why='N='//trim(snum)//' >= ngravtreeauto='//trim(sfrom)//' and a GPU'
         endif
      else
c     the limit measured for the SPH that goes with the gravity: row 1 ngpusph=-1 as well, 2 ngpusph=0, 3 ngpusph=1, 4 ngpusph=3 or 7
c     (ntree does not depend on the class of the GPU: the strong one is passed)
         call auto_limits(nmeas,ntree,nsph7,2)
         call auto_class(nthr,tcl,gcl)
         call sph_forced(sforce,swhy)
         row=1
         sdesc='ngpusph=-1'
         if(ngpusph.ge.0) then
            row=2
            if(ngpusph.eq.1) row=3
            if(ngpusph.ge.2) row=4
            write(sdesc,'(a,i0)') 'ngpusph=',ngpusph
         else if(sforce.ge.0) then
            row=2+sforce
            write(sdesc,'(a,i0,a)') 'ngpusph=',sforce,' (build or physics)'
         endif
         nfrom=max(ntree(row,tcl,gcl),nmeas)
         write(sfrom,'(i0)') nfrom
         write(sthr,'(i0)') nthr
c     with one GPU the line is as it always was; with more it says how many
         sgcl=' '
         if(gcl.eq.2) sgcl=', two GPUs'
         if(gcl.eq.3) write(sgcl,'(a,i0,a)') ', ',nprocs*ngpuperrank,' GPUs'
         if(gcl.eq.4) write(sgcl,'(a,i0,a,i0,a)') ', ',nprocs*ngpuperrank,' GPUs, ',nprocs,' ranks'
         if(gcl.eq.5) sgcl=', ngpuperrank=0: not measured'
         if(ntot.lt.nfrom) then
            why='N='//trim(snum)//' < '//trim(sfrom)//' (the limit measured with '//trim(sdesc)//
     $           ' and '//trim(sthr)//' threads per rank'//trim(sgcl)//') and a GPU'
         else
            choice=2
            why='N='//trim(snum)//' >= '//trim(sfrom)//' (the limit measured with '//trim(sdesc)//
     $           ' and '//trim(sthr)//' threads per rank'//trim(sgcl)//') and a GPU'
         endif
      endif
      call mpi_bcast(choice,1,mpi_integer,0,mpi_comm_world,ierr)
      ngravtree=choice
      if(choice.gt.0) then
         nusegpus=1
         nselfgravity=1
         if(choice.eq.1) ngravprocs=min(nprocs,ngravprocsmax)
      endif
      if(myrank.eq.0) then
         if(choice.eq.0) desc='direct sum'
         if(choice.eq.1) desc='tree on the CPUs'
         if(choice.eq.2) desc='tree walked on the GPU'
         write(msg,'(a,i0,a)') 'gravity: ngravtree=-1 (auto): '//trim(why)//' -> ngravtree=',choice,' ('//trim(desc)//')'
         write(69,'(a)') trim(msg)
         write(6,'(a)') trim(msg)
      endif
      return
      end
************************************************************************
      subroutine sph_auto
c     ngpusph=-1: chooses the SPH work done on the GPUs once, when the number of particles ntot and the gravity are known (the first gravquant),
c     from nothing but the configuration, so that the choice is the same in every run and every restart (never from a time measured).  The choice
c     of rank 0 is the one all the ranks take; it is written to log0.sph.  What the build and the physics fix is in sph_forced (0: no GPU code, no GPU,
c     MARCH, a periodic box, dynhco>0; 1: nav=4 or nintvar=3).  Otherwise, from the measurements of auto_limits:
c       the tree on the GPU or on the CPUs, or no gravity: 7
c       the direct sum on three or more GPUs (ranks x ngpuperrank): 7; with ngpuperrank=0, not measured: 1
c       the direct sum on one GPU: by threads per rank and number of particles (nsph7 of auto_limits): 7 below the limit, 0 from it up; with 32 threads or more the limits depend on the class of the GPU
c       (auto_gpuclass, ngpuclass), which the log line then says
c       (the choice of the earlier versions stays below the smallest star measured, nmeas)
      include 'starsmasher.h'
      include 'mpif.h'
      integer choice,ierr,sforce,nthr,tcl,gcl,nmeas,lim,slow,shigh,ntree(4,4,5),nsph7(4,5),gcls,nsm
!$    integer omp_get_max_threads
      character*160 why
      character*64 cdesc
      character*24 snum,sthr,slim,sgpu
      character*420 msg
      nthr=1
!$    nthr=omp_get_max_threads()
      write(snum,'(i0)') ntot
      write(sthr,'(i0)') nthr
      write(sgpu,'(i0)') nprocs*ngpuperrank
      call sph_forced(sforce,why)
      choice=sforce
      if(sforce.lt.0) then
         call auto_class(nthr,tcl,gcl)
c     the class of the GPU matters only for the direct sum on one GPU, from the smallest star measured, with 32 threads or more (nsph7(3,1) and nsph7(4,1)): it is read only then
         gcls=2
         cdesc=' '
         call auto_limits(nmeas,ntree,nsph7,gcls)
         if(ngravtree.eq.0 .and. ngr.ne.0 .and. gcl.eq.1 .and. tcl.ge.3 .and. ntot.ge.nmeas) then
            call auto_gpuclass(gcls,nsm,cdesc)
            call auto_limits(nmeas,ntree,nsph7,gcls)
         endif
         if(ngravtree.eq.0 .and. ngr.ne.0) then
c     the direct sum: ngpusph=slow below the limit, shigh from it up
            lim=nsph7(tcl,gcl)
            slow=7
            shigh=0
            if(gcl.eq.2) shigh=1
            if(gcl.eq.5) then
               slow=1
               shigh=1
            endif
            if(ntot.lt.nmeas) then
c     below the smallest star measured the choice stays what the earlier versions gave: with one GPU 7 with at most 8 threads, 0 with 32 or more, in between 7
c     below 300000; with several 1
               slow=7
               shigh=0
               lim=0
               if(nthr.le.8) lim=2000000000
               if(nthr.ge.9 .and. nthr.le.31) lim=300000
               if(gcl.ge.2) then
                  slow=1
                  shigh=1
               endif
            endif
            write(slim,'(i0)') lim
            if(lim.ge.2000000000) then
               choice=slow
               why='direct sum and '//trim(sthr)//' threads per rank (at most 8)'
               if(gcl.ge.3 .and. ntot.ge.nmeas) why='direct sum, '//trim(sthr)//' threads per rank on '//trim(sgpu)//' GPUs'
            else if(ntot.lt.lim) then
               choice=slow
               why='direct sum, '//trim(sthr)//' threads per rank and N='//trim(snum)//' < '//trim(slim)
            else
               choice=shigh
               why='direct sum, '//trim(sthr)//' threads per rank and N='//trim(snum)//' >= '//trim(slim)
            endif
            if(gcl.eq.1) why=trim(why)//' on one GPU'
            if(gcl.eq.1 .and. cdesc.ne.' ') why=trim(why)//' '//trim(cdesc)
            if(gcl.eq.2) why=trim(why)//' on two GPUs'
            if(gcl.eq.5) why=trim(why)//' on several GPUs (ngpuperrank=0: not measured)'
         else if(ngravtree.eq.2) then
            choice=7
            why='tree walked on the GPU'
         else if(ngravtree.eq.1) then
            choice=7
            why='tree on the CPUs, the GPU for the SPH'
         else
            choice=7
            why='no gravity'
         endif
      endif
      call mpi_bcast(choice,1,mpi_integer,0,mpi_comm_world,ierr)
      ngpusph=choice
      if(myrank.eq.0) then
         write(msg,'(a,i0)') 'SPH on the GPU: ngpusph=-1 (auto): '//trim(why)//' -> ngpusph=',choice
         write(69,'(a)') trim(msg)
         write(6,'(a)') trim(msg)
      endif
      return
      end
************************************************************************
      subroutine stride_setup
c     assign n_lower and n_upper to each processor
      include 'starsmasher.h'
c      integer i,stridesum,intstride(nprocs)
      integer i

c      write(69,*)'nprocs=',nprocs
c      write(69,*)'lasthydroproc=',lasthydroproc

c      if(nprocs.eq.1)then
c         n_lower=1
c         n_upper=n
c      else
c         stridesum=0
c         do i=1,myrank+1
c            n_lower=stridesum+1
c            if(i.eq.lasthydroproc+1.or.nprocs.eq.1)then
c               n_upper=n
c               intstride(i)=n_upper-n_lower+1
c            else
c               intstride(i)=int(stride(i)/scalesum*n+0.5d0)
c               n_upper=min(n_lower+intstride(i)-1,n)
c            endif
c            stridesum=stridesum+intstride(i)
c         enddo
c      endif

      if(nrelax.ne.1)then
         n=ntot
      else
         n=n
      endif

c      if(myrank.eq.0) write(69,*)'n_lower,n_upper,n',n_lower,n_upper,n

      do i=1,n
         vxdotsm(i)=0.d0
         vydotsm(i)=0.d0
         vzdotsm(i)=0.d0
      enddo

      return
      end
************************************************************************
      subroutine energy_setup
      include 'starsmasher.h'
      logical energyfilealreadyexists!,strideexists
      integer filenum
      character*11 energyfile
      character*8 logfile
      character*8 eatfile
      character*8 eccfile
      character*14 jumpfile
      character*8 pctlabel
      logical autotf,autojump
      common/autotfblock/autotf,autojump
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,
     $     reentryfactor

      if(myrank.eq.0) then
         energyfilealreadyexists=.true.
         filenum=-1
         do while(energyfilealreadyexists)
            filenum=filenum+1
            if(myrank.eq.0) write(energyfile,101)filenum
 101        format('energy',i1.1,'.sph')
            inquire(file=energyfile,exist=energyfilealreadyexists)
         enddo
      
         write(logfile,103)filenum
 103     format('log',i1.1,'.sph')
         open(22,file=energyfile,status='unknown')
         open(69,file=logfile,status='unknown')
         write(69,*)'writing energy data to ',energyfile
         write(69,*)'writing log data to ',logfile
         if(reat.gt.0) then
            write(eatfile,104)filenum
 104        format('eat',i1.1,'.sph')
            open(43,file=eatfile,status='unknown')
            write(69,*)'writing eat data to ',eatfile
         endif
c     changetf analyses the system at every output when jumping or an automatic
c     tf is on, and writes the result to unit 23.  Numbered like energy*.sph,
c     so a restart starts a new file instead of overwriting the old one.
         if(autotf .or. autojump) then
            write(eccfile,105)filenum
 105        format('ecc',i1.1,'.sph')
            open(23,file=eccfile,status='unknown')
            write(69,*)'writing orbit data to ',eccfile
c           Name the radius columns by rjumppercent: rstar95_1 for 95.
            if(rjumppercent.eq.nint(rjumppercent)) then
               write(pctlabel,'(i0)') nint(rjumppercent)
            else
               write(pctlabel,'(f0.2)') rjumppercent
            endif
            write(23,'(33a14)') 't    ','m1    ','m2    ',
     $        'x1    ','y1    ','z1    ','x2    ','y2    ','z2    ',
     $        'd12    ','am4/amtot    ','am4    ',
     $        'a12    ','ecc12    ','mejecta    ',
     $        'vx1    ','vy1    ','vz1    ','vx2    ','vy2    ','vz2    ',
     $        'rstar'//trim(pctlabel)//'_1    ',
     $        'rstar'//trim(pctlabel)//'_2    ',
     $        'rtidal'//trim(pctlabel)//'    ',
     $        'rjump    ','orb_period    '
         endif
c     enout writes the energies from either side of every jump to unit 34.
c     The condition is the one main.f uses to decide whether a jump can happen.
         if(autotf .or. autojump .or. tjumpahead.lt.0.d0) then
            write(jumpfile,106)filenum
 106        format('jumpahead',i1.1,'.sph')
            open(34,file=jumpfile,status='unknown')
            write(69,*)'writing jump energies to ',jumpfile
         endif
      endif
      end
************************************************************************
      subroutine lfstart
c     prepare for first leap-frog iteration
      use gravrate_mod, only: gr_forget
      use velpred_mod, only: vp_forget
      include 'starsmasher.h'                                          
      integer i!,status(mpi_status_size)

c     omega_spin>0 gives counterclockwise spin:
      if(omega_spin.ne.0.d0 .and. nrelax.eq.1) then
         if(myrank.eq.0) write(69,*) 'omega_spin=',omega_spin
         do i=1,ntot
            vx(i)=vx(i)-omega_spin*y(i)
            vy(i)=vy(i)+omega_spin*x(i)
         enddo
      endif

      call gr_forget
      call vp_forget
      call gravquant   ! must call for inital set up
      call rho_and_h
      if(ngr.ne.0) call gravforce
      call uvdots                ! evaluate udot and accelerations at half-timestep

      call enout(.true.)

c     advance velocities to half-timestep:
      call tstep

      if(nheatbal.eq.1) call hb_start
      dth=0.5d0*dt
c      do i=n_lower,n
c      do i=n_lower,n_upper
      do i=1,n
         vx(i)=vx(i)+vxdot(i)*dth
         vy(i)=vy(i)+vydot(i)*dth
         vz(i)=vz(i)+vzdot(i)*dth
      enddo
c      do i=n_lower,n_upper
      do i=1,n
         u(i)=u(i)+dth*udot(i)  ! update u to half-timestep
      enddo
      t=t+dth

      return
      end

************************************************************************
      subroutine readin
c     6/22/94 - all initial parameters except for n come from sph.input
      include 'starsmasher.h' 
      integer i,nchk,nrelaxold,nnoptold,noutold,nitold,navold,
     $     ngrold,corepts
      real*8 hcoold,hfloorold,sep0old,tfold,dtoutold,told,
     $     alphaold,betaold,trelaxold

c     read in data from previous run:      
      corepts=0
      if(myrank.eq.0) write(69,*)'readin: reading start file ...' 
      open(12,file='startu.sph',form='unformatted')
c     (the following read sequence must match exactly the write sequence
c     used in subroutine dump)
      read(12) ntot,nnoptold,hcoold,hfloorold,sep0old,
     $     tfold,dtoutold,noutold,nitold,told,navold,
     $     alphaold,betaold,tjumpahead,ngrold,nrelaxold,
     $     trelaxold,dt

      if(nnoptold.ne.nnopt) then
         if(myrank.eq.0) then
            write(69,*) 'NOTE: Currently nnopt=',nnopt
            write(69,*) '      The NNOPT in startu.sph=',nnoptold
            write(69,*) '      Changing NNOPT to be',nnoptold
         endif
         nnopt=nnoptold
      endif

      do i=1,ntot
         read (12) x(i),y(i),z(i),am(i),hp(i),rho(i),vx(i),vy(i),
     $        vz(i),vxdot(i),vydot(i),vzdot(i),u(i),udot(i),
     $        gx(i),gy(i),gz(i),grpot(i),meanmolecular(i),
     $        cc(i)
         if(u(i).eq.0.d0) then
            corepts=corepts+1
            if(myrank.eq.0) write(69,*)
     $         'should corepts really be set properly?'
            stop
         endif
      enddo
      read(12) nchk
      close(12)
      n=ntot-corepts
      
      if (nchk.ne.ntot) stop 'readin: problem with start file ???'
      call stride_setup
      if(myrank.eq.0) write(69,*)'readin:          ... done'
      return                                                           
      end
