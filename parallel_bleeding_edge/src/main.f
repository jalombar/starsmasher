c *****************************************
c 
c starsmasher
c 
c primary developer: jamie lombardi (jamie.lombardi@allegheny.edu)
c 
c *****************************************

      use omp_utils
      use gpusph_mod, only: gi_report,gpusph_report
      use gravrate_mod, only: gr_ncalc,gr_npred,gr_errmax
      include 'starsmasher.h'
      include 'mpif.h'

      real*8 xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      common/centersofmass/xcm1,ycm1,zcm1,xcm2,ycm2,zcm2,am1,am2
      integer i,ierr,nbld,nreu,nvis,ndvis
      common /jumpcomm/ tjumpahead,rjump,rjumpfactor,rjumppercent,
     $     reentryfactor
      logical autotf,autojump
      common/autotfblock/autotf,autojump

      omeg=0.d0
      gonedynamic=.false.

c mpi initialization (MPI_Init_thread with MPI_THREAD_FUNNELED when built
c with OPENMP=1: only the master thread of each rank calls MPI and CUDA):
      call omp_mpi_init(ierr)
      call mpi_comm_rank(mpi_comm_world,myrank,ierr)
      call mpi_comm_size(mpi_comm_world,nprocs,ierr)
c threads per rank: OMP_NUM_THREADS if it is set; else 1 when there are
c several ranks, the OpenMP default when there is only one
      call omp_setup(nprocs)
      omega2=0
      call init

      if(myrank.eq.0) write(69,*) 'nprocs=',nprocs
      call omp_report(myrank,nprocs)

c      if(myrank.eq.0) then
cc         open(72,file='energy.sph', status='unknown')
c         open(78,file='com.sph', status='unknown')
c      endif

c      write(69,*) "back in main", t, tf
c     main program loop:
      do while (t.le.tf)

         if(nrelax.ge.2 .and. .not.gonedynamic) then
            call getcoms
            do i=1,ntot
               if(dabs(x(i)).gt.dabs(xcm1)*2.5d0.and.
     $              dabs(x(i)).gt.dabs(xcm2)*2.5d0) then
                  write(69,*) 'particle',i,'at',
     $                 x(i),y(i),z(i),
     $                 'has overflowed an outer lagrangian point'
                  print *,'xcm1,xcm2,omeg=',xcm1,xcm2,omeg
                  write(69,*) 'will now stop run'
                  if(myrank.eq.0) then
                     close(22)
                     close(69)
                     if(reat.gt.0) close(43)
                  endif
                  call mpi_finalize(ierr)
                  stop
               endif
            enddo
         endif

         if(t.ge.treloff.and.nrelax.lt.3 .and.
     $        .not.gonedynamic .and. omeg.ne.0.d0)then
            if(myrank.eq.0) write(69,*)'main: going dynamic',dth
c            alpha=1.d0
c            beta=2.d0
            if(myrank.eq.0) write(69,*)'alpha,beta=',alpha,beta
            gonedynamic=.true.
            do i=1,ntot
               vx(i)=-omeg*(y(i)+omeg*x(i)*dth) !at half-timestep
               vy(i)= omeg*(x(i)-omeg*y(i)*dth) !at half-timestep
               vz(i)=0.d0
            enddo
            trelax=1.d30
             if(myrank.eq.0) write(69,*)'changing omeg from',omeg,'to 0'
            omega2=0.d0
            omeg=0.d0
         elseif(t.ge.treloff.and.nrelax.eq.3 .and.
     $           .not.gonedynamic)then
            if(myrank.eq.0) write(69,*)'main: going dynamic',dth
            gonedynamic=.true.
            trelax=1.d30
         elseif(t.ge.treloff.and.nrelax.eq.1 .and.
     $           .not.gonedynamic)then
            if(myrank.eq.0) write(69,*)'main: going dynamic',dth
            gonedynamic=.true.
            trelax=1.d30
         endif
         
         call mainit

         if(reat.ge.0.d0) call eatem

c     With block steps, jump only at a full synchronization, when every
c     particle's position, velocity and u are at the same time (out*.sph dumps,
c     where changetf decides on a jump, are written only then too).
         if(t.gt.abs(tjumpahead) .and. (nblock.ne.1 .or. blkfull)) then
c     A negative tjumpahead means the user set the jump time deliberately, so
c     honour it whatever tf is doing.  A positive one can only have come from
c     changetf deciding a jump was worth scheduling, and that is a decision
c     only a run with a negative tf, or with rjump set, is allowed to make.
            if(autotf .or. autojump .or. tjumpahead.lt.0.d0) then
               if(myrank.eq.0) write(69,*) 'jumping ahead at time t=',t
               call jumpahead
            else
               if(myrank.eq.0) write(69,*)
     $              'we might have jumped ahead but decided not to'
            endif
            tjumpahead=1.d30
         endif

         if (t.ge.tf) then
            if(myrank.eq.0) then
               write (69,*) 'main: end of integration, t=',t,tf
               call gpusph_report
               call gi_report
               if(ntie.gt.0) call tie_report
               if(nfew.ne.0) call few_report
               call gt_report(nbld,nreu,nvis,ndvis)
               if(ndvis.gt.0) write(69,'(a,i0,a,i0,a)') 'gravity: the device made the particles of ',ndvis,' of the ',nvis,
     $              ' visits of the tree'
               call gt_report_dev(ndvis)
               if(ndvis.gt.0) write(69,'(a,i0,a,i0,a)') 'gravity: the device made the tree of ',ndvis,' of the ',nvis,' visits'
               if(ngravrebuild.gt.1) then
                  write(69,*) 'gravity: the structure of the tree was made',nbld,' times and kept for',nreu,' calls (ngravrebuild=',
     $                 ngravrebuild,')'
               endif
               if(ngravevery.gt.1) then
                  write(69,'(a,i0,a,i0,a,i0,a,es9.2)') 'gravity: found in ',gr_ncalc,' steps and predicted in ',gr_npred,
     $                 ' (ngravevery=',ngravevery,'); largest relative error of a prediction: ',gr_errmax
               endif
               close(22)
               close(69)
               if(reat.gt.0) close(43)
            endif
            call mpi_finalize(ierr)
         endif
      enddo
c      call shiftboundmasstoorigin
      end
***********************************************************************
      subroutine mainit
c     main iteration
      include 'starsmasher.h'                                         
      include 'mpif.h'

      if(myrank.eq.nprocs-1)call wall_time(time1)

c      if (mod(nit, 100) .eq. 0) then
c        write (6, '(a)')  'sorting particle in peano-hilber order'
c        call peano_sort(ntot, x, y, z, vx, vy, vz, hp, u)
c      end if
      nit=nit+1


      call advance


      if(myrank.eq.nprocs-1) then
         call wall_time(time2)
         seconds = time2-time1
         write (6,'(a,f6.3,a)')
     $     'mainit: ',seconds
      endif

c     write checkpoint file (if necessary):
      call checkpt(1)
c     write results to out*.sph (if necessary):
      call output

      call flush(6)

      return
      end


*********************************************************
      subroutine gravquant
********************************************************
c
c   coppied from parallel code
c
c     release 1.0
c     calculate quantities for the parallel code, and check numbers
c     to make sure they work properly
c     called by init,lfstart,setup1em,setup1es,setup2cm,setup2cs
*****************************************************************

      include 'starsmasher.h'
      include 'mpif.h'

      integer stride,irank,nlow,nup
      integer gravstride,ngravlow,ngravup,i,mygravlength,logq,qtest
      integer comm_world, group_world, comm_worker, group_worker, ierr
      character*(MPI_MAX_PROCESSOR_NAME) name
      integer len
      real*8 range(ntot)
      real*8 mintime
      common/gravworkers/comm_worker
      integer ranks(nprocsmax)
      integer imax,itreeok
      integer nthrgr,irb,rebuildthr,rebuildk,iu
      parameter (rebuildthr=32,rebuildk=16)
      character*120 rebwhy
      character*200 rebmsg
      character*16 rebthr
!$    integer omp_get_max_threads
      logical gt_devorder
      external gt_devorder
      logical alreadyinitialized
      data alreadyinitialized /.false./
      save alreadyinitialized
      real*8 theta_angle
      real*8 numinteractions,totnuminteractions ! declare as real*8 so don't run into max integer problems

c     ngravtree=-1: the first call knows the number of particles, so this is where the choice is made (init.f); it takes the SPH that goes with the
c     gravity from ngpusph if that is written, and, with ngpusph=-1 too, chooses the fastest pair of the two
      if(ngravtree.eq.-1) call gravtree_auto
c     ngpusph=-1: chosen here too, from the gravity just chosen, the threads and the gpus (init.f)
      if(ngpusph.eq.-1) call sph_auto
      if(myrank.eq.0)write(69,*)'called gravquant'
      if(nprocs.gt.nprocsmax)then
         write(69,*)'increase nprocsmax in starsmasher.h'
         stop
      endif
  
      if(ngravprocs.gt.nprocs)then
         if(myrank.eq.0)then
            write(69,*)'need to have ngravprocs <= nprocs'
            write(69,*)'setting ngravprocs = nprocs = ',nprocs
         endif
         ngravprocs=nprocs
      endif

      if(ngravprocs.lt.0)then
!     the following line assumes ppn cpu threads and abs(ngravprocs) gpu threads per node
         ngravprocs=min((nprocs+ppn-1)/ppn*abs(ngravprocs),nprocs)
         if(myrank.eq.0) then
            write(69,*)'because ngravprocs<0 in sph.input, we reset it:'
            write(69,*)'ngravprocs=',ngravprocs
         endif
      endif
      
      if(ngravprocs.gt.ngravprocsmax)then
         write(69,*)'increase ngravprocsmax in starsmasher.h'
         stop
      endif

c     ngravrebuild=-1 (automatic): 16 for the tree on the gpus (ngravtree=2) with at most rebuildthr threads of the gravity process for each gpu, 1 otherwise.  With 8 and 16 threads on
c     an H100 and 8 on an L40S the step was shorter by 14% to 25% in every window of the collision (the intervals of the repetitions apart), with 32 at the pericentre by 7.5%; with 63
c     threads the change was between -9% and +1% and the intervals touched in one of the two jobs (see the user guide).  The choice is a function of the threads, the gpus and the
c     options only, never of a time measured, so a run and its restart choose the same.  The default is ngravrebuild=1 (off): this rule acts only when -1 is written in sph.input,
c     because the option is faster only with few threads for each gpu and changes the last digits
      if(ngravrebuild.lt.0) then
         nthrgr=1
!$       nthrgr=omp_get_max_threads()
         if(ngpuperrank.gt.1) nthrgr=max(1,nthrgr/ngpuperrank)
         write(rebthr,'(i0)') nthrgr
         irb=1
         rebwhy=trim(rebthr)//' threads for each gpu: not the tree on the gpus, or more than the limit measured'
         if(gt_devorder() .and. ngpusph.gt.0 .and. ngpuperrank.eq.1) then
c           (its structure is the order in which the gpu searches the neighbours too, and to make it takes time of the gpu: 6% to 10% of the step, whatever the threads)
            irb=rebuildk
            rebwhy='the tree is made on the gpu'
         else if(ngravtree.eq.2 .and. ngpuperrank.ne.0 .and. nthrgr.le.rebuildthr) then
            irb=rebuildk
            rebwhy=trim(rebthr)//' threads for each gpu, the tree on the gpus'
         endif
         if(ngravtree.eq.0) rebwhy='no tree (ngravtree=0)'
         if(nblock.eq.1) then
            irb=1
            rebwhy='block steps (nblock=1)'
         endif
         call mpi_bcast(irb,1,mpi_integer,0,mpi_comm_world,ierr)
         ngravrebuild=irb
         if(ngravtree.eq.0) ngravrebuild=1
         if(myrank.eq.0) then
            write(rebmsg,'(a,i0,a)') 'gravity: ngravrebuild=-1 (auto): '//trim(rebwhy)//' -> ngravrebuild=',ngravrebuild,
     $           ': the structure of the tree is made every that many steps'
            write(69,'(a)') trim(rebmsg)
            write(6,'(a)') trim(rebmsg)
         endif
      endif
c     ngravrebuild>1: the structure of the gravity tree is made every ngravrebuild steps (gravtree.f90).  It needs a tree (ngravtree 1 or 2) and shared steps:
c     with the direct sum or with block steps the value is 1, and the log says so
      if(ngravrebuild.gt.1 .and. ngravtree.eq.0) then
         ngravrebuild=1
         if(myrank.eq.0) then
            write(69,'(a)') 'gravity: ngravrebuild>1 is not used with the direct sum (ngravtree=0): ngravrebuild=1'
            write(6,'(a)') 'gravity: ngravrebuild>1 is not used with the direct sum (ngravtree=0): ngravrebuild=1'
         endif
      endif
      if(ngravrebuild.gt.1 .and. nblock.eq.1) then
         ngravrebuild=1
         if(myrank.eq.0) then
            write(69,'(a)') 'gravity: ngravrebuild>1 is not used with block steps (nblock=1): ngravrebuild=1'
            write(6,'(a)') 'gravity: ngravrebuild>1 is not used with block steps (nblock=1): ngravrebuild=1'
         endif
      endif
      if(ngravrebuild.gt.1 .and. myrank.eq.0) then
         write(69,'(a,i0,a)') 'gravity: ngravrebuild=',ngravrebuild,': the structure of the tree is made every that many steps'
         if(gt_devorder() .and. ngpusph.gt.0) write(69,'(a)')
     $        'gravity: made by the gpu, that is the order of the particles in which it searches the neighbours too'
      endif

c     nvpred=2 or 3 (velpred.f90) is a prediction for the common step
      if(nvpred.ge.2 .and. nblock.eq.1) then
         nvpred=1
         if(myrank.eq.0) then
            write(69,'(a)') 'nvpred>1 is not used with block steps: nvpred=1'
            write(6,'(a)') 'nvpred>1 is not used with block steps: nvpred=1'
         endif
      endif
      if(nvpred.ge.2 .and. myrank.eq.0) write(69,'(a,i0,a)') 'nvpred=',nvpred,
     $     ': the velocities are predicted from that many of the last accelerations'
c     nheatbal=1 (heatbal.f90) is about du/dt and the corrector of the common step.  With cooling u does not change by du/dt alone
      if(nheatbal.eq.1 .and. (nblock.eq.1 .or. nintvar.ne.2 .or. ncooling.ne.0)) then
         nheatbal=0
         if(myrank.eq.0) then
            write(69,'(a)') 'nheatbal=1 is only for nintvar=2, without cooling and without block steps: nheatbal=0'
            write(6,'(a)') 'nheatbal=1 is only for nintvar=2, without cooling and without block steps: nheatbal=0'
         endif
      endif
      if(nheatbal.eq.1 .and. myrank.eq.0) write(69,'(a)')
     $     'nheatbal=1: the internal energy pays for the work of the pressure and the viscosity in every step'
c     nfew (fewstep.f90): the few particles with the shortest limits make steps of their own, and ntie has nothing to do
      call few_begin
c     ntie>0 (tie.f90) is about the corrector of the common step
      if(ntie.gt.0 .and. (nheatbal.ne.1 .or. nrelax.ne.0 .or. nav.eq.4 .or. cn2.lt.1.d29 .or. cn4.lt.1.d29 .or.
     $     dtforce.gt.0.d0 .or. nstartramp.eq.1 .or. periodic)) then
         ntie=0
         if(myrank.eq.0) then
            write(69,'(2a)') 'ntie>0 is only for nheatbal=1, without a relaxation, a periodic box, cn2, cn4, ',
     $           'dtforce, nstartramp and nav=4: ntie=0'
            write(6,'(2a)') 'ntie>0 is only for nheatbal=1, without a relaxation, a periodic box, cn2, cn4, ',
     $           'dtforce, nstartramp and nav=4: ntie=0'
         endif
      endif
      if(ntie.gt.0 .and. myrank.eq.0) write(69,'(a,i0,a,f5.3,a)') 'ntie=',ntie,': up to as many particles, lighter than ',tielight,
     $     ' of their neighbours, go with them where they ask for the shortest steps'

c     the force of the viscosity depends on the velocity and is predicted too: with more of it the steps must be shorter, less so with nheatbal=1
      if(nvpred.ge.2 .and. nav.ge.1 .and. nav.le.3 .and. myrank.eq.0) then
         if(nheatbal.ne.1 .and. alpha*cn1.gt.0.36d0) then
            write(69,'(a,f5.3)') 'nvpred>1 keeps the energy worse with alpha*cn1 above 0.36: take cn1=0.3/alpha=',0.3d0/alpha
            write(6,'(a,f5.3)') 'nvpred>1 keeps the energy worse with alpha*cn1 above 0.36: take cn1=0.3/alpha=',0.3d0/alpha
         else if(nheatbal.eq.1 .and. alpha*cn1.gt.0.66d0) then
            write(69,'(a,f5.3)') 'nvpred>1 keeps the energy worse with alpha*cn1 above 0.66: take cn1=0.6/alpha=',0.6d0/alpha
            write(6,'(a,f5.3)') 'nvpred>1 keeps the energy worse with alpha*cn1 above 0.66: take cn1=0.6/alpha=',0.6d0/alpha
         endif
      endif

c     ngravbal=1: no net force and no net torque from the gravity (gravbal.f90).  The sums are over all the particles, in one process; the direct sum has nothing to take away, and
c     the core of a star that is relaxed (nrelax=1) is held where it is, so that the force on the gas is not zero (ntot is n+1 then)
      if(ngravbal.eq.1 .and. (nblock.eq.1 .or. nprocs.gt.1 .or. ngr.eq.0 .or. ngravtree.eq.0 .or. ntot.ne.n)) then
         ngravbal=0
         if(myrank.eq.0) then
            write(69,'(2a)') 'gravity: ngravbal=1 is not used with several processes, block steps, ',
     $           'the direct sum, no gravity or a core that is held: ngravbal=0'
            write(6,'(2a)') 'gravity: ngravbal=1 is not used with several processes, block steps, ',
     $           'the direct sum, no gravity or a core that is held: ngravbal=0'
         endif
      endif
      if(ngravbal.eq.1 .and. myrank.eq.0) write(69,'(a)')
     $     'gravity: ngravbal=1: its net force and its net torque are taken away in every step'
c     ngravevery>1: the gravity is found every ngravevery steps and predicted in between (gravrate.f90).  With block steps the steps have no common clock, and a
c     corotating relaxation moves the stars by hand in every step (cmadj): the value is 1 there, and the log says so
      if(ngravevery.gt.1 .and. (nblock.eq.1 .or. nrelax.ge.2 .or. ngr.eq.0)) then
         ngravevery=1
         if(myrank.eq.0) then
            write(69,'(a)') 'gravity: ngravevery>1 is not used with block steps, nrelax>=2 or no gravity: ngravevery=1'
            write(6,'(a)') 'gravity: ngravevery>1 is not used with block steps, nrelax>=2 or no gravity: ngravevery=1'
         endif
      endif
c     The particles that are close to each other bounce in a few times h/c, the time in which the sound crosses a smoothing length, and a step is at most cn1*h/c.  A line that is followed
c     for more than about half of a bounce feeds it: a star at rest gains energy, little by little and for ever.  It happened with ngravevery*cn1 above 1.2 (alpha=0.1) to 2.1 (alpha=1)
      if(ngravevery.gt.1 .and. ngravevery*cn1.gt.1.25d0) then
         ngravevery=max(1,int(1.25d0/cn1))
         if(myrank.eq.0) then
            write(69,'(a,i0)') 'gravity: ngravevery*cn1 is at most 1.25 (a star gains energy with more): ngravevery=',ngravevery
            write(6,'(a,i0)') 'gravity: ngravevery*cn1 is at most 1.25 (a star gains energy with more): ngravevery=',ngravevery
         endif
      endif
      if(ngravevery.gt.1 .and. myrank.eq.0) then
         write(69,'(a,i0,a)') 'gravity: ngravevery=',ngravevery,': found every that many steps and predicted in between'
      endif

c     nfast=1 (init.f): what the settings that it stands for are in this run
      if(nfast.eq.1 .and. myrank.eq.0) then
         write(69,'(a,i0,a,i0,a,i0,a,f5.3,a,i0)') 'nfast=1: ngravtree=',ngravtree,' nleafgrav=',nleafgrav,' ngravorder=',ngravorder,
     $        ' treeacc=',treeacc,' ngravrebuild=',ngravrebuild
         write(69,'(a,i0,a,i0,a,i0,a,es7.1,a,f4.2)') 'nfast=1: ngpusph=',ngpusph,' ngpusphprec=',ngpusphprec,
     $        ' ngravdevtree=',ngravdevtree,' hnewton=',hnewton,' cnsteep=',cnsteep
         write(69,'(a,i0,a,i0,a,f5.3,a,f5.3,a,i0,a,i0,a,es7.1,a,i0)') 'nfast=1: nvpred=',nvpred,' nheatbal=',nheatbal,' cn1=',cn1,
     $        ' cn3=',cn3,' ntie=',ntie,' ngravevery=',ngravevery,' gravevtol=',gravevtol,' ngravbal=',ngravbal
         write(69,'(a,i0,a,f5.2)') 'nfast=1: nfew=',nfew,' fewratio=',fewratio
      endif

c     ngravoverlap=-1 (automatic): the overlap of the gpus with the smoothing-length solve is on, except for the direct sum on more
c     than one gpu, where it costs a little, and it is off where there is no CUDA library for it (the cpu build, the Metal build)
      if(ngravoverlap.lt.0) then
         call gpu_tree_available(itreeok)
         ngravoverlap=0
         if(itreeok.eq.1 .and. nusegpus.eq.1 .and. ngravtree.ne.1) then
            ngravoverlap=1
            if(ngravtree.eq.0 .and. (ngravprocs.gt.1 .or. ngpuperrank.ne.1)) ngravoverlap=0
         endif
         if(myrank.eq.0) then
            write(69,'(a,i0)') 'gravity: ngravoverlap=-1 (auto) -> ngravoverlap=',ngravoverlap
            write(6,'(a,i0)') 'gravity: ngravoverlap=-1 (auto) -> ngravoverlap=',ngravoverlap
         endif
      endif
c     ngravdevtree=1: a process can leave the tree to the gpu where it is alone, with one gpu, the SPH on it and shared steps (gt_devorder).  Elsewhere the CPUs make it,
c     and the particles go to the gpu and back in every step, which can take several times as long: the run says so
      if(ngravdevtree.eq.1 .and. ngr.ne.0 .and. myrank.eq.0 .and. .not.alreadyinitialized .and.
     $     .not.(gt_devorder() .and. ngpusph.gt.0 .and. ngpuperrank.eq.1)) then
         do iu=6,69,63
            write(iu,'(2a)') 'gravity: ngravdevtree=1 needs ngravtree=2, ngravoverlap=1, the SPH on the gpu (ngpusph), ',
     $           'shared steps and one process with one gpu: here the CPUs make the tree'
            if(nprocs.gt.1) write(iu,'(2a)') 'gravity: a run on one gpu is faster as one process with some threads: ',
     $           'OMP_NUM_THREADS=8 mpirun -np 1 --bind-to none'
         enddo
      endif
     
      if(.true.)then
c      if(4*ngravprocs.ge.nprocs)then
c     let myrank<ngravprocs do both gravity and hydro:
         stride=(n-1)/nprocs+1
         n_lower=stride*myrank+1
         n_upper=min(n_lower+stride-1,n)
         do irank=0,nprocs-1
            displs(irank+1)=stride*irank
            nlow=displs(irank+1)+1
            nup=min(displs(irank+1)+stride,n)
            recvcounts(irank+1)=nup-nlow+1
            if(myrank.eq.0) write(69,*)'myrank,displ,recvcount=',
     $           irank,displs(irank+1),recvcounts(irank+1)
         enddo
      else 
c     let myrank<ngravprocs do only the gravity.
c     e.g. if ngravprocs=2 and nprocs=8 then myrank=0,1 do gravity (and no
c     hydro), while myrank=2,3,4,5,6,7 do hydro (and no gravity):
         stride=(n-1)/(nprocs-ngravprocs)+1
         if(myrank.lt.ngravprocs) then
            n_lower=1
            n_upper=0
         else
            n_lower=stride*(myrank-ngravprocs)+1
            n_upper=min(n_lower+stride-1,n)
         endif
         do irank=0,ngravprocs-1
            displs(irank+1)=0
            recvcounts(irank+1)=0
         enddo
         do irank=ngravprocs,nprocs-1
            nlow=stride*(irank-ngravprocs)+1
            nup=min(nlow+stride-1,n)
            displs(irank+1)=nlow-1
            recvcounts(irank+1)=nup-nlow+1
            if(myrank.eq.0) write(69,*)'myrank,displ,recvcount=',
     $           irank,displs(irank+1),recvcounts(irank+1)
         enddo         
      endif

!      if(myrank.lt.ngravprocs .and. computeexclusivemode.ne.1 .and. ngravprocs.gt.1 .and. .not. alreadyinitialized) then
!                                    ^^^^^^^^^^^^^                   ^^^^^^^^^^^^^^^
!                                                                     missing from below
!     the following line assumes 8 cpu threads per node
!         call gpu_init_dev(myrank/((nprocs+ppn-1)/ppn)) ! if the gpus are set up in device exclusive mode,
!                                   ! then you probably won't want to do this
!      endif

      call MPI_GET_PROCESSOR_NAME(name, len, ierr)
      if (ierr .ne. MPI_SUCCESS) then
         print *,'Error getting processor name. Terminating.'
         stop
      end if
      
      if(myrank.lt.ngravprocs .and. .not. alreadyinitialized .and. computeexclusivemode.ne.1 .and. nusegpus.eq.1
     $     .and. ngravtree.ne.1) then
!          gpus must always be initialized, even if we use just 1 mpi process
!                                                                 
!     the following line assumes 8 cpu threads per node
         theta_angle = 0.3             ! 0.4 or 0.3 should be safe, experiment if 0.5 or larger works
         call gpu_init_dev(myrank/((nprocs+ppn-1)/ppn), theta_angle) ! if the gpus are set up in device exclusive mode,
                                   ! then you probably won't want to do this
         call gpu_set_hilo(ngravhilo)
         call gpu_set_ndev(myrank/((nprocs+ppn-1)/ppn), ngpuperrank, ngravprocs)
         write(6,"('myrank=',I3,' is running on ',A,' with gpu',i3)")
     $        myrank,
     $        trim(name),
     $        myrank/((nprocs+ppn-1)/ppn)
      else
         write(6,"('myrank=',I3,' is running on ',A)")
     $        myrank,
     $        trim(name)
      endif
      
      if(ngravprocs.ne.0) then
         if(nusegpus.eq.1) then
            gravstride=(n-1)/ngravprocs+1 ! number of particles to be treated by a typical gravity process
            ngrav_lower=gravstride*myrank+1 ! smallest particle index treated by gravproc myrank
            ngrav_upper=min(ngrav_lower+gravstride-1,n) ! largest particle index treated by gravproc myrank
            do irank=0,ngravprocs-1
               gravdispls(irank+1)=gravstride*irank ! one less than smallest particle index treated by gravproc irank
               ngravlow=gravdispls(irank+1)+1 ! smallest particle index treated by gravproc irank
               ngravup=min(gravdispls(irank+1)+gravstride,n) ! largest particle index treated by gravproc irank
               gravrecvcounts(irank+1)=ngravup-ngravlow+1 ! number of particles treated by gravproc irank
               if(myrank.eq.0) write(69,*)
     $              'gpurank,gravdispl,gravrecvcount=',
     $              irank,gravdispls(irank+1),gravrecvcounts(irank+1)
            enddo
         else
            totnuminteractions=n*(n+1d0)/2 ! total number of gravity interactions that need followed.
                                           ! the '+' is because particle interacts with self

            if(myrank.eq.0) then
               write(69,*)'n,totnuminteractions,ngravprocs=',n,totnuminteractions,ngravprocs
               write(6,*)'n,totnuminteractions,ngravprocs=',n,totnuminteractions,ngravprocs
            endif

c     Particle i interacts with particles i through n, so the work per
c     particle falls off steadily and the processes are given unequal
c     numbers of particles chosen to even out the interaction count.
c     irank only advances while there is a further process to start, so
c     the last one takes whatever remains.  That also makes ngravprocs=1
c     an ordinary case rather than one needing separate treatment.
            irank=0
            gravdispls(1)=0     ! one less than smallest particle index treated by gravproc 0
            numinteractions=0   ! initialize counter
            do i=1,n
               numinteractions=numinteractions+ n-i+1 ! particle i interacts with n-i+1 particles
               if(irank.lt.ngravprocs-1 .and.
     $              numinteractions+(n-i)/2.ge.
     $              (irank+1d0)*totnuminteractions/ngravprocs)then
                  gravrecvcounts(irank+1)=i-gravdispls(irank+1)
                  irank=irank+1
                  gravdispls(irank+1)=i
               endif
            enddo
            gravrecvcounts(ngravprocs)=n-gravdispls(ngravprocs)

            if(myrank.lt.ngravprocs)then
               ngrav_lower=gravdispls(myrank+1)+1
               ngrav_upper=gravdispls(myrank+1)+gravrecvcounts(myrank+1)
            endif

            if(myrank.eq.0) then
               do irank=0,ngravprocs-1
                  write(69,*)'cpurank,gravdispl,gravrecvcount=',
     $                 irank,gravdispls(irank+1),gravrecvcounts(irank+1)
                  write(6,*)'cpurank,gravdispl,gravrecvcount=',
     $                 irank,gravdispls(irank+1),gravrecvcounts(irank+1)
               enddo
            endif
         endif
         

         if(myrank.lt.ngravprocs .and. nusegpus.eq.1 .and. ngravtree.eq.0) then
            if(qthreads .lt. 0)then
               if(myrank.eq.0) write(69,*)'timing to find best q...'
               mygravlength=ngrav_upper-ngrav_lower+1
               do i=1,ntot
                  range(i) = 4*hp(i)**2;
                  if(u(i).eq.0.d0) range(i)=-range(i)
               enddo
               qtest=4
c     the first call to a gpu is usually slow, so let's not time this one:
               call firsthalf_grav_forces(ntot, ngrav_lower, mygravlength, x,y,z,
     $              am, range, qtest, nkernel)
               call lasthalf_grav_forces(ntot, gx, gy,gz, grpot)
               
               mintime=1d30
               imax=2
               do logq=0,2
                  qtest=2**logq
                  call wall_time(time0)
                  do i=1,imax
                     call firsthalf_grav_forces(ntot, ngrav_lower, mygravlength, x,y,z,
     $                    am, range, qtest, nkernel)
                     call lasthalf_grav_forces(ntot, gx, gy,gz, grpot)
                  enddo
                  call wall_time(time1)
                  write(6,*)myrank,'average time=',(time1-time0)/imax,
     $                 'for q=',qtest
                  if(time1-time0 .lt. mintime)then
                     mintime=time1-time0
                     q=qtest
                  endif
               enddo
            else if(qthreads .eq. 0)then
               if(myrank.eq.0) write(69,*)
     $              'automatically setting q (without timing)'
               mygravlength=ngrav_upper-ngrav_lower+1
               if(mygravlength .lt. 15000)then
                  q=8
               else if(mygravlength .lt. 60000)then
                  q=4
               else if(mygravlength .lt. 240000)then
                  q=2
               else
                  q=1
               endif
            else
               if(myrank.eq.0) write(69,*)
     $              'will set q=qthreads=',qthreads
               q=qthreads
            endif
            write(6,'(2(a,i4))')'myrank=',myrank,'will use q=',q  
         endif
         
         if(.not. alreadyinitialized) then
            comm_world = mpi_comm_world
            call mpi_comm_group(comm_world, group_world, ierr)
            
            if(ngravprocs.lt.nprocs) then
               do irank=1,nprocs-ngravprocs
                  ranks(irank)=irank+ngravprocs-1
               enddo
               call mpi_group_excl(group_world, nprocs-ngravprocs, ranks, group_worker, ierr)
               
               call mpi_comm_create(comm_world, group_worker, comm_worker, ierr)
            else
               comm_worker=mpi_comm_world
            endif
            alreadyinitialized=.true.
         endif
      endif

      end




