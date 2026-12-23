      subroutine eatem
      include 'starsmasher.h'
      include 'mpif.h'
      integer i
      real*8 divv(nmax)
      common/commdivv/divv
      real*8 thrownawaymass,ribh2,coeff
      real*8 thrownawaymx,thrownawaymy,thrownawaymz
      real*8 thrownawaypx,thrownawaypy,thrownawaypz
      real*8 thrownawayfx,thrownawayfy,thrownawayfz
      integer no,thrownawaynum
      real*8 x1,y1,z1,vx1,vy1,vz1,am1
      real*8 x2,y2,z2,vx2,vy2,vz2,am2
      real*8 x3,y3,z3,vx3,vy3,vz3,am3,am4
      integer icomp(nmax)
      common/compbettercom3/am1,x1,y1,z1,vx1,vy1,vz1,
     $     am2,x2,y2,z2,vx2,vy2,vz2,
     $     am3,x3,y3,z3,vx3,vy3,vz3,am4,
     $     icomp
      real*8 thermaltime(nmax)
      common/tt/ thermaltime
      real*8 thrownawayeint,thrownawayekin,thrownawayepot
      real*8 hdt,ueaten,ttherm
      real*8 uo(nmax),vxo(nmax),vyo(nmax),vzo(nmax)
      common/oldarrays/uo,vxo,vyo,vzo
      real*8 epotoriginal,ekinbhoriginal
      real*8 epotfinal,ekinbhfinal
      real*8 epoteat,ekineat,einteat
      common /eatenenergy/ epoteat,ekineat,einteat
      logical inside

      no=ntot
      thrownawaymass=0.d0
      thrownawayfx=0.d0
      thrownawayfy=0.d0
      thrownawayfz=0.d0
      thrownawaypx=0.d0
      thrownawaypy=0.d0
      thrownawaypz=0.d0
      thrownawaymx=0.d0
      thrownawaymy=0.d0
      thrownawaymz=0.d0
      thrownawayeint=0.d0
      thrownawayekin=0.d0
      thrownawayepot=0.d0
      thrownawaynum=0
      epotoriginal=0.d0
      hdt=0.5d0*dt
      if(u(no).ne.0.d0)then
         write(69,*)'code assumes that last particle is a black hole...'
         write(69,*)'stopping'
         stop
      endif
c     Block steps: between two substeps the particles are part way through
c     steps of different lengths.  Nothing is done unless a particle is
c     inside reat.  Then all are brought to where they are at this time and
c     the potential of all is computed (after a substep it is there only at a
c     full synchronization), v-hdt*vdot being their velocity at this time;
c     the block stepper's own arrays are moved along with the particles.
      if(nblock.eq.1) then
         call blkeat_begin(inside)
         if(.not.inside) return
         call rho_and_h
         call eatgrav
      endif
      ntot=0
      do i=1,no-1               ! no-1: do not include the black hole yet
         epotoriginal=epotoriginal+am(i)*grpot(i)
         ribh2=(x(i)-x(no))**2+(y(i)-y(no))**2+(z(i)-z(no))**2
         if(ribh2.ge.reat**2) then
            ntot=ntot+1
            x(ntot)=x(i)
            y(ntot)=y(i)
            z(ntot)=z(i)
            vx(ntot)=vx(i)
            vy(ntot)=vy(i)
            vz(ntot)=vz(i)
            am(ntot)=am(i)
            hp(ntot)=hp(i)
            rho(ntot)=rho(i)
            vxdot(ntot)=vxdot(i)
            vydot(ntot)=vydot(i)
            vzdot(ntot)=vzdot(i)
            u(ntot)=u(i)
            udot(ntot)=udot(i)
            gx(ntot)=gx(i)
            gy(ntot)=gy(i)
            gz(ntot)=gz(i)
            grpot(ntot)=grpot(i)
            meanmolecular(ntot)=meanmolecular(i)
            cc(ntot)=cc(i)
            divv(ntot)=divv(i)
            icomp(ntot)=icomp(i)
            if(ncooling.ne.0) then
               ueq(ntot)=ueq(i)
               tthermal(ntot)=tthermal(i)
               thermaltime(ntot)=thermaltime(i)
            endif
            if(nblock.eq.1) call blkeat_move(i,ntot)
         else
            thrownawaymass=thrownawaymass+am(i)
            thrownawayfx=thrownawayfx+am(i)*vxdot(i)
            thrownawayfy=thrownawayfy+am(i)*vydot(i)
            thrownawayfz=thrownawayfz+am(i)*vzdot(i)
            thrownawaypx=thrownawaypx+am(i)*vx(i)
            thrownawaypy=thrownawaypy+am(i)*vy(i)
            thrownawaypz=thrownawaypz+am(i)*vz(i)
            thrownawaymx=thrownawaymx+am(i)*x(i)
            thrownawaymy=thrownawaymy+am(i)*y(i)
            thrownawaymz=thrownawaymz+am(i)*z(i)
c     eatem runs after advance, which left v and u a further dthnew=0.5*dt
c     ahead of the state enout used for this step's energy row: enout is
c     called partway through advance, after only the dth predictor kick,
c     whereas v and u now carry the full (dth+dthnew) kick.  Rebuilding
c     enout's predictor value books the energy that leaves the same way as
c     the ekin/eint it leaves behind in energy0.sph.  Both branches below
c     are second order in dt rather than exact, because the predictor used
c     the accelerations of the previous step and uvdots has since
c     overwritten them.  Diagnostics only: nothing dynamical reads these.
c
c     The kick to u is linear only when ncooling=0, where subtracting
c     hdt=dthnew inverts it.  With cooling u was advanced by relaxation
c     towards ueq, so rebuild the predictor from uo instead, which advance
c     leaves alone; tthermal=1d30 collapses the exponentials back to the
c     linear form.  Recovering uo from u algebraically would mean dividing
c     by exp(-hdt/tthermal) and is unusable once the thermal time drops
c     below the timestep.  The exception is binary relaxation, where cmadj
c     symmetrises uo between the two components so it cannot be used.
            if(ncooling.eq.0) then
               ueaten=u(i)-hdt*udot(i)
            else if(u(i).eq.0.d0) then
               ueaten=0.d0
            else if(nrelax.ge.2 .and. .not.gonedynamic) then
               ueaten=u(i)
            else
               ttherm=abs(tthermal(i))
               ueaten=uo(i)*exp(-dth/ttherm)
     $              +ueq(i)*(1.d0-exp(-dth/ttherm))+dth*udot(i)
            endif
            thrownawayeint=thrownawayeint+am(i)*ueaten
c     the velocity update is a plain kick whatever ncooling is, so the
c     kinetic term needs no such split.
            thrownawayekin=thrownawayekin+
     $           0.5d0*am(i)*((vx(i)-hdt*vxdot(i))**2
     $           +(vy(i)-hdt*vydot(i))**2+(vz(i)-hdt*vzdot(i))**2)
            thrownawayepot=thrownawayepot+0.5d0*am(i)*grpot(i)
            thrownawaynum=thrownawaynum+1
            if(myrank.eq.0) then
               if(thrownawaynum.eq.1) then
                  write(69,'(a28,i8)',ADVANCE='NO')
     $                 'Throwing away particle(s) i=',i
               else
                  write(69,'(a1,i8)',ADVANCE='NO') ' ',i
               endif
            endif
         endif
      enddo

c     always keep the black hole:
      i=no
      epotoriginal=epotoriginal+am(i)*grpot(i)
      epotoriginal=0.5d0*epotoriginal
      ekinbhoriginal=0.5d0*am(i)*((vx(i)-hdt*vxdot(i))**2
     $     +(vy(i)-hdt*vydot(i))**2+(vz(i)-hdt*vzdot(i))**2)

      ntot=ntot+1
      coeff=1.d0/(1.d0+thrownawaymass/am(i))
      x(ntot)=coeff*x(i)+thrownawaymx/(am(i)+thrownawaymass)
      y(ntot)=coeff*y(i)+thrownawaymy/(am(i)+thrownawaymass)
      z(ntot)=coeff*z(i)+thrownawaymz/(am(i)+thrownawaymass)
      vx(ntot)=coeff*vx(i)+thrownawaypx/(am(i)+thrownawaymass)
      vy(ntot)=coeff*vy(i)+thrownawaypy/(am(i)+thrownawaymass)
      vz(ntot)=coeff*vz(i)+thrownawaypz/(am(i)+thrownawaymass)
      vxdot(ntot)=coeff*vxdot(i)+thrownawayfx/(am(i)+thrownawaymass)
      vydot(ntot)=coeff*vydot(i)+thrownawayfy/(am(i)+thrownawaymass)
      vzdot(ntot)=coeff*vzdot(i)+thrownawayfz/(am(i)+thrownawaymass)
      am(ntot)=am(i)+thrownawaymass
      hp(ntot)=hp(i)
      rho(ntot)=rho(i)
      u(ntot)=u(i)
      udot(ntot)=udot(i)
      gx(ntot)=gx(i)
      gy(ntot)=gy(i)
      gz(ntot)=gz(i)
      grpot(ntot)=grpot(i)
      meanmolecular(ntot)=meanmolecular(i)
      cc(ntot)=cc(i)
      divv(ntot)=divv(i)
      icomp(ntot)=icomp(i)
      if(ncooling.ne.0)then
         ueq(ntot)=0d0
         tthermal(ntot)=0d0
         thermaltime(ntot)=0d0
      endif

      n=ntot
      if(nblock.eq.1) then
         call blkeat_move(no,ntot)
         call blkeat_bh(ntot)
      endif

      if(thrownawaynum.gt.0) then
         call gravquant
         if(nblock.eq.1) call blkeat_all
         call rho_and_h
         call eatgrav

         if(myrank.eq.0) then
            i=ntot
            ekinbhfinal=0.5d0*am(i)*((vx(i)-hdt*vxdot(i))**2
     $           +(vy(i)-hdt*vydot(i))**2+(vz(i)-hdt*vzdot(i))**2)
            epotfinal=0d0
            do i=1,ntot
               epotfinal=epotfinal+am(i)*grpot(i)
            enddo
            epotfinal=0.5d0*epotfinal

            write(69,*)'we have thrown away some particles:'
            write(69,*)'mass thrownaway=',thrownawaymass,thrownawaynum
            write(69,*)'new ntot=',ntot
            write(69,'(a,9g17.9)')'black hole is now located at',
     $           x(ntot),y(ntot),z(ntot)
            write(69,*)'black hole has 2*h=',2*hp(ntot)
            write(43,'(99g15.7)') t, thrownawaymass, thrownawaynum,
     $           thrownawayepot,thrownawayekin,thrownawayeint,
     $           epotfinal,epotoriginal,
     $           ekinbhfinal,ekinbhoriginal,
     $           thrownawayekin+thrownawayeint
     $           +(epotoriginal-epotfinal)
     $           +(ekinbhoriginal-ekinbhfinal)
         endif
         epoteat=epoteat+(epotoriginal-epotfinal)
         ekineat=ekineat+thrownawayekin+(ekinbhoriginal-ekinbhfinal)
         einteat=einteat+thrownawayeint

c     The dthnew half-kick that advance applied to v and u used accelerations
c     and udot evaluated with the swallowed particles still present.  Undo
c     it (exact for ncooling=0: v=vxo+(dth+dthnew)*vxdot), re-evaluate the
c     derivatives for the post-swallow particle set (rho_and_h was already
c     called above; on CPUs gravity is computed inside uvdots), and redo the
c     half-kick, so the first post-swallow step does not run on pre-swallow
c     forces.  Changes the dynamics slightly.
c     Not with block steps: there each particle keeps the acceleration of the
c     start of its step, and takes the new forces when the step ends.
         if(ncooling.eq.0 .and. nblock.ne.1) then
            do i=1,ntot
               vx(i)=vx(i)-hdt*vxdot(i)
               vy(i)=vy(i)-hdt*vydot(i)
               vz(i)=vz(i)-hdt*vzdot(i)
               if(u(i).ne.0.d0) u(i)=u(i)-hdt*udot(i)
            enddo
            if(ngr.ne.0) call gravforce
            call uvdots
            do i=1,ntot
               vx(i)=vx(i)+hdt*vxdot(i)
               vy(i)=vy(i)+hdt*vydot(i)
               vz(i)=vz(i)+hdt*vzdot(i)
               if(u(i).ne.0.d0) u(i)=u(i)+hdt*udot(i)
            enddo
         endif
      endif
      if(nblock.eq.1) call blkeat_end

      return
      end

********************************************************************
      subroutine eatgrav
c     the potential of all the particles, as they are now, on rank 0
      include 'starsmasher.h'
      include 'mpif.h'
      real*8 range(ntot),grpottot(ntot)
      integer i,mygravlength,ierr
      integer comm_worker
      common/gravworkers/comm_worker

      if(myrank.lt.ngravprocs) then
c     each processor will compute gravity for its chunk of particles
         do i=1,ntot
            range(i) = 4*hp(i)**2;
            if(u(i).eq.0.d0) range(i)=-range(i)
         enddo
         mygravlength=ngrav_upper-ngrav_lower+1
c     firsthalf/lasthalf_grav_forces are GPU routines; in the CPU build they
c     are empty stubs (cpu_grav.f), so grpot was never recomputed here and the
c     mpi_reduce below summed rank 0's already-reduced grpot with the other
c     ranks' stale partials, giving epotfinal ~2x.  Branch as balAV3.f does.
         if(nusegpus.eq.1)then
            if(ngravtree.eq.0) call firsthalf_grav_forces(ntot, ngrav_lower, mygravlength,
     $              x, y, z, am, range,q,nkernel)
            call grav_collect(ntot, gx, gy, gz, grpot)
         else
            call get_gravity_using_cpus
         endif

         if(ngravprocs.gt.1) then
            if(nusegpus.eq.1)then
c     mygravlength=ngrav_upper-ngrav_lower+1
               if(myrank.ne.0) then
                  call mpi_gatherv(grpot(ngrav_lower), mygravlength, mpi_double_precision,
     $                    grpot, gravrecvcounts, gravdispls, mpi_double_precision, 0,
     $                    comm_worker, ierr)
               else
                  call mpi_gatherv(mpi_in_place, mygravlength, mpi_double_precision,
     $                    grpot, gravrecvcounts, gravdispls, mpi_double_precision, 0,
     $                    comm_worker, ierr)
               endif
            else
               call mpi_reduce(grpot, grpottot, n, mpi_double_precision,
     $                 mpi_sum, 0, mpi_comm_world, ierr)
               if(myrank.eq.0) then
                  do i=1,n
                     grpot(i)=grpottot(i)
                  enddo
               endif
            endif
         endif

      endif

      return
      end
