!***********************************************************************
!     The files out*.sph and restartrad.sph, written while the run goes on.
!
!     dump (output.f) writes a record for each particle and the run waits for the disk: with the SPH on a GPU, as long as many
!     steps.  dumpfile makes the same bytes in memory with all the threads, and one more thread writes them to the file while
!     the steps go on.
!
!     Records are written as the compiler writes them, and compilers (and their options) may differ: the first file of a run is
!     written by dump, as always, and read back.  If its bytes are those made here, the next files are written this way; if
!     not, dump writes all of them.  (With STARSMASHER_DUMPWAIT=1 in the environment dump writes all of them too.)
!
!     A run waits for the last file before it makes the next one, and at its end; stop waits too (atexit).  A file is written
!     as *.new and takes its name when it is whole, as wholedump does (output.f).  One that cannot be written stops the run.
!     Only functions of the C library are used in the thread, which every program is linked with.
!***********************************************************************
      module bgwrite_mod
      use iso_c_binding
      implicit none
      private
      public :: bg_room, bg_start, bg_wait, bg_same, bg_w
      integer(c_int32_t), allocatable, target, save :: bg_w(:)      ! the bytes of the file
      character(kind=c_char), target, save :: fname(256)
      character(kind=c_char), target, save :: fnew(256)=c_null_char  ! the name the file takes when it is whole
      integer(c_size_t), save :: nbytes=0
      integer, volatile, save :: ierror=0
      logical, save :: writing=.false., first=.true.
      integer(c_intptr_t), target, save :: thread=0
      interface
         function c_fopen(path,mode) bind(c,name='fopen') result(f)
         import
         type(c_ptr), value :: path
         character(kind=c_char), intent(in) :: mode(*)
         type(c_ptr) :: f
         end function c_fopen
         function c_fwrite(p,size,n,f) bind(c,name='fwrite') result(m)
         import
         type(c_ptr), value :: p,f
         integer(c_size_t), value :: size,n
         integer(c_size_t) :: m
         end function c_fwrite
         function c_fclose(f) bind(c,name='fclose') result(i)
         import
         type(c_ptr), value :: f
         integer(c_int) :: i
         end function c_fclose
         function c_rename(a,b) bind(c,name='rename') result(i)
         import
         type(c_ptr), value :: a,b
         integer(c_int) :: i
         end function c_rename
         function c_pthread_create(th,attr,fn,arg) bind(c,name='pthread_create') result(i)
         import
         type(c_ptr), value :: th,attr,arg
         type(c_funptr), value :: fn
         integer(c_int) :: i
         end function c_pthread_create
         function c_pthread_join(th,ret) bind(c,name='pthread_join') result(i)
         import
         integer(c_intptr_t), value :: th
         type(c_ptr), value :: ret
         integer(c_int) :: i
         end function c_pthread_join
         function c_atexit(fn) bind(c,name='atexit') result(i)
         import
         type(c_funptr), value :: fn
         integer(c_int) :: i
         end function c_atexit
      end interface
      contains

!     what the thread does: no Fortran input or output here, the run may be writing its log
      function bg_run(arg) bind(c) result(r)
      type(c_ptr), value :: arg
      type(c_ptr) :: r,f
      integer(c_size_t) :: m
      r=arg
      f=c_fopen(c_loc(fname),'wb'//c_null_char)
      if(.not.c_associated(f)) then
         ierror=1
         return
      endif
      m=c_fwrite(c_loc(bg_w),1_c_size_t,nbytes,f)
      if(m.ne.nbytes) ierror=2
      if(c_fclose(f).ne.0) ierror=2
      if(ierror.eq.0 .and. fnew(1).ne.c_null_char) then
         if(c_rename(c_loc(fname),c_loc(fnew)).ne.0) ierror=2
      endif
      end function bg_run

!     room for n words of 4 bytes (ok=.false.: there is no memory for them)
      subroutine bg_room(n,ok)
      integer(c_int64_t), intent(in) :: n
      logical, intent(out) :: ok
      integer i
      call bg_wait
      ok=.true.
      if(allocated(bg_w)) then
         if(size(bg_w,kind=c_int64_t).ge.n) return
         deallocate(bg_w)
      endif
      allocate(bg_w(n),stat=i)
      ok=i.eq.0
      end subroutine bg_room

!     write the first n words to the file name, and return at once; the file is then called new
      subroutine bg_start(name,new,n)
      character(len=*), intent(in) :: name,new
      integer(c_int64_t), intent(in) :: n
      type(c_ptr) :: r
      integer i,m
      m=min(len_trim(name),size(fname)-1)
      do i=1,m
         fname(i)=name(i:i)
      enddo
      fname(m+1)=c_null_char
      fnew(1)=c_null_char
      if(new.ne.name) then
         m=min(len_trim(new),size(fnew)-1)
         do i=1,m
            fnew(i)=new(i:i)
         enddo
         fnew(m+1)=c_null_char
      endif
      nbytes=4*n
      ierror=0
      if(first) i=c_atexit(c_funloc(bg_exit))
      first=.false.
      writing=.true.
      if(c_pthread_create(c_loc(thread),c_null_ptr,c_funloc(bg_run),c_null_ptr).ne.0) then
!        (no thread: the run writes it)
         writing=.false.
         r=bg_run(c_null_ptr)
         call bg_test
      endif
      end subroutine bg_start

!     until the file is written
      subroutine bg_wait()
      integer i
      if(.not.writing) return
      i=c_pthread_join(thread,c_null_ptr)
      writing=.false.
      call bg_test
      end subroutine bg_wait

      subroutine bg_test()
      include 'mpif.h'
      integer i,ierr
      if(ierror.eq.0) return
      write(0,*) 'dumpfile: error while ',trim(merge('opening','writing',ierror.eq.1)),' the file ',(fname(i),i=1,nlen())
      call mpi_abort(mpi_comm_world,2,ierr)
      end subroutine bg_test

      integer function nlen()
      nlen=0
      do while(fname(nlen+1).ne.c_null_char)
         nlen=nlen+1
      enddo
      end function nlen

!     at the end of the program, however it comes
      subroutine bg_exit() bind(c)
      integer i
      if(.not.writing) return
      i=c_pthread_join(thread,c_null_ptr)
      writing=.false.
      if(ierror.ne.0) write(0,*) 'dumpfile: error while writing the file ',(fname(i),i=1,nlen())
      end subroutine bg_exit

!     true if the file name holds the first n words, and nothing else
      logical function bg_same(name,n)
      character(len=*), intent(in) :: name
      integer(c_int64_t), intent(in) :: n
      integer, parameter :: nb=262144
      integer(c_int32_t), allocatable :: b(:)
      integer(c_int64_t) i,m,nsize
      integer iu,ios
      bg_same=.false.
      open(newunit=iu,file=name,form='unformatted',access='stream',status='old',action='read',iostat=ios)
      if(ios.ne.0) return
      inquire(unit=iu,size=nsize)
      if(nsize.eq.4*n) then
         allocate(b(nb))
         bg_same=.true.
         do i=0,n-1,nb
            m=min(int(nb,c_int64_t),n-i)
            read(iu,iostat=ios) b(1:m)
            if(ios.ne.0) then
               bg_same=.false.
            else if(any(b(1:m).ne.bg_w(i+1:i+m))) then
               bg_same=.false.
            endif
            if(.not.bg_same) exit
         enddo
      endif
      close(iu)
      end function bg_same
      end module bgwrite_mod

!     The file name (*.sph) with what dump writes.  Called by rank 0
      subroutine dumpfile(name)
      use bgwrite_mod
      use iso_c_binding, only: c_int32_t,c_int64_t
      include 'starsmasher.h'
      character(len=*) name
      integer, save :: mode=0          ! 0: no file yet, 1: the thread writes the files, 2: dump writes them
      real*8 divv(nmax)
      common/commdivv/divv
      common/jumpcomm/tjumpahead,rjump,rjumpfactor,rjumppercent,reentryfactor
      real*8 erad
      common/lostenergy/erad
      real*8 epoteat,ekineat,einteat
      common/eatenenergy/epoteat,ekineat,einteat
      integer lastnumstars
      common/starcount/lastnumstars
      integer(c_int64_t) nw,k0,k
      integer, parameter :: nhead=43   ! the words of the first record: 9 integers, 16 real*8 and the two lengths
      integer i,nr
      logical ok
      character(len=8) env
      character(len=len(name)+4) tmp
      tmp=name(1:index(name,'.sph')-1)//'.new'
      if(mode.eq.0) then
         call get_environment_variable('STARSMASHER_DUMPWAIT',env)
         if(env.ne.' ' .and. env.ne.'0') mode=2
      endif
      if(mode.ne.1) then
         call wholedump(name)
         if(mode.eq.2) return
      endif
!     the words of the first record, of those of the particles and of the last, each with its length in bytes before and after it
      nr=37
      if(ncooling.ne.0) nr=41
      nw=nhead+int(nr,c_int64_t)*ntot+3
      call bg_room(nw,ok)
      if(.not.ok) then
         if(mode.eq.1) then
            call wholedump(name)
         endif
         mode=2
         return
      endif
      call head(bg_w(1:nhead))
      k0=nhead
!$omp parallel do schedule(static) private(k)
      do i=1,ntot
         k=k0+int(nr,c_int64_t)*(i-1)
         call part(i,bg_w(k+1:k+nr))
      enddo
!$omp end parallel do
      k=k0+int(nr,c_int64_t)*ntot
      bg_w(k+1)=4
      bg_w(k+2)=ntot
      bg_w(k+3)=4
      if(mode.eq.0) then
         mode=2
         if(k+3.eq.nw) then
            if(bg_same(name,nw)) mode=1
         endif
         if(mode.eq.1) then
            write(69,*) 'dumpfile: from the next file on the snapshots are written while the run goes on'
         else
            write(69,*) 'dumpfile: this compiler writes other bytes, the run waits for each snapshot'
         endif
      else
         call bg_start(tmp,name,nw)
      endif
      contains

!     the first record of dump
      subroutine head(w)
      integer(c_int32_t), intent(out) :: w(nhead)
      w(1)=4*(nhead-2)
      w(2:3)=[ntot,nnopt]
      w(4:13)=transfer([hco,hfloor,sep0,tf,dtout],w)
      w(14:15)=[nout,nit]
      w(16:17)=transfer(t,w)
      w(18)=nav
      w(19:24)=transfer([alpha,beta,tjumpahead],w)
      w(25:26)=[ngr,nrelax]
      w(27:32)=transfer([trelax,dt,omega2],w)
      w(33)=ncooling
      w(34:35)=transfer(erad,w)
      w(36)=lastnumstars
      w(37:42)=transfer([epoteat,ekineat,einteat],w)
      w(43)=w(1)
      end subroutine head

!     the record of particle i
      subroutine part(i,w)
      integer, intent(in) :: i
      integer(c_int32_t), intent(out) :: w(nr)
      w(1)=4*(nr-2)
      w(2:33)=transfer([x(i),y(i),z(i),am(i),hp(i),rho(i),vx(i),vy(i),vz(i),vxdot(i),vydot(i),vzdot(i),u(i),udot(i),grpot(i), &
           meanmolecular(i)],w)
      w(34)=cc(i)
      w(35:36)=transfer(divv(i),w)
      if(nr.eq.41) w(37:40)=transfer([ueq(i),tthermal(i)],w)
      w(nr)=w(1)
      end subroutine part
      end subroutine dumpfile
