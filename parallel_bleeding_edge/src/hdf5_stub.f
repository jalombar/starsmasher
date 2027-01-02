c     Stand-in for hdf5_dump.c in a build made without HDF5, so that the
c     calls in output.f link.  make HDF5=1 compiles the real writer instead.
c     ss_h5_available says there is no writer, init stops a run that asks for
c     nhdf5>0, and so nothing else here is ever called but ss_h5_wait, at the
c     end of a run: there is no file to wait for.
      function ss_h5_available() bind(c,name='ss_h5_available')
      use iso_c_binding, only: c_int
      integer(c_int) :: ss_h5_available
      ss_h5_available=0
      end
************************************************************************
      function ss_h5_begin() bind(c,name='ss_h5_begin')
      use iso_c_binding, only: c_int
      integer(c_int) :: ss_h5_begin
      ss_h5_begin=1
      end
************************************************************************
      function ss_h5_column() bind(c,name='ss_h5_column')
      use iso_c_binding, only: c_int
      integer(c_int) :: ss_h5_column
      ss_h5_column=1
      end
************************************************************************
      function ss_h5_go() bind(c,name='ss_h5_go')
      use iso_c_binding, only: c_int
      integer(c_int) :: ss_h5_go
      ss_h5_go=1
      end
************************************************************************
      function ss_h5_wait() bind(c,name='ss_h5_wait')
      use iso_c_binding, only: c_int
      integer(c_int) :: ss_h5_wait
      ss_h5_wait=0
      end
