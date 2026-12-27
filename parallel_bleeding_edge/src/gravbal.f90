!***********************************************************************
!     ngravbal=1: the gravity gives the system neither a force nor a torque.
!
!     The particles attract each other with forces that are equal and opposite and lie along the line between the two, so the sum of m*g and that of m*(r x g) over all of them are zero.  With a tree they
!     are not: a node acts on a leaf in another way than the leaf on the node.  What is left (some 1e-5 of the sum of the absolute values) moves the centre of mass and changes the angular momentum, a
!     little in each step.
!
!     Of all the corrections that make the two sums zero the smallest one, in the sum of m*|dg|**2, is the acceleration of a rigid body, dg = c + w x r.  It moves and turns the whole system together: it
!     does not press, stretch or shear a star.  The exact gravity is one of the fields with no net force and no net torque and dg is the projection on them, so in that sum the error of the gravity can only
!     become smaller.  c and w come from the sums of m, m*r, m*g, m*(r x g) and m*r*r over the particles (gb_field).
!
!     The sums are made in single precision, which leaves about 1e-4 of the net force and torque there were, over 1024 particles at a time, and those of the blocks are added in double precision.  Everything has
!     a fixed order, so the bits do not depend on the number of threads; k_gbal, k_gbal_end and int_bal in SPHgrav_lib2/sph_gpu.cu make the same operations, for the steps that the GPU integrates, and give
!     the same bits (Makefile: this file is compiled without fused multiplications and additions).
!***********************************************************************
      module gravbal_mod
      implicit none
      private
      public :: gb_apply,flt
      integer, parameter :: ns=16          ! the sums: m, m*r (3), m*g (3), m*(r x g) (3), m*(xx yy zz xy yz zx)
!     sums side by side, rows of these, parts of a block (1024 particles), parts of all the blocks
      integer, parameter :: nl=32,nrow=8,nw=4,nv=16
      contains

!     a number in single precision as the GPU makes it: rounded to the nearest, and 0 if it is too small for an ordinary one
      elemental real*4 function flt(a)
!$omp declare simd(flt)
      real*8, intent(in) :: a
      flt=merge(0.0,real(a,4),abs(a).lt.real(tiny(1.0),8))
      end function flt

!     the n particles with the masses am at x, y, z have the gravity gx, gy, gz: takes the net force and the net torque away from it
      subroutine gb_apply(n,am,x,y,z,gx,gy,gz)
      integer, intent(in) :: n
      real*8, intent(in) :: am(n),x(n),y(n),z(n)
      real*8, intent(inout) :: gx(n),gy(n),gz(n)
      integer i
      real*4 c(3),w(3),fx,fy,fz
      call gb_field(n,am,x,y,z,gx,gy,gz,c,w)
!$omp parallel do simd schedule(static) private(fx,fy,fz)
      do i=1,n
         fx=flt(x(i))
         fy=flt(y(i))
         fz=flt(z(i))
         gx(i)=gx(i)+real(c(1)+(w(2)*fz-w(3)*fy),8)
         gy(i)=gy(i)+real(c(2)+(w(3)*fx-w(1)*fz),8)
         gz(i)=gz(i)+real(c(3)+(w(1)*fy-w(2)*fx),8)
      enddo
      end subroutine gb_apply

!     the correction dg = c + w x r
      subroutine gb_field(n,am,x,y,z,gx,gy,gz,c,w)
      integer, intent(in) :: n
      real*8, intent(in) :: am(n),x(n),y(n),z(n),gx(n),gy(n),gz(n)
      real*4, intent(out) :: c(3),w(3)
      integer, parameter :: lb=nl*nrow*nw
      real*4, allocatable :: part(:,:)
      real*4 s(nl,ns),p(ns),f(ns),m,fx,fy,fz,ax,ay,az,mx,my,mz,rm,r(3),a(3),t(3),xx,yy,zz,xy,yz,zx
      real*4 i0,i1,i2,j0,j1,j2,c00,c11,c22,c01,c02,c12,det,tr
      real*8 v(ns),tot(ns)
      integer b,nb,k,l,i,j,q,o,iv
      nb=(n+lb-1)/lb
      allocate(part(ns,nb))
!$omp parallel do schedule(static) private(k,l,i,j,q,o,s,p,m,fx,fy,fz,ax,ay,az,mx,my,mz)
      do b=1,nb
         p=0.0
         do k=0,nw-1
            s=0.0
            do j=0,nrow-1
               i=(b-1)*lb+k*nl*nrow+j*nl
!$omp simd private(m,fx,fy,fz,ax,ay,az,mx,my,mz)
               do l=1,min(nl,n-i)
                  m=flt(am(i+l))
                  fx=flt(x(i+l))
                  fy=flt(y(i+l))
                  fz=flt(z(i+l))
                  ax=flt(gx(i+l))
                  ay=flt(gy(i+l))
                  az=flt(gz(i+l))
                  mx=m*fx
                  my=m*fy
                  mz=m*fz
                  s(l,1)=s(l,1)+m
                  s(l,2)=s(l,2)+mx
                  s(l,3)=s(l,3)+my
                  s(l,4)=s(l,4)+mz
                  s(l,5)=s(l,5)+m*ax
                  s(l,6)=s(l,6)+m*ay
                  s(l,7)=s(l,7)+m*az
                  s(l,8)=s(l,8)+(my*az-mz*ay)
                  s(l,9)=s(l,9)+(mz*ax-mx*az)
                  s(l,10)=s(l,10)+(mx*ay-my*ax)
                  s(l,11)=s(l,11)+mx*fx
                  s(l,12)=s(l,12)+my*fy
                  s(l,13)=s(l,13)+mz*fz
                  s(l,14)=s(l,14)+mx*fy
                  s(l,15)=s(l,15)+my*fz
                  s(l,16)=s(l,16)+mz*fx
               enddo
            enddo
            do q=1,ns
               o=nl/2
               do while(o.ge.1)
                  do l=1,o
                     s(l,q)=s(l,q)+s(l+o,q)
                  enddo
                  o=o/2
               enddo
               p(q)=p(q)+s(1,q)
            enddo
         enddo
         part(:,b)=p
      enddo
      tot=0.d0
      do iv=0,nv-1
         v=0.d0
         do b=int(int(nb,8)*iv/nv)+1,int(int(nb,8)*(iv+1)/nv)
            do q=1,ns
               v(q)=v(q)+real(part(q,b),8)
            enddo
         enddo
         do q=1,ns
            tot(q)=tot(q)+v(q)
         enddo
      enddo
      deallocate(part)
      do q=1,ns
         f(q)=flt(tot(q))
      enddo
!     the centre of mass r and its acceleration a; the torque t and the elements of the inertia about it (i0 i1 i2: the diagonal, j0 j1 j2: the elements 23 31 12); its inverse from the cofactors
      c=0.0
      w=0.0
      if(.not.f(1).gt.0.0) return
      rm=1.0/f(1)
      do k=1,3
         r(k)=f(1+k)*rm
         a(k)=f(4+k)*rm
      enddo
      t(1)=f(8)-(r(2)*f(7)-r(3)*f(6))
      t(2)=f(9)-(r(3)*f(5)-r(1)*f(7))
      t(3)=f(10)-(r(1)*f(6)-r(2)*f(5))
      xx=f(11)-f(2)*r(1)
      yy=f(12)-f(3)*r(2)
      zz=f(13)-f(4)*r(3)
      xy=f(14)-f(2)*r(2)
      yz=f(15)-f(3)*r(3)
      zx=f(16)-f(4)*r(1)
      i0=yy+zz
      i1=zz+xx
      i2=xx+yy
      j0=-yz
      j1=-zx
      j2=-xy
      c00=i1*i2-j0*j0
      c11=i2*i0-j1*j1
      c22=i0*i1-j2*j2
      c01=j0*j1-j2*i2
      c02=j2*j0-i1*j1
      c12=j2*j1-i0*j0
      det=(i0*c00+j2*c01)+j1*c02
      tr=((i0+i1)+i2)/3.0
!     (particles on a line, or a single one: no torque can be taken away)
      if(det.gt.((1.0e-5*tr)*tr)*tr) then
         rm=1.0/det
         w(1)=-(((c00*t(1)+c01*t(2))+c02*t(3))*rm)
         w(2)=-(((c01*t(1)+c11*t(2))+c12*t(3))*rm)
         w(3)=-(((c02*t(1)+c12*t(2))+c22*t(3))*rm)
      endif
      c(1)=-a(1)-(w(2)*r(3)-w(3)*r(2))
      c(2)=-a(2)-(w(3)*r(1)-w(1)*r(3))
      c(3)=-a(3)-(w(1)*r(2)-w(2)*r(1))
      end subroutine gb_field
      end module gravbal_mod
