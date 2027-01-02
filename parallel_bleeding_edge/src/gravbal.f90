!***********************************************************************
!     ngravbal=1: the gravity gives the whole system neither a force nor a torque.
!
!     The forces between two particles are equal and opposite and lie along the line between them, so the
!     sums of m*g and of m*(r x g) over all of the particles are zero.  This is not true with a tree, because
!     a node does not act on a leaf as the leaf acts on the node.  What is left moves the center of mass and
!     changes the angular momentum, a little in every step.
!
!     The error that the tree makes in the gravity of a particle is a small part of that gravity.  So of all
!     the corrections dg that make the two sums zero we take the one with the smallest sum of m*|dg|**2/|g|**2.
!     It is dg = |g|**2 (c + w x r), with the same c and w for all of the particles.  Without the factor |g|**2 it
!     would be the acceleration of a rigid body, which grows with the distance, and gas that has been thrown
!     far away would get a push that is not small next to its own gravity.
!
!     k_gbal, gbal_end and int_bal in SPHgrav_lib2/sph_gpu.cu make the same operations in the same order, for the steps that the GPU
!     advances, and find the same bits (Makefile: this file is compiled without fused multiplications and additions).
!***********************************************************************
      module gravbal_mod
      implicit none
      private
      public :: gb_apply
!     The sums over the particles are made in blocks of lb of them: nw times nl sums side by side over nrow rows, as the GPU makes
!     them.  Those of the blocks are added in nv parts.  The order is always the same, so the bits do not depend on the number of threads
      integer, parameter :: nl=32,nrow=8,nw=4,lb=nl*nrow*nw,nv=16
      contains

!     the particles n1 to n2 with the masses am at x, y, z have the gravity gx, gy, gz: takes the net force and the net torque away from
!     it.  nr ranks of comm do the gravity, each one of its own particles, and the sums are those of all of them
      subroutine gb_apply(n1,n2,nr,comm,am,x,y,z,gx,gy,gz)
      include 'mpif.h'
      integer, intent(in) :: n1,n2,nr,comm
      real*8, intent(in) :: am(*),x(*),y(*),z(*)
      real*8, intent(inout) :: gx(*),gy(*),gz(*)
      real*8, allocatable :: part(:,:)
      real*8 p(nl,16),s(16),m,mx,my,mz,q,qx,qy,qz,r(3),a(3),t(3),c(3),w(3),xx,yy,zz,xy,yz,zx,i1,i2,i3,c11,c22,c33,c12,c23,c31,det,tr
      integer i,j,k,l,o,b,nb,ierr
      nb=(n2-n1+lb)/lb
      allocate(part(16,nb))
!     with q=m*|g|**2: q, q*r, m*g, m*(r x g) and q*(xx,yy,zz,xy,yz,zx)
!$omp parallel do schedule(static) private(i,j,k,l,o,p,s,m,mx,my,mz,q,qx,qy,qz)
      do b=1,nb
         s=0.d0
         do k=0,nw-1
            p=0.d0
            do j=0,nrow-1
               i=n1-1+(b-1)*lb+k*nl*nrow+j*nl
!$omp simd private(m,mx,my,mz,q,qx,qy,qz)
               do l=1,min(nl,n2-i)
                  m=am(i+l)
                  mx=m*x(i+l)
                  my=m*y(i+l)
                  mz=m*z(i+l)
                  q=m*((gx(i+l)*gx(i+l)+gy(i+l)*gy(i+l))+gz(i+l)*gz(i+l))
                  qx=q*x(i+l)
                  qy=q*y(i+l)
                  qz=q*z(i+l)
                  p(l,1)=p(l,1)+q
                  p(l,2)=p(l,2)+qx
                  p(l,3)=p(l,3)+qy
                  p(l,4)=p(l,4)+qz
                  p(l,5)=p(l,5)+m*gx(i+l)
                  p(l,6)=p(l,6)+m*gy(i+l)
                  p(l,7)=p(l,7)+m*gz(i+l)
                  p(l,8)=p(l,8)+(my*gz(i+l)-mz*gy(i+l))
                  p(l,9)=p(l,9)+(mz*gx(i+l)-mx*gz(i+l))
                  p(l,10)=p(l,10)+(mx*gy(i+l)-my*gx(i+l))
                  p(l,11)=p(l,11)+qx*x(i+l)
                  p(l,12)=p(l,12)+qy*y(i+l)
                  p(l,13)=p(l,13)+qz*z(i+l)
                  p(l,14)=p(l,14)+qx*y(i+l)
                  p(l,15)=p(l,15)+qy*z(i+l)
                  p(l,16)=p(l,16)+qz*x(i+l)
               enddo
            enddo
            o=nl/2
            do while(o.ge.1)
               p(1:o,:)=p(1:o,:)+p(o+1:2*o,:)
               o=o/2
            enddo
            s=s+p(1,:)
         enddo
         part(:,b)=s
      enddo
      s=0.d0
      do k=0,nv-1
         p(1,:)=0.d0
         do b=int(int(nb,8)*k/nv)+1,int(int(nb,8)*(k+1)/nv)
            p(1,:)=p(1,:)+part(:,b)
         enddo
         s=s+p(1,:)
      enddo
      deallocate(part)
      if(nr.gt.1) call mpi_allreduce(mpi_in_place,s,16,mpi_double_precision,mpi_sum,comm,ierr)
      if(.not.s(1).gt.0.d0) return
!     the center r of the weights q, the net force a divided by their sum, and the torque t and the second moments of q about r
      r=s(2:4)/s(1)
      a=s(5:7)/s(1)
      t(1)=s(8)-(r(2)*s(7)-r(3)*s(6))
      t(2)=s(9)-(r(3)*s(5)-r(1)*s(7))
      t(3)=s(10)-(r(1)*s(6)-r(2)*s(5))
      xx=s(11)-s(2)*r(1)
      yy=s(12)-s(3)*r(2)
      zz=s(13)-s(4)*r(3)
      xy=s(14)-s(2)*r(2)
      yz=s(15)-s(3)*r(3)
      zx=s(16)-s(4)*r(1)
!     w = -(the inverse of the tensor of inertia of q) t, from the cofactors.  It has no inverse when all the weight is on a line, and then only the net force is
!     taken away
      i1=yy+zz
      i2=zz+xx
      i3=xx+yy
      c11=i2*i3-yz*yz
      c22=i3*i1-zx*zx
      c33=i1*i2-xy*xy
      c12=yz*zx+xy*i3
      c23=zx*xy+yz*i1
      c31=xy*yz+zx*i2
      det=(i1*c11-xy*c12)-zx*c31
      tr=((i1+i2)+i3)/3.d0
      w=0.d0
      if(det.gt.((1.d-12*tr)*tr)*tr) then
         w(1)=-((c11*t(1)+c12*t(2))+c31*t(3))/det
         w(2)=-((c12*t(1)+c22*t(2))+c23*t(3))/det
         w(3)=-((c31*t(1)+c23*t(2))+c33*t(3))/det
      endif
      c(1)=-a(1)-(w(2)*r(3)-w(3)*r(2))
      c(2)=-a(2)-(w(3)*r(1)-w(1)*r(3))
      c(3)=-a(3)-(w(1)*r(2)-w(2)*r(1))
!$omp parallel do simd schedule(static) private(q)
      do i=n1,n2
         q=(gx(i)*gx(i)+gy(i)*gy(i))+gz(i)*gz(i)
         gx(i)=gx(i)+q*(c(1)+(w(2)*z(i)-w(3)*y(i)))
         gy(i)=gy(i)+q*(c(2)+(w(3)*x(i)-w(1)*z(i)))
         gz(i)=gz(i)+q*(c(3)+(w(1)*y(i)-w(2)*x(i)))
      enddo
      end subroutine gb_apply
      end module gravbal_mod
