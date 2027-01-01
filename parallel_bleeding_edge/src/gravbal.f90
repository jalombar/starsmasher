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
!***********************************************************************
      module gravbal_mod
      implicit none
      private
      public :: gb_apply
!     The sums over the particles are made in blocks of lb of them, and those of the blocks are added in
!     order, so that the bits do not depend on the number of threads
      integer, parameter :: lb=1024
      contains

!     the n particles with the masses am at x, y, z have the gravity gx, gy, gz: takes the net force and the net torque away from it
      subroutine gb_apply(n,am,x,y,z,gx,gy,gz)
      integer, intent(in) :: n
      real*8, intent(in) :: am(n),x(n),y(n),z(n)
      real*8, intent(inout) :: gx(n),gy(n),gz(n)
      real*8, allocatable :: part(:,:)
      real*8 s(16),m,mx,my,mz,q,qx,qy,qz,r(3),a(3),t(3),c(3),w(3),xx,yy,zz,xy,yz,zx,i1,i2,i3,c11,c22,c33,c12,c23,c31,det
      integer i,b,nb
      nb=(n+lb-1)/lb
      allocate(part(16,nb))
!     with q=m*|g|**2: q, q*r, m*g, m*(r x g) and q*(xx,yy,zz,xy,yz,zx)
!$omp parallel do schedule(static) private(i,s,m,mx,my,mz,q,qx,qy,qz)
      do b=1,nb
         s=0.d0
         do i=(b-1)*lb+1,min(b*lb,n)
            m=am(i)
            mx=m*x(i)
            my=m*y(i)
            mz=m*z(i)
            q=m*(gx(i)**2+gy(i)**2+gz(i)**2)
            qx=q*x(i)
            qy=q*y(i)
            qz=q*z(i)
            s(1)=s(1)+q
            s(2)=s(2)+qx
            s(3)=s(3)+qy
            s(4)=s(4)+qz
            s(5)=s(5)+m*gx(i)
            s(6)=s(6)+m*gy(i)
            s(7)=s(7)+m*gz(i)
            s(8)=s(8)+(my*gz(i)-mz*gy(i))
            s(9)=s(9)+(mz*gx(i)-mx*gz(i))
            s(10)=s(10)+(mx*gy(i)-my*gx(i))
            s(11)=s(11)+qx*x(i)
            s(12)=s(12)+qy*y(i)
            s(13)=s(13)+qz*z(i)
            s(14)=s(14)+qx*y(i)
            s(15)=s(15)+qy*z(i)
            s(16)=s(16)+qz*x(i)
         enddo
         part(:,b)=s
      enddo
      s=0.d0
      do b=1,nb
         s=s+part(:,b)
      enddo
      deallocate(part)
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
      det=i1*c11-xy*c12-zx*c31
      w=0.d0
      if(det.gt.1.d-12*((i1+i2+i3)/3.d0)**3) then
         w(1)=-(c11*t(1)+c12*t(2)+c31*t(3))/det
         w(2)=-(c12*t(1)+c22*t(2)+c23*t(3))/det
         w(3)=-(c31*t(1)+c23*t(2)+c33*t(3))/det
      endif
      c(1)=-a(1)-(w(2)*r(3)-w(3)*r(2))
      c(2)=-a(2)-(w(3)*r(1)-w(1)*r(3))
      c(3)=-a(3)-(w(1)*r(2)-w(2)*r(1))
!$omp parallel do schedule(static) private(q)
      do i=1,n
         q=gx(i)**2+gy(i)**2+gz(i)**2
         gx(i)=gx(i)+q*(c(1)+(w(2)*z(i)-w(3)*y(i)))
         gy(i)=gy(i)+q*(c(2)+(w(3)*x(i)-w(1)*z(i)))
         gz(i)=gz(i)+q*(c(3)+(w(1)*y(i)-w(2)*x(i)))
      enddo
      end subroutine gb_apply
      end module gravbal_mod
