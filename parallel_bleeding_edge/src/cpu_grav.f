      subroutine get_gravity_using_cpus
      include 'starsmasher.h'
      integer i,j,jlower,jupper
      real*8 dr1,dr2,dr3
      real*8 r2,rinv,rinv2,mrinv1,mrinv3,gacc,gpot
      real*8 invq1,qq1,q21,q31,invq21,invq31,acc1,
     $     pot1,g1,mj11,mj21
      real*8 invq2,qq2,q22,q32,invq22,invq32,acc2,
     $     pot2,g2,mj12,mj22
      real*8 dgx, dgy, dgz
      real*8 ami, amj, massratio
      real*8 twohpi, twohpj, fourhpi2, fourhpj2

c      write(69,*) 'particle',ntot,'has u,x,y,z,m,h=',
c     $     u(ntot),x(ntot),y(ntot),z(ntot),am(ntot),hp(ntot)

      do i=1,ntot
         gx(i)=0.d0
         gy(i)=0.d0
         gz(i)=0.d0
         grpot(i)=0.d0
      enddo

      if(nselfgravity.eq.0)then
         jlower=ntot
         if(u(jlower).ne.0.d0)then
            write(69,*)'last particle not a point particle?'
            stop
         endif
      endif
      jupper=ntot

      do i=ngrav_lower,ngrav_upper

         if(i.eq.ntot) jlower=1 ! so any last point particle interacts with everything

         if(nselfgravity.eq.1) jlower=i

         ami=am(i)
         twohpi=2*hp(i)
         fourhpi2=twohpi*twohpi

         if(nkernel.eq.0) then
c     nkernel=0 is the cubic spline kernel

            do j=jlower,jupper
               dr1=x(j)-x(i)
               dr2=y(j)-y(i)
               dr3=z(j)-z(i)
               r2=dr1**2+dr2**2+dr3**2
               rinv  = 1/sqrt(r2)
               rinv2 = rinv   * rinv
               amj=am(j)
               twohpj=2*hp(j)
               fourhpj2=twohpj*twohpj
               massratio=ami/amj
               mrinv1 = rinv   * amj
               mrinv3 = rinv2  * mrinv1
               if(r2.ge.max(fourhpi2,fourhpj2))then
                  dgx=mrinv3 * dr1
                  dgy=mrinv3 * dr2
                  dgz=mrinv3 * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) -mrinv1
                  grpot(j) = grpot(j) -mrinv1*massratio
               else
                  if(r2.gt.0)then
                     invq1= rinv * twohpi
                     invq2= rinv * twohpj
                     qq1= 1/invq1
                     qq2= 1/invq2
                  else
                     invq1= 0.d0
                     invq2= 0.d0
                     qq1= 0.d0
                     qq2= 0.d0
                  endif
                  q21=qq1*qq1
                  q22=qq2*qq2
                  q31=qq1*q21
                  q32=qq2*q22
                  invq21=invq1*invq1
                  invq22=invq2*invq2
                  invq31=invq1*invq21
                  invq32=invq2*invq22
                  if(qq1.lt.0.5d0) then
                     acc1=
     $                    10.666666666667d0+q21*(32.0d0*qq1-38.4d0)
                     pot1=     -2.8d0+q21*(5.333333333333d0+q21*
     $                    (6.4d0*qq1-9.6d0))
                  else
                     acc1=
     $                    21.333333333333d0-48.0d0*qq1+38.4d0*q21
     $                    -10.666666666667d0*q31-0.066666666667d0*invq31
                     pot1=    
     $                    -3.2d0+0.066666666667d0*invq1+q21*
     $                    (10.666666666667d0+qq1*(-16.0d0+qq1*
     $                    (9.6d0-2.133333333333d0*qq1)))
                  endif
                  if(qq2.lt.0.5d0) then
                     acc2=
     $                    10.666666666667d0+q22*(32.0d0*qq2-38.4d0)
                     pot2=     -2.8d0+q22*(5.333333333333d0+q22*
     $                    (6.4d0*qq2-9.6d0))
                  else
                     acc2=
     $                    21.333333333333d0-48.0d0*qq2+38.4d0*q22
     $                    -10.666666666667d0*q32-0.066666666667d0*invq32
                     pot2=     
     $                    -3.2d0+0.066666666667d0*invq2+q22*
     $                    (10.666666666667d0+qq2*(-16.0d0+qq2*
     $                    (9.6d0-2.133333333333d0*qq2)))
                  endif
                  mj11=amj/twohpi
                  mj12=amj/twohpj
                  mj21=mj11/fourhpi2
                  mj22=mj12/fourhpj2
                  if(r2.le.fourhpi2)then
                     g1=1
                  else
                     g1=0
                  endif
                  if(r2.le.fourhpj2)then
                     g2=1
                  else
                     g2=0
                  endif
                  if(r2.gt.0)then
                     gacc=0.5d0*(g1*mj21*acc1+(1.0d0-g1)*mrinv3+
     $                    g2*mj22*acc2+(1.0d0-g2)*mrinv3)
                     gpot=0.5d0*(g1*mj11*pot1+(g1-1.0d0)*mrinv1+
     $                    g2*mj12*pot2+(g2-1.0d0)*mrinv1)
                  else
                     gacc=0.d0
                     if(u(i).ne.0)then
                        gpot=-0.7d0*(mj11 + mj12) ! 0.7 instead of 1.4 so that we don't double count below when i=j
                     else
                        gpot=0.d0
                     endif
                  endif
                  dgx=gacc * dr1
                  dgy=gacc * dr2
                  dgz=gacc * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) + gpot
                  grpot(j) = grpot(j) + gpot*massratio
               endif
            enddo
         else if (nkernel.eq.1) then
c     nkernel=1 is the Wendland W_{3,3} kernel

            do j=jlower,jupper
               dr1=x(j)-x(i)
               dr2=y(j)-y(i)
               dr3=z(j)-z(i)
               r2=dr1**2+dr2**2+dr3**2
               rinv  = 1/sqrt(r2)
               rinv2 = rinv   * rinv
               amj=am(j)
               twohpj=2*hp(j)
               fourhpj2=twohpj*twohpj
               massratio=ami/amj
               mrinv1 = rinv   * amj
               mrinv3 = rinv2  * mrinv1
               if(r2.ge.max(fourhpi2,fourhpj2))then
                  dgx=mrinv3 * dr1
                  dgy=mrinv3 * dr2
                  dgz=mrinv3 * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) -mrinv1
                  grpot(j) = grpot(j) -mrinv1*massratio
               else
                  if(r2.gt.0)then
                     invq1= rinv * twohpi
                     invq2= rinv * twohpj
                     qq1= 1/invq1
                     qq2= 1/invq2
                  else
                     invq1= 0.d0
                     invq2= 0.d0
                     qq1= 0.d0
                     qq2= 0.d0
                  endif
!     Relate to the CUDA code grav_force_direct.cu...
!     qq1 = q.x,  qq2 = q.y
!     q21 = q2.x, q22 = q2.y
                  q21=qq1*qq1 
                  q22=qq2*qq2
                  q31=qq1*q21
                  q32=qq2*q22
                  invq21=invq1*invq1
                  invq22=invq2*invq2
                  invq31=invq1*invq21
                  invq32=invq2*invq22
                  acc1=28.4375d0 + q21 * ( (-187.6875d0) + q21 * (
     $                 804.375d0 + q21 * ( (-4379.375d0) + qq1 * (
     $                 9009.d0 + qq1 * ( (-8957.8125d0) + qq1 * (5005.d0
     $                 + qq1 * ( (-1515.9375d0) + 195.d0*qq1)))))))
                  acc2=28.4375d0 + q22 * ( (-187.6875d0) + q22 * (
     $                 804.375d0 + q22 * ( (-4379.375d0) + qq2 * (
     $                 9009.d0 + qq2 * ( (-8957.8125d0) + qq2 * (5005.d0
     $                 + qq2 * ( (-1515.9375d0) + 195.d0*qq2)))))))
                  mj11=amj/twohpi
                  mj12=amj/twohpj
                  mj21=mj11/fourhpi2
                  mj22=mj12/fourhpj2
                  if(r2.le.fourhpi2)then
                     g1=1
                     pot1=(-3.828125d0) + q21 * (14.21875d0 + q21 * (
     $                    (-46.921875d0) + q21 * (134.0625d0 + q21 * (
     $                    (-547.421875d0) + qq1 * (1001.d0 + qq1 * (
     $                    (-895.78125d0) + qq1 * (455.d0 + qq1 * (
     $                    (-126.328125d0) + 15.d0*qq1))))))))
                  else
                     g1=0
                     pot1=0
                  endif
                  if(r2.le.fourhpj2)then
                     g2=1
                     pot2=(-3.828125d0) + q22 * (14.21875d0 + q22 * (
     $                    (-46.921875d0) + q22 * (134.0625d0 + q22 * (
     $                    (-547.421875d0) + qq2 * (1001.d0 + qq2 * (
     $                    (-895.78125d0) + qq2 * (455.d0 + qq2 * (
     $                    (-126.328125d0) + 15.d0*qq2))))))))
                  else
                     g2=0
                     pot2=0
                  endif
                  if(r2.gt.0)then
                     gacc=0.5d0*(g1*mj21*acc1+(1.0d0-g1)*mrinv3+
     $                    g2*mj22*acc2+(1.0d0-g2)*mrinv3)
                     gpot=0.5d0*(mj11*pot1+(g1-1.0d0)*mrinv1+
     $                    mj12*pot2+(g2-1.0d0)*mrinv1)
                  else
                     gacc=0.d0
                     if(u(i).ne.0)then
                        gpot=-0.5d0*1.9140625d0*(mj11 + mj12) ! 0.5 factor is so that we don't double count below when i=j
                     else
                        gpot=0.d0
                     endif
                  endif
                  dgx=gacc * dr1
                  dgy=gacc * dr2
                  dgz=gacc * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) + gpot
                  grpot(j) = grpot(j) + gpot*massratio
               endif
            enddo
         else
c     nkernel=2 is the Wendland C4 kernel

            do j=jlower,jupper
               dr1=x(j)-x(i)
               dr2=y(j)-y(i)
               dr3=z(j)-z(i)
               r2=dr1**2+dr2**2+dr3**2
               rinv  = 1/sqrt(r2)
               rinv2 = rinv   * rinv
               amj=am(j)
               twohpj=2*hp(j)
               fourhpj2=twohpj*twohpj
               massratio=ami/amj
               mrinv1 = rinv   * amj
               mrinv3 = rinv2  * mrinv1
               if(r2.ge.max(fourhpi2,fourhpj2))then
                  dgx=mrinv3 * dr1
                  dgy=mrinv3 * dr2
                  dgz=mrinv3 * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) -mrinv1
                  grpot(j) = grpot(j) -mrinv1*massratio
               else
                  if(r2.gt.0)then
                     invq1= rinv * twohpi
                     invq2= rinv * twohpj
                     qq1= 1/invq1
                     qq2= 1/invq2
                  else
                     invq1= 0.d0
                     invq2= 0.d0
                     qq1= 0.d0
                     qq2= 0.d0
                  endif
!     Relate to the CUDA code grav_force_direct.cu...
!     qq1 = q.x,  qq2 = q.y
!     q21 = q2.x, q22 = q2.y
                  q21=qq1*qq1 
                  q22=qq2*qq2
                  q31=qq1*q21
                  q32=qq2*q22
                  invq21=invq1*invq1
                  invq22=invq2*invq2
                  invq31=invq1*invq21
                  invq32=invq2*invq22
                  acc1=20.625d0 + q21 * ( (-115.5d0) + q21 * (618.75d0 +
     $                 qq1 * ( (-1155.d0) + qq1 * (962.5d0 + qq1 * (
     $                 (-396.d0) + 65.625d0 * qq1)))))
                  acc2=20.625d0 + q22 * ( (-115.5d0) + q22 * (618.75d0 +
     $                 qq2 * ( (-1155.d0) + qq2 * (962.5d0 + qq2 * (
     $                 (-396.d0) + 65.625d0 * qq2)))))
                  mj11=amj/twohpi
                  mj12=amj/twohpj
                  mj21=mj11/fourhpi2
                  mj22=mj12/fourhpj2
                  if(r2.le.fourhpi2)then
                     g1=1
                     pot1=(-3.4375d0) + q21 * (10.3125d0 + q21 * (
     $                    (-28.875d0)  + q21 * (103.125d0 + qq1 *(
     $                    (-165.d0) + qq1 * (120.3125d0 + qq1 * ( (-44.d0)
     $                    + 6.5625d0*qq1))))))
                  else
                     g1=0
                     pot1=0
                  endif
                  if(r2.le.fourhpj2)then
                     g2=1
                     pot2=(-3.4375d0) + q22 * (10.3125d0 + q22 * (
     $                    (-28.875d0)  + q22 * (103.125d0 + qq2 *(
     $                    (-165.d0) + qq2 * (120.3125d0 + qq2 * ( (-44.d0)
     $                    + 6.5625d0*qq2))))))
                  else
                     g2=0
                     pot2=0
                  endif
                  if(r2.gt.0)then
                     gacc=0.5d0*(g1*mj21*acc1+(1.0d0-g1)*mrinv3+
     $                    g2*mj22*acc2+(1.0d0-g2)*mrinv3)
                     gpot=0.5d0*(mj11*pot1+(g1-1.0d0)*mrinv1+
     $                    mj12*pot2+(g2-1.0d0)*mrinv1)
                  else
                     gacc=0.d0
                     if(u(i).ne.0)then
                        gpot=-0.5d0*1.71875d0*(mj11 + mj12) ! 0.5 factor is so that we don't double count below when i=j
                     else
                        gpot=0.d0
                     endif
                  endif
                  dgx=gacc * dr1
                  dgy=gacc * dr2
                  dgz=gacc * dr3
                  gx(i) = gx(i) + dgx
                  gx(j) = gx(j) - dgx*massratio
                  gy(i) = gy(i) + dgy
                  gy(j) = gy(j) - dgy*massratio
                  gz(i) = gz(i) + dgz
                  gz(j) = gz(j) - dgz*massratio
                  grpot(i) = grpot(i) + gpot
                  grpot(j) = grpot(j) + gpot*massratio
               endif
            enddo
         endif
      enddo

      return
      end

      subroutine set_nusegpus
      implicit none
      integer nintvar,neos,nusegpus,nselfgravity,ncooling,nkernel
      common/integration/nintvar,neos,nusegpus,nselfgravity,ncooling,
     $     nkernel
      nusegpus=0
      return
      end

      subroutine get_gpu_count(actual_gpu_count,myrank_in)
      implicit none
      integer actual_gpu_count,myrank_in
      actual_gpu_count=0
      return
      end

c     the number of multiprocessors of the GPU: 0, not known (no GPU here)
      subroutine get_gpu_sm_count(nsm,myrank_in)
      implicit none
      integer nsm,myrank_in
      nsm=0
      return
      end

      subroutine firsthalf_grav_forces(ntot, ngrav_lower, mygravlength,
     $     x, y, z, am, range, q, nkernel)
      integer ntot,ngrav_lower,mygravlength,q,nkernel
      real*8 x(ntot),y(ntot),z(ntot),am(ntot),range(ntot)
      return
      end

      subroutine firsthalf_grav_forces_list(ntot, ngrav_lower,
     $     mygravlength, nlist, ilist, x, y, z, am, range, nkernel)
      integer ntot,ngrav_lower,mygravlength,nlist,ilist(ntot),nkernel
      real*8 x(ntot),y(ntot),z(ntot),am(ntot),range(ntot)
      return
      end

      subroutine lasthalf_grav_forces(ntot, gx, gy, gz, grpot)
      integer ntot
      real*8 gx(ntot),gy(ntot),gz(ntot),grpot(ntot)
      return
      end

      subroutine gpu_init_dev(i,theta_angle)
      integer i
      real*8 theta_angle
      return
      end

      subroutine gpu_set_hilo(ngravhilo)
      integer ngravhilo
      return
      end

      subroutine gpu_set_ndev(i,n,np)
      integer i,n,np
      return
      end

      subroutine firsthalf_grav_forces_far(ntot, ngrav_lower, mygravlength,
     $     x, y, z, am, range, q, nkernel, ok)
      integer ntot,ngrav_lower,mygravlength,q,nkernel,ok
      real*8 x(ntot),y(ntot),z(ntot),am(ntot),range(ntot)
      ok=0
      return
      end

      subroutine firsthalf_grav_forces_near(ntot, x, y, z, am, range,
     $     nkernel)
      integer ntot,nkernel
      real*8 x(ntot),y(ntot),z(ntot),am(ntot),range(ntot)
      return
      end

      subroutine gravity_far_abort
      return
      end

c     ngravtree=2 (the tree gravity on the GPUs) needs the CUDA library: gravtree.f90 calls these, init.f asks
c     gpu_tree_available first
      subroutine gpu_tree_available(ok)
      integer ok
      ok=0
      return
      end

      subroutine gpu_tree_reserve(n, nnode, pa, pb, pneed, pnf,
     $     pni, pwork, pout)
      integer n,nnode
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_send(n, nnode, nwork, ph, nh)
      integer n,nnode,nwork
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_launch(n, nnode, nwork, nkernel, theta2)
      integer n,nnode,nwork,nkernel
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_order4(nnode, maxnear, pno)
      integer nnode,maxnear
      integer*8 pno
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_points(np, ip)
      integer np,ip(*)
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_order_buf(n, pg)
      integer n
      integer*8 pg
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_send_order(n)
      integer n
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_src(org)
      real*8 org(3)
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_sph_tree_src(n, ok)
      integer n, ok
      ok=0
      end

      subroutine gpu_sph_tree_held(n, ok)
      integer n, ok
      ok=0
      end

      subroutine gpu_sph_stayed(same)
      integer same
      same=0
      end

      subroutine gpu_sph_order(step, next)
      integer step, next
      end

      subroutine gpu_tree_make(n,nkernel,theta2,lim,order,maxnear,np,ip,
     $     hp)
      integer n,nkernel,lim(3),order,maxnear,np,ip(*)
      real*8 theta2,hp(*)
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_bring_order(n, pg)
      integer n
      integer*8 pg
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

      subroutine gpu_tree_wait(ierr)
      integer ierr
      stop 'ngravtree=2 needs the CUDA (NVIDIA GPU) build'
      end

c     SPH on the GPU (ngpusph): the CUDA library has it, this build does not (gpusph.f90 asks gpu_sph_available first)
      subroutine gpu_sph_available(ok)
      integer ok
      ok=0
      return
      end

      subroutine gpu_sph_setup(localrank,ngpuperrank,ngravprocs,ierr)
      integer localrank,ngpuperrank,ngravprocs,ierr
      ierr=1
      return
      end

      subroutine gpu_sph_tables(ntab,gtab,dgdhtab,wtab,dwdhtab,
     $     dphidhtab,ctab,ierr)
      integer ntab,ierr
      real*8 gtab(*),dgdhtab(*),wtab(*),dwdhtab(*),dphidhtab(*),ctab
      ierr=1
      return
      end

      subroutine gpu_sph_rhoh(n,nlow,nup,nmaxarr,x,y,z,am,u,hp,divv,
     $     rho,omega,om0,psi,wn,zeta,nn,first,sflag,list,listcap,ltot,
     $     dt,hfloor,nnopt,nselfg,skin,skiplist,work,ierr)
      integer n,nlow,nup,nmaxarr,nn(*),first(*),sflag(*),list(*)
      integer listcap,ltot,nnopt,nselfg,skiplist,ierr
      integer*8 work
      real*8 x(*),y(*),z(*),am(*),u(*),hp(*),divv(*),rho(*),omega(*)
      real*8 om0(*),psi(*),wn(*),zeta(*),dt,hfloor,skin
      ltot=0
      ierr=1
      return
      end

      subroutine gpu_sph_getlists(list,ierr)
      integer list(*),ierr
      ierr=1
      return
      end

      subroutine gpu_sph_fearly(n,vx,vy,vz,u,ierr)
      integer n,ierr
      real*8 vx(*),vy(*),vz(*),u(*)
      ierr=1
      return
      end

      subroutine gpu_sph_ftables(ntab,dwtab,dgtab,ierr)
      integer ntab,ierr
      real*8 dwtab(*),dgtab(*)
      ierr=1
      return
      end

      subroutine gpu_sph_forces(n,nmaxarr,nt,nloop,contig,tp,tiw,x,y,z,
     $     vx,vy,vz,am,u,hp,rho,por2,om,om0,psi,nn,first,list,listcap,
     $     act,blocks,alpha1,beta1,hfloor,gam,nav,nintvar,relaxnoheat,
     $     udotother,ngr,useb,prec,mvx,mvy,mvz,mgx,mgy,mgz,udot,uijmax,
     $     divv,nlarge,work,ierr)
      integer n,nmaxarr,nt,nloop,contig,tp(*),tiw(*),nn(*),first(*)
      integer list(*),listcap,act(*),blocks,nav,nintvar,relaxnoheat
      integer udotother,ngr,useb,prec,nlarge,ierr
      integer*8 work
      real*8 x(*),y(*),z(*),vx(*),vy(*),vz(*),am(*),u(*),hp(*),rho(*)
      real*8 por2(*),om(*),om0(*),psi(*),alpha1,beta1,hfloor,gam
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*),udot(*)
      real*8 uijmax(*),divv(*)
      nlarge=0
      ierr=1
      return
      end

c     the integration on the device (gpusph.f90, gi_*): the CUDA library has it, this build does not (gpusph.f90 never asks for it here: gpu_sph_available says 0)
      subroutine gpu_sph_int_flags(fl)
      integer fl
      fl=0
      return
      end

      subroutine gpu_sph_int_hash14(i,w,out)
      integer i
      integer*8 out
      real*8 w(*)
      out=0
      return
      end

c     the results straight to the arrays of the CPU (gpusph.f90, gs_direct): the CUDA library has it, this build does not
      subroutine gpu_sph_direct_arrays(nm,ax,ay,az,g1,g2,g3,g4,ud,uj,dv,
     $     po,te,x,y,z,vx,vy,vz,u,vxo,vyo,vzo,uo)
      integer nm
      real*8 ax(*),ay(*),az(*),g1(*),g2(*),g3(*),g4(*),ud(*),uj(*)
      real*8 dv(*),po(*),te(*),x(*),y(*),z(*),vx(*),vy(*),vz(*),u(*)
      real*8 vxo(*),vyo(*),vzo(*),uo(*)
      end

      subroutine gpu_sph_state(n,dt,ok)
      integer n,ok
      real*8 dt
      ok=0
      end

      subroutine gpu_sph_state_wait(what)
      integer what
      end

      subroutine gpu_sph_vpget(n,nit,ax,ay,az,bx,by,bz)
      integer n,nit
      real*8 ax(*),ay(*),az(*),bx(*),by(*),bz(*)
      end

      subroutine gpu_sph_direct_ask(yes)
      integer yes
      end

      subroutine gpu_sph_direct_now(yes)
      integer yes
      yes=0
      end

      subroutine gpu_sph_direct_wait(what)
      integer what
      end

      subroutine gpu_sph_direct_undo(n,mvx,mvy,mvz,mgx,mgy,mgz)
      integer n
      real*8 mvx(*),mvy(*),mvz(*),mgx(*),mgy(*),mgz(*)
      end

      subroutine gpu_sph_left(m,list)
      integer m,list(*)
      m=-1
      end

      subroutine gpu_sph_direct_stats(s)
      integer*8 s(*)
      s(1:5)=0
      end

      subroutine gpu_sph_int_gok(nev)
      integer nev
      end

      subroutine gpu_sph_int_gmade(yes)
      integer yes
      yes=0
      end

      subroutine gpu_sph_int_gerr(e2,g2)
      real*8 e2,g2
      e2=0.d0
      g2=0.d0
      end

      subroutine gpu_sph_int_gget(n,nev,g)
      integer n,nev
      real*4 g(4,*)
      end

      subroutine gpu_sph_int_gput(n,nev,g)
      integer n,nev
      real*4 g(4,*)
      end

      subroutine gpu_sph_keep(yes)
      integer yes
      end

      subroutine gpu_sph_keep_now(yes)
      integer yes
      yes=0
      end

      subroutine gpu_sph_bring
      end

      subroutine gpu_sph_keep_stats(s)
      integer*8 s(*)
      s(1:2)=0
      end

      subroutine gpu_sph_int_file(near,t,tw,ok)
      integer near,ok
      real*8 t,tw
      ok=0
      end

      subroutine gpu_sph_file_ok(n,dt,ok)
      integer n,ok
      real*8 dt
      ok=0
      end

      subroutine gpu_sph_file(n)
      integer n
      end

      subroutine gpu_sph_file_wait
      end

      subroutine gpu_sph_file_stats(s)
      integer*8 s
      s=0
      end

      subroutine gpu_sph_enout_on(yes)
      integer yes
      yes=0
      end

      subroutine gpu_sph_enout(v,ok)
      real*8 v(*)
      integer ok
      ok=0
      end

      subroutine gpu_tree_bring
      end

      subroutine gpu_sph_many_stats(s)
      integer*8 s(*)
      s(1)=0
      s(2)=0
      s(3)=0
      return
      end

      subroutine gpu_sph_order_stats(s)
      integer*8 s(*)
      s(1)=0
      s(2)=0
      return
      end

      subroutine gpu_sph_int_stats(s)
      integer*8 s(*)
      integer k
      do k=1,16
         s(k)=0
      enddo
      return
      end

      subroutine gpu_sph_int_gind(g,n)
      integer g(*),n
      return
      end

      subroutine gpu_sph_int_go(n,nlow,nup,dt,dth,dthnew,skin,skiplist,
     $     hfloor,nnopt,nselfg,ngrav,vxo,vyo,vzo,uo,vxdot,vydot,vzdot,
     $     udot,uijmax,divv,ntied,status)
      integer n,nlow,nup,skiplist,nnopt,nselfg,ngrav,ntied,status
      real*8 dt,dth,dthnew,skin,hfloor
      real*8 vxo(*),vyo(*),vzo(*),uo(*),vxdot(*),vydot(*),vzdot(*)
      real*8 udot(*),uijmax(*),divv(*)
      status=1
      return
      end

      subroutine gpu_sph_int_check(n,nlow,nup,dt,skin,skiplist,hfloor,
     $     nnopt,nselfg,hosthash,x,y,z,vx,vy,vz,u,vxo,vyo,vzo,uo,hp,
     $     divv,am,trust,adopt)
      integer n,nlow,nup,skiplist,nnopt,nselfg,trust,adopt
      integer*8 hosthash
      real*8 dt,skin,hfloor
      real*8 x(*),y(*),z(*),vx(*),vy(*),vz(*),u(*),vxo(*),vyo(*)
      real*8 vzo(*),uo(*),hp(*),divv(*),am(*)
      adopt=0
      return
      end

      subroutine gpu_sph_int_grav(k,nev,line,a1,a2,w)
      integer k,nev,line
      real*8 a1,a2,w
      end

      subroutine gpu_sph_solved(yes)
      integer yes
      yes=0
      return
      end
      subroutine gpu_sph_int_disarm
      end

      subroutine gpu_sph_eos(on,amu,c,need,few,get,grav,after)
      use iso_c_binding
      integer on
      real*8 amu(*),c(*)
      type(c_funptr) need,few,get,grav,after
      end

      subroutine gpu_sph_int_drag(on,ospin,tdrag)
      integer on
      real*8 ospin,tdrag
      end
      subroutine gpu_sph_int_bal(on)
      integer on
      end
      subroutine gpu_sph_int_heat(on)
      integer on
      end
      subroutine gpu_sph_int_tie(most,light,cb)
      use iso_c_binding
      integer most
      real*8 light
      type(c_funptr) cb
      end
      subroutine gpu_sph_int_few(most,old,ratio,cour,start,cb)
      use iso_c_binding
      integer most,old,start
      real*8 ratio,cour
      type(c_funptr) cb
      end
      subroutine gpu_sph_few_old(room,m,who,p,g,last,made)
      integer room,m,who(*),made
      real*8 p(4,*),g(14,*),last
      made=0
      m=0
      last=0.d0
      end
      subroutine gpu_sph_few_undo
      end

      subroutine gpu_sph_few_stats(s)
      integer*8 s(6)
      s=0
      end
      subroutine gpu_sph_direct_hyd(n,hx,hy,hz)
      integer n
      real*8 hx(*),hy(*),hz(*)
      end
      subroutine gpu_sph_int_vpred(np,kept,dt2,vpax,vpay,vpaz,
     $     vqax,vqay,vqaz,nit)
      integer np,kept,nit
      real*8 dt2,vpax(*),vpay(*),vpaz(*),vqax(*),vqay(*),vqaz(*)
      end

      subroutine gpu_sph_prec(iprec)
      integer iprec
      end

      subroutine gpu_sph_tree_grid(on)
      integer on
      end

      subroutine gpu_sph_hnewton(hnr,hdrift)
      real*8 hnr,hdrift
      end

      subroutine gpu_sph_steep(sk,sc,sf)
      real*8 sk,sc,sf
      end

      subroutine gpu_sph_int_drop
      return
      end

      subroutine gpu_sph_int_arm(armed,n,nlow,nup,dth,skin,skiplist,
     $     hfloor,nnopt,nselfg,ngrav,cn,dtforce,vxo,vyo,vzo,uo,vxdot,
     $     vydot,vzdot,udot,uijmax,divv,cb)
      integer armed,n,nlow,nup,skiplist,nnopt,nselfg,ngrav
      integer*8 cb
      real*8 dth,skin,hfloor,cn(*),dtforce
      real*8 vxo(*),vyo(*),vzo(*),uo(*),vxdot(*),vydot(*),vzdot(*)
      real*8 udot(*),uijmax(*),divv(*)
      return
      end

      subroutine gpu_sph_ndev(nd)
      integer nd
      nd=0
      return
      end
