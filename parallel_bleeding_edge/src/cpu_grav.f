      subroutine get_gravity_using_cpus
c     Gravitational acceleration and potential of every particle from every
c     other, on the CPUs: the particles in Morton order, tiles of 64, and
c     the Newtonian force for every pair of tiles that are farther apart
c     than the softening of any particle in them (module gravtiles, as in
c     the GPU library).  Each gravity process takes every ngravprocs-th row
c     of tile pairs; the partial sums are added over the processes by the
c     callers (mpi_reduce / allreduce), as before.
      use gravtiles
      include 'starsmasher.h'
      integer i,j,k,ta,tb,jj

      do i=1,ntot
         gx(i)=0.d0
         gy(i)=0.d0
         gz(i)=0.d0
         grpot(i)=0.d0
      enddo
      if(myrank.ge.ngravprocs) return

      call tiles_build(ntot,x,y,z,am,hp,u)
      do k=1,ntot
         gxs(k)=0.d0
         gys(k)=0.d0
         gzs(k)=0.d0
         gps(k)=0.d0
      enddo

      if(nselfgravity.eq.0)then
c     no self-gravity: each particle interacts with the last one (a point
c     particle) only, and that one with everything, as the old loop did
         if(u(ntot).ne.0.d0)then
            write(69,*)'last particle not a point particle?'
            stop
         endif
         jj=ipos(ntot)
         do i=ngrav_lower,ngrav_upper
            if(i.eq.ntot)then
               do j=1,ntot
                  call pair(jj,ipos(j),.true.,nkernel)
               enddo
            else
               call pair(ipos(i),jj,.true.,nkernel)
            endif
         enddo
      else
         call tile_rows(ngravprocs,myrank,nkernel)
      endif

      do k=1,ntot
         i=perm(k)
         gx(i)=gxs(k)
         gy(i)=gys(k)
         gz(i)=gzs(k)
         grpot(i)=gps(k)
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

      subroutine gpu_sph_nlocal(ngpuperrank,ngravprocs,nlocal)
      integer ngpuperrank,ngravprocs,nlocal
      nlocal=0
      return
      end

      subroutine gpu_sph_ndev(nd)
      integer nd
      nd=0
      return
      end
