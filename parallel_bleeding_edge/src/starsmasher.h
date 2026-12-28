      implicit none

      include 'starsmasher_limits.generated.h'
      integer n_lower,n_upper,myrank,nprocs
      integer qthreads,q,gflag,dynhco
      real*8 mbh,reat,starmass,starradius
      common/massblackhole/mbh,reat
      common/starsize/starmass,starradius
      common/nlimits/n_lower,n_upper,nprocs,myrank,qthreads,q
      common/flag/gflag
      common/dynhcoflag/dynhco
      real*8 hcomin,hcomax,hcopnorm
      common/dynhcolimits/hcomin,hcomax,hcopnorm
!     dynhco=2: unlimited softening solution h_dyn of each point particle (the
!     limited value is in hp), used by the correction term in balAV3
      real*8 hdynco(nmax)
      common/dynhcosol/hdynco
!     hcolim: dynhco=2 with at least one limit set (see init.f).  Otherwise a
!     point particle with dynamic softening uses h_dyn itself, as for dynhco=1
      logical hcolim
      common/dynhcolim/hcolim
!     nblock=1: block (power-of-2) timesteps, see blockstep.f90
      integer nblock,nbinmax,nblockfull,nblimit
      real*8 dtmaxblk,dtforce
      common/blockpars/dtmaxblk,dtforce,nblock,nbinmax,nblockfull,nblimit
!     twozone=1: equal-mass particles in the outer zone (initialize_parent.f),
!     beyond rtwozone if it is positive
      integer twozone
      real*8 rtwozone
      common/twozonecom/rtwozone,twozone
!     nstartramp=1: ramp up the shared timestep at the start (see tstep.f)
      integer nstartramp
      common/startramp/nstartramp
      real*8 dtpart(nmax)
      logical actblk(nmax),refblk(nmax)
      common/blockdt/dtpart,actblk,refblk
!     nblock=1: blksync is true after a substep that ends at a full
!     synchronization, when every particle is in step, and energy*.sph gets a
!     row then.  That happens whenever the longest step in use ends, which can
!     be many times per dtmaxblk.  blkfull is true only at the end of each
!     dtmaxblk, the only syncs at which checkpt writes, a jump is made and the
!     log summary is written: the stepper restarts its timeline at a checkpoint
!     or a jump, and these keep that timeline on the dtmaxblk grid.
!     blkrestart: set by jumpahead, which moves and renumbers the particles,
!     so that the block stepper starts afresh from the state jumpahead leaves,
!     as it does when a run is restarted from a dump
      logical blksync,blkfull,blkrestart
      common/blocksync/blksync,blkfull,blkrestart
!     nblock=1: this substep's active and refreshed particles (wall, the same
!     on every rank) dealt out round-robin, wmine being this rank's share.
!     blkdist is true while block steps use these lists instead of each
!     rank's own index range.
      integer nwall,nwmine,wall(nmax),wmine(nmax)
      logical mywork(nmax),blkdist
      common/blockwork/nwall,nwmine,wall,wmine,mywork,blkdist
      integer ngrav_lower,ngrav_upper,ngravprocs
      common/ngravlimits/ngrav_lower,ngrav_upper,ngravprocs
!     ngpuperrank (input): the gpus each gravity process uses (see init.f)
      integer ngpuperrank
      common/gpuperrankcom/ngpuperrank
!     ngravtree=1: gravity with a tree on the cpus (gravtree.f90) instead of the direct sum; ngravtree=2: the same tree with
!     the visit of it on the gpus (SPHgrav_lib2/grav_tree_gpu.cu).  treeacc is the opening angle theta, nleafgrav the most
!     particles in a leaf.  ngravoverlap=1 starts the work of the gpus before the smoothing lengths are solved (the far
!     field of the direct sum, or the visit of the tree); -1, the default, is replaced by 0 or 1 in gravquant (main.f)
      integer ngravtree,nleafgrav,ngravoverlap
      real*8 treeacc
      common/gravtreepars/treeacc,ngravtree,nleafgrav,ngravoverlap
!     ngravrebuild: the structure of the tree (ngravtree=1 or 2) is made every ngravrebuild steps, the steps in between use it with the positions of
!     now (gravtree.f90, make_tree_struct); 1 every step (the default: the option is off unless written, it is faster only with few cpu threads for each gpu);
!     -1 is replaced in gravquant (main.f)
      integer ngravrebuild
      common/gravrebuildpar/ngravrebuild
!     ngravorder: the order of the expansion of the far field in the gravity tree, 3 or 4 (gravtree.f90)
      integer ngravorder
      common/gravorderpar/ngravorder
!     ngravdevtree=1: with ngravtree=2 the tree too is made on the gpu, from the particles in the order of a curve that the SPH of the gpu holds
!     (gt_start in gravtree.f90); 0: the cpus make it.  With ngravrebuild=k the order is made every k steps (gt_order_say)
      integer ngravdevtree
      common/gravdevtreepar/ngravdevtree
!     ngravevery: the gravity is found in one step of every ngravevery and predicted in the others (gravrate.f90); 1 = every step
      integer ngravevery
      common/graveverypar/ngravevery
!     ngravbal=1: the net force and the net torque of the gravity, which are errors of the tree, are taken away from it (gravbal.f90); 0: they stay
      integer ngravbal
      common/gravbalpar/ngravbal
!     gravevtol: how large the error of the predicted gravity may become (gravrate.f90)
      real*8 gravevtol
      common/gravevtolpar/gravevtol
!     nvpred: how many of the last accelerations (1, 2 or 3) the velocities at the half step are predicted from (velpred.f90)
      integer nvpred
      common/velpredpar/nvpred
!     nfast=1: the settings for shorter runs in the place of the defaults (get_input in init.f)
      integer nfast
      common/fastpar/nfast
!     hnewton: the smoothing length is taken from a Newton step no longer than this fraction of it (0: only from one below the tolerance)
      real*8 hnewton
      common/hnewtonpar/hnewton
!     nheatbal=1: du/dt pays for the work of the forces with the velocity that the corrector makes, not with the predicted one (heatbal.f90)
      integer nheatbal
      common/heatbalpar/nheatbal
!     ntie>0: up to ntie light particles go with their neighbours where they ask for the shortest steps; tielight: what a light one is (tie.f90)
      integer ntie
      real*8 tielight
      common/tiepar/tielight,ntie
!     nfew: how many particles, those with the shortest limits, make short steps of their own (below 0: one in so many; 0: none); fewratio: how much longer the step of the others may be (fewstep.f90)
      integer nfew
      real*8 fewratio
      common/fewpar/fewratio,nfew
!     cnsteep: a particle swings in its own density by at most this many radians in a step (steepfac of balAV3.f; 0: off)
      real*8 cnsteep
      common/cnsteeppar/cnsteep
!     ngravtree=-1: chosen by gravtree_auto (init.f) when the number of particles is known: ngravtreeauto=-1 takes the limits measured
!     (auto_limits), 0 or more is the number of particles from which the tree walked on the gpus is taken; ngravgpuok: 0 no gpu,
!     1 a gpu that can walk the tree, 2 a gpu that cannot.  ngpuclass (input): the class of the GPU for the limits of the automatic
!     SPH with the direct sum on one GPU (auto_limits, init.f): -1 from the multiprocessors of the GPU (get_gpu_sm_count), 1 mid, 2 strong
      integer ngravtreeauto,ngravgpuok,ngpuclass
      common/gravautopars/ngravtreeauto,ngravgpuok,ngpuclass
      real*8 vxdotsm(nmax),vydotsm(nmax),vzdotsm(nmax)
      integer n,nnopt,ntot,nout,nit,nitpot,ngr,nrelax,nav,nintvar
      common/mine/vxdotsm,vydotsm,vzdotsm
      real*8 pi,alpha,beta
      real*8 trelax,sep0,t,tf,dtout,dt,dth,hco,mco,hfloor,tscanon,sepfinal
!     The kernel tables are sampled uniformly in u^2=(r/h)^2 from 0 to 4 and
!     read with linear interpolation, which reads entry itab+1.  At u^2=4 that
!     is one past the table, so every table has a guard entry ntab+1 that
!     repeats entry ntab (see tabulinit).
      real*8 dgdhtab(ntab+1), dgtab(ntab+1), gtab(ntab+1)
      real*8 wtab(ntab+1),dwtab(ntab+1),ctab,dwdhtab(ntab+1),dphidhtab(ntab+1)
      real*8 x(nmax),y(nmax),z(nmax),vx(nmax),vy(nmax),vz(nmax)  
      real*8 am(nmax),hp(nmax),u(nmax),rho(nmax),por2(nmax)
      real*8 grpot(nmax),meanmolecular(nmax),bb(nmax),aa(nmax),dd(nmax)
      real*8 zeta(nmax),bonet_omega(nmax), bonet_0mega(nmax) 
      real*8 bonet_psi(nmax), bonet_wn(nmax), max_vsig(nmax)
      real*8 vxdot(nmax),vydot(nmax),vzdot(nmax),udot(nmax)
      real*8 gx(nmax),gy(nmax),gz(nmax),tthermal(nmax),ueq(nmax)
      integer nn(nmax),list(nnmax*nmax),first(nmax), ngb_j(nmax)
      real*8 rp,vinf2,equalmass,treloff,tresplintmuoff,impactparameter
      real*8 time0,time1,time2,time3,seconds
      parameter (pi=3.1415926535897932384626d0)
      real*8 arad,boltz,erg,cm,gram,sec,kelvin,qconst
      real*8 crad2,sigma,crad,planck
      parameter(gram=1.d0,sec=1.d0,cm=1.d0,kelvin=1.d0)
      parameter(erg=gram*cm**2/sec**2)
      parameter(boltz=1.380658d-16*erg/kelvin)
      parameter(crad=2.997924580d+10*cm/sec)
      parameter(planck=6.6260755d-27*gram*cm**2/sec)
      parameter(crad2=crad**2)
      parameter(sigma=pi**2*boltz*(boltz*2d0*pi/planck)**3/60d0/crad2)
      parameter(arad=4.0d0*sigma/crad,qconst=1.5d0*boltz/arad)
      real*8 munit,runit,punit,gravconst,redge
      common/units/munit,runit,punit,gravconst
      integer navsw,nriemann
      common/artvis/ alpha,beta,nav,navsw,nriemann
      integer computeexclusivemode,ppn,ngravhilo
      common/grav/ ngr,computeexclusivemode,ngravhilo
      real*8 omega2,omega_spin
      common/relaxp/ trelax,equalmass,treloff,tresplintmuoff,omega2,omega_spin,nrelax,nitpot,stellarevolutioncodetype
      common/intpar/ dt,n,nnopt,hco,mco,hfloor,dth,ntot
      common/out/ t,tf,dtout,nout,nit     
      common/wtabul/dgdhtab,dgtab,gtab,wtab,dwtab,ctab,dwdhtab,dphidhtab
      common/part/ x,y,z,vx,vy,vz,am,hp,u,rho,por2,grpot,zeta,bonet_omega,bonet_0mega, bonet_psi, bonet_wn, max_vsig
      common/dyn/ vxdot,vydot,vzdot,udot,gx,gy,gz,tthermal,ueq
      integer kdm
      common/neigh/ nn,list,first, ngb_j
      common/radpress/ meanmolecular,redge
      real*8 cn1,cn2,cn3,cn4,cn5,cn6,cn7
      real*8 e0, semimajoraxis
      integer neos,nusegpus,nselfgravity,ncooling,nkernel
      real*8 gam,teq,tjumpahead,rjump,rjumpfactor,rjumppercent
      real*8 reentryfactor
      character*255 startfile1,startfile2,eosfile,opacityfile,profilefile
      character*255 startfile3,binaryfile,triplefile,bpbhfile
      character*255 imagefile,advectedfile
      logical throwaway
!     internal_energy_fraction weights the specific internal energy in the
!     binding test compbest3 uses to sort particles into components: a particle
!     counts as bound to a component when v^2/2 + internal_energy_fraction*u -
!     M/d is negative.  0 leaves the internal energy out altogether, 1 counts
!     all of it.  See Nandez, Ivanova & Lombardi (2014, ApJ 786, 39), Sec. 3.2.
      real*8 internal_energy_fraction
      common/boundcriterion/ internal_energy_fraction
!     hgroup (input): particles per group of the neighbour search of the smoothing-length solve (hgroup.f90); 0: one search for each particle
      integer hgroup
      common/hgrouppars/ hgroup
!     ngpusph (input): the SPH work done on the GPUs, a bit mask: 1 the smoothing lengths, densities and lists, 2 (with 1) the pair
!     sums of the forces, 4 (with 1 and 2) the Verlet lists (gpusph.f90, SPHgrav_lib2/sph_gpu.cu); ngpusphcheck: do it on the CPUs too and compare (a diagnostic;
!     bit 1 stops at the first difference, bit 2 writes the differences of the forces to log0.sph)
      integer ngpusph,ngpusphcheck
      common/gpusphpars/ ngpusph,ngpusphcheck
!     ngpusphskin (input): the margin of the Verlet lists of bit 4 of ngpusph, as a fraction of the search radius
      real*8 ngpusphskin
      common/gpusphpars2/ ngpusphskin
!     ngpusphprec (input): 1 makes the terms of the pairs of the forces on the GPU in single precision (never the default)
      integer ngpusphprec
      common/gpusphpars3/ ngpusphprec
      integer stellarevolutioncodetype	
      common/inputfilenames/startfile1,startfile2,eosfile,opacityfile,profilefile
      common/inputfilenames2/startfile3,binaryfile,triplefile,bpbhfile,imagefile,advectedfile
      common/courantnumbers/ cn1,cn2,cn3,cn4,cn5,cn6,cn7
      common/integration/nintvar,neos,nusegpus,nselfgravity,ncooling,nkernel
!     nintvar=12 integrates the entropic variable a while the drag is on and
!     then hands over to the specific internal energy u; nintvar=32 does the
!     same with the buoyancy ln A described below.  tswitchtou is when
!     that happens; a negative value means "follow treloff", resolved at use
!     rather than at read, because trelax=0 lets relax.f change treloff later.
!     iswitchtou is 1 while a switch is still pending.  gam1maxdev records the
!     largest |Gamma_1-gam|/gam seen while integrating a, i.e. how far the
!     fixed-gam entropic variable has strayed from the real gas.
      real*8 tswitchtou,gam1maxdev
      integer iswitchtou
      common/nintvarswitch/ tswitchtou,gam1maxdev,iswitchtou
!     nintvar=3 integrates the buoyancy of Gaburov, Lombardi & Portegies Zwart
!     (2008, MNRAS 383, L5), stored as ln A.  For a monatomic ideal gas plus
!     radiation that is the true specific entropy up to a factor and a
!     composition constant, s-s0=(3k/2mu)lnA, so it is exactly conserved in an
!     adiabatic flow whatever Gamma_1 does.  It needs neos=1.  nintvar=32 is
!     the corresponding handover, ln A while the drag is on and then u --
!     digits in order, as for 12.
!     tempcache holds the temperature found in pressure.  It is valid only for
!     n_lower:n_upper on each rank, which is the range balAV3 needs it over,
!     and doubles as the starting point for the next inversion.
      real*8 tempcache(nmax)
      common/tempcachecom/tempcache
!     neos=1 and nintvar not 3: pressure_one keeps the temperature it finds (in tempcache) together with the u, rho and mean molecular
!     weight it found it from (tmemo_u, tmemo_rho, tmemo_mu), and enout, which would invert the equation of state again with the same
!     u and rho (it runs before u is advanced), takes the temperature from there when they are the same.  tmemo_nv is the nintvar
!     of the stored values (-1: none are valid, set by pressure_memo_set before the particles are done).
      integer tmemo_nv
      real*8 tmemo_u(nmax),tmemo_rho(nmax),tmemo_mu(nmax)
      common/tempmemocom/tmemo_u,tmemo_rho,tmemo_mu,tmemo_nv
!     tmemo_all: every temperature in tempcache is that of the u, rho and mean molecular weight of now, whatever tmemo_u.. hold (the
!     GPU made them, gpusph_eosget): from the pressure of a step of advance to the enout of that step
      logical tmemo_all
      common/tempmemocom2/tmemo_all
      parameter(kdm=5000)
      integer ntypes,cc(nmax)
      parameter(ntypes=32)
      common/softening/cc
      integer n1
      common/binaryp/ sep0,rp, tscanon,sepfinal,n1,throwaway
      logical gonedynamic
      real*8 omeg
      common/rotating/omeg,gonedynamic
!     a checkpoint (restartrad.sph) is written every nitch iterations (checkpt in output.f)
      integer nitch
      parameter(nitch=1000)
      integer nprocsmax
      parameter(nprocsmax=128)
      integer displs(nprocsmax),recvcounts(nprocsmax)
      common/displacements/displs,recvcounts,ppn
      integer ngravprocsmax
      parameter(ngravprocsmax=32)
      integer gravdispls(ngravprocsmax),gravrecvcounts(ngravprocsmax)
      common/gravdisplacements/gravdispls,gravrecvcounts
      common/adiabaticindex/ gam
      integer maxnumx
      parameter(maxnumx=16)

!     Drag schedule derived from the model itself; see relax.f.  Set once, on the
!     first call to relax, when trelax=0 in sph.input asks for it.
!     Comments here must use "!" and not "c": this header is included by
!     advance.f90, which is free form, where a "c" in column 1 is a syntax error.
      real*8 trelax0auto,tdynauto
      common/trelaxautocom/trelax0auto,tdynauto

!     Periodic box.  boxx>0 makes x periodic with period boxx, the box
!     running from -boxx/2 to boxx/2, and likewise boxy and boxz; 0 leaves
!     that direction open.  Pair separations then use the nearest periodic
!     image (pbcwrap), which needs every 2h to be under half of each period.
      real*8 boxx,boxy,boxz
      logical periodic
      common/pbcbox/boxx,boxy,boxz,periodic

!     nhdf5: format of the snapshots.  0 writes out*.sph only, 1 writes
!     out*.h5 (HDF5, see hdf5_dump.c) as well, 2 writes out*.h5 only.  1 and 2
!     need a build made with make HDF5=1.  restartrad.sph is always native.
      integer nhdf5
      common/hdf5opt/nhdf5
