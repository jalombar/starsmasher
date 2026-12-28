!***********************************************************************
!     Gravity with a tree on the cpus (ngravtree=1), after the tree code of
!     Phantom (Price et al. 2018, PASA 35, e031, src/main/kdtree.F90, GPLv3
!     like StarSmasher).
!
!     The particles are put in a binary k-d tree, divided at the middle of the
!     longest side of the box (treebuild.f90, the same builder as the one of
!     the neighbour search), with leaves of at most nleafgrav particles.
!     Each node holds its mass, centre of mass, the second moments of its mass
!     about the centre of mass (the quadrupole), the radius of the smallest
!     sphere about the centre of mass that holds all its particles (size) and
!     the largest softening radius 2h of its particles (hmax).
!
!     The force is found one leaf at a time, as in the "classic" walk of
!     Phantom.  The tree is walked from the root for the leaf L.  A node S is
!     well separated from L if
!        theta^2 r^2 > (size_L + size_S)^2   and   r > size_L + size_S + max(hmax_L, hmax_S)
!     with r the distance between their centres of mass: then no particle of
!     L is inside the softening of a particle of S (or the other way round), the
!     force between them is Newtonian, and the quadrupole expansion of S is
!     added to the Taylor series of the force about the centre of mass of L
!     (m2l_loop).  Otherwise, a leaf S is added
!     to the list of the particles that interact directly with those of L, and
!     for any other node the two children are visited, the left one first.  The
!     force on each particle of L is the Taylor series at its position plus
!     the direct sum over the list with the pair formula of get_gravity_using_cpus
!     (gravpair.f90), in double precision.
!
!     Nothing depends on the number of threads: the tree is the same (see
!     treebuild.f90), the moments of a node come from its children in a fixed
!     order, and a leaf is done by one thread, in an order of the nodes and of the
!     sums that is fixed by the tree.  With theta=0 no node is well separated
!     and the result is the direct sum.
!
!     Point particles (u=0: a black hole, a compact object, the core of a giant), when there are not more than maxpt of them: the force on
!     them and their potential are a direct sum over all the particles (point_sum), whatever theta is.  The mass of a point particle can be
!     1.d6 times that of the gas, and multiplies the error of its potential in the total energy: with the tree the energy of a star that
!     passes a black hole of 1.d6 solar masses moved by 2.6 times the energy of the star, while the orbits were right.
!
!     ngravtree=2 (gt_gpu = .true.): the tree, its moments and the list of the
!     leaves are made here, on the cpus, as above, but the visit is done by the
!     gpus (SPHgrav_lib2/grav_tree_gpu.cu, which has the same physics: the same
!     criterion, the same Taylor series, the same pair formula).  gpu_visit puts
!     the particles and the nodes in the host buffers of the library (the nodes
!     are numbered again without the holes between the subtrees), lists the
!     leaves that have a particle to do, and calls the library.
!
!     ngravrebuild>1: the structure of the tree (the order of the particles and the nodes) is made in one step of every ngravrebuild, and the steps
!     in between use it with the positions of their own time (make_tree_struct).  The moments, sizes and largest 2h of the nodes are made again in every
!     step, so the nodes only get less compact: the criterion above uses the size of a node as it is, never the one it had when it was made.  A run
!     that goes on and one that starts from its checkpoint make the structure at the same step (gt_step_begin_m), and the result does
!     not depend on the number of threads, the gpus or ngravoverlap.
!***********************************************************************
module gravtree
!$ use omp_lib
  use iso_c_binding
  use treebuild
  use gravpair
  implicit none
  private
  public :: gt_forces, gt_gpu, gt_start, gt_finish, gt_pend, gt_early, gt_int_mark_m, gt_int_ok_m, gt_int_early_ok_m
  public :: gpu_visit_end, gpu_visit_take
  public :: gt_step_begin_m, gt_step_end_m, gt_dumped_m, gt_dumped_take_m, gt_report_m, gt_o4
  public :: gt_devtree, gt_ndt
  integer, parameter :: dp = kind(1.d0)
  integer, parameter :: lenf = 20
  ! and for the expansion of order 4 (ngravorder=4)
  integer, parameter :: lenf4 = 25
  ! node data: 1:3 centre of mass, 4 size, 5 hmax, 6 mass, 7:12 second moments (xx,xy,xz,yy,yz,zz)
  integer, parameter :: nfd = 12
  integer, parameter :: stackmax = 1024
  ! ngravorder=4: the particles of a leaf that has more near leaves than this are divided in groups (walk_leaf, and tree_loop
  ! of SPHgrav_lib2/grav_tree_gpu.cu); 0: none is divided (gt_order)
  integer, public :: maxnear4 = 0
  ! leaves handed to a thread at a time
  integer, parameter :: leafchunk = 4
  ! the point particles whose force is a direct sum: at most maxpt, pt_n of them in this tree (0 if there are more), at the places pt_i of
  ! the order of the tree
  integer, parameter :: maxpt = 64
  integer, save :: pt_n = 0, pt_i(maxpt)
  ! ngravtree=2: the visit of the tree on the gpus (set by the caller before gt_forces)
  logical, save :: gt_gpu = .false.
  ! ngravoverlap=1 with ngravtree=2: gt_start has made the tree and queued the visit on the gpus, and gt_finish has not
  ! collected it yet
  logical, save :: gt_pend = .false.
  ! gt_early has made the structure of the tree (its nodes and the order of the particles), which depends on the positions only, and the
  ! next gt_start uses it instead of making it again; st_early_n is the number of particles it was made for
  logical, save :: st_early = .false.
  integer, save :: st_early_n = 0
  ! the same, of the nodes and the order only (gt_early with half): gt_start makes the rest
  logical, save :: st_half = .false.
  integer, save :: st_half_n = 0
  ! and with some of the subtrees left to gt_start too: the gpus had finished the smoothing lengths before the cpus the structure
  logical, save :: st_part = .false.
  ! the number of particles of which gind holds a permutation (the order of the last tree, that the next construction starts from); 0: none
  integer, save :: gind_n = 0
  ! the host buffers of the visit that gpu_visit_pack filled, for visit_hfill: the second part of the particles (pb(4,:): 2h, negative for a
  ! point particle) and the nodes (nf(8,:): the largest 2h of the node)
  real(c_float), pointer, contiguous, save :: vp_pb(:,:) => null(), vp_nf(:,:) => null()
  ! and where those two values go when the rest of the buffers is on its way to the gpu already (gpu_tree_send): not in the buffers, which are being
  ! copied, but in arrays of their own
  real(c_float), pointer, contiguous, save :: vp_ph(:) => null(), vp_nh(:) => null()
  integer, save :: ps_n = 0, ps_ilow = 0, ps_ihigh = 0, ps_nwork = 0, ps_nnode = 0
  integer(c_signed_char), pointer, contiguous, save :: ps_needf(:) => null()
  real(c_double), pointer, contiguous, save :: ps_out(:,:) => null()

  ! ngravrebuild>1: the structure of the tree (its nodes and gind) is made every ngravrebuild steps and the steps in between use it with the positions of
  ! now.  gt_in_step: advance is making the forces of a step (gt_step_begin ... gt_step_end); gt_rebuild_now: this step makes the structure; gt_age: the
  ! steps since it was made; gt_valid: the structure of gtw and gind was made inside a step (for gt_n particles and leaves of gt_nleaf) and nothing has
  ! been written since; gt_dumped: the checkpoint was written (rank 0) since the last step
  logical, save :: gt_in_step = .false., gt_rebuild_now = .true., gt_valid = .false., gt_dumped = .false.
  integer, save :: gt_age = 0, gt_n = 0, gt_nleaf = 0, gt_rebuild = 1
  integer, save :: gt_nbuilt = 0, gt_nreused = 0

  type(tbwork), save, target :: gtw
  integer :: nsave = 0
  ! The particles of the visit made on the device.  When the gravity is started from the forces (gt_early with half), the device holds the positions, the masses and
  ! the smoothing lengths of the particles: it needs from here only their order in the tree, the nodes and the leaves, and it makes itself the buffers of the
  ! particles and the largest 2h of the nodes (k_tree_fill in sph_gpu.cu, k_tree_up in grav_tree_gpu.cu; the same bits).  st_dev: the tree that is being made is for such a visit: the moments
  ! of the nodes of a subtree are made by the thread that made the subtree, at once (sub_fill), and nothing is made of what the device makes.  am_p:
  ! the masses, during the calls that make the tree.  hg: the order of the tree in the memory from which it is sent (gpu_tree_order_buf), hg_ok: it is the one of the structure
  ! that stands.  nzero: particles with u=0 (point particles: their force is not only the visit's, st_dev is not used).  ps_all: the last visit was for all the particles
  logical, save :: st_dev = .false., hg_ok = .false., ps_all = .false.
  real(dp), pointer, save :: am_p(:) => null(), u_p(:) => null()
  integer(c_int), pointer, contiguous, save :: hg(:) => null()
  integer, save :: nzero = 0
  ! the visits whose particles the device made, for the report at the end of a run
  integer, save :: gt_ndev = 0
  ! The tree made on the device (ngravdevtree=1, gt_devtree): its nodes are the cells of the curve in whose order the SPH library holds the particles (k_dt_build in grav_tree_gpu.cu),
  ! and nothing of it is made here.  It is for the steps of advance (gt_in_step) in which that library holds all the particles with the positions of now: always, or never, in a run with
  ! ngpusph, one rank, one device and shared steps, so that a run that goes on and one that is started again from its file have the same trees.  dt_pts: the point particles have been
  ! looked for already in this step (pt_i then holds their numbers, not their places); dt_last: the last visit was of such a tree; gt_ndt: how many there were.  ngravrebuild>1 holds the
  ! order of the curve, and so the structure of this tree, for some steps: see gt_order_say
  logical, save :: gt_devtree = .false., dt_pts = .false., dt_last = .false.
  integer, save :: gt_ndt = 0
  integer, allocatable, save :: wl(:), wcnt(:), sat(:)
  real(dp), allocatable, save :: gxyz(:,:), gpos(:,:)
  integer, allocatable, save :: gind(:)
  ! the place of each particle in tree order (ginv(gind(i)) = i): made with the structure of the tree when the visit is on the gpus (ginv_want), which is the only
  ! one that reads it; ginv_ok says that it is the one of the tree that stands
  integer, allocatable, save :: ginv(:)
  logical, save :: ginv_want = .false., ginv_ok = .false.
  ! gt_noinv: the gravity of the visit goes to the arrays of the cpus by itself (Direct in sph_gpu.cu), ginv was not made
  logical, save :: gt_noinv = .false.
  ! the integration on the device (gpusph.f90, gi_*) needs the particle at each place of the tree (gind) to add the gravity to the accelerations: gt_ginv_send makes the structure of the
  ! tree give the address of gind to the library (gpu_sph_int_gind); gt_visits counts the visits queued on the gpus, gt_visits_mark is the count at the start of the step
  logical, save :: gt_ginv_send = .false.
  integer, save :: gt_visits = 0, gt_visits_mark = 0
  ! the particles in tree order
  real(dp), allocatable, save :: xt(:), yt(:), zt(:), mt(:), ht(:), h2t(:), ft(:)
  real(dp), allocatable, save :: nd(:,:)
  ! ngravorder=4 (gt_o4): the third moments of the nodes about their centre of mass, xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz, and their buffer for the gpus
  logical, save :: gt_o4 = .false.
  real(dp), allocatable, save :: no3(:,:)
  real(c_float), pointer, contiguous, save :: po4(:,:) => null()
  integer, allocatable, save :: leaves(:), leafcnt(:), leafoff(:)

  ! the lists of a thread: mb nodes (dx dy dz q0 and the second moments), nb sources that are Newtonian for the whole leaf
  ! (x y z m), cb the other sources (x y z m 2h (2h)^2 flag r^2), sb the pairs inside a softening of one particle
  type walkbuf
     integer :: capm = 0, capn = 0, capc = 0
     real(dp), allocatable :: mb(:,:), nb(:,:), cb(:,:), sb(:,:)
     integer, allocatable :: ci(:), si(:)
     integer, allocatable :: stack(:)
  end type walkbuf
  type(walkbuf), allocatable, save :: wb(:)

  ! the library of the gpus (SPHgrav_lib2/grav_tree_gpu.cu; stubs in cpu_grav.f)
  interface
     subroutine gpu_tree_reserve(n, nnode, pa, pb, pneed, pnf, pni, pwork, pout) bind(C, name='gpu_tree_reserve_')
       import :: c_int, c_ptr
       integer(c_int), intent(in) :: n, nnode
       type(c_ptr), intent(out) :: pa, pb, pneed, pnf, pni, pwork, pout
     end subroutine gpu_tree_reserve
     subroutine gpu_tree_order4(nnode, maxnear, pno) bind(C, name='gpu_tree_order4_')
       import :: c_int, c_ptr
       integer(c_int), intent(in) :: nnode, maxnear
       type(c_ptr), intent(out) :: pno
     end subroutine gpu_tree_order4
     subroutine gpu_tree_send(n, nnode, nwork, ph, nh) bind(C, name='gpu_tree_send_')
       import :: c_int, c_ptr
       integer(c_int), intent(in) :: n, nnode, nwork
       type(c_ptr), intent(out) :: ph, nh
     end subroutine gpu_tree_send
     subroutine gpu_tree_launch(n, nnode, nwork, nkernel, theta2) bind(C, name='gpu_tree_launch_')
       import :: c_int, c_double
       integer(c_int), intent(in) :: n, nnode, nwork, nkernel
       real(c_double), intent(in) :: theta2
     end subroutine gpu_tree_launch
     subroutine gpu_tree_points(np, ip) bind(C, name='gpu_tree_points_')
       import :: c_int
       integer(c_int), intent(in) :: np, ip(*)
     end subroutine gpu_tree_points
     subroutine gpu_tree_order_buf(n, pg) bind(C, name='gpu_tree_order_buf_')
       import
       integer(c_int), intent(in) :: n
       type(c_ptr), intent(out) :: pg
     end subroutine gpu_tree_order_buf
     subroutine gpu_tree_send_order(n) bind(C, name='gpu_tree_send_order_')
       import
       integer(c_int), intent(in) :: n
     end subroutine gpu_tree_send_order
     subroutine gpu_tree_src(org) bind(C, name='gpu_tree_src_')
       import
       real(c_double), intent(in) :: org(3)
     end subroutine gpu_tree_src
     subroutine gpu_sph_tree_src(n, ok) bind(C, name='gpu_sph_tree_src_')
       import
       integer(c_int), intent(in) :: n
       integer(c_int), intent(out) :: ok
     end subroutine gpu_sph_tree_src
     subroutine gpu_sph_tree_held(n, ok) bind(C, name='gpu_sph_tree_held_')
       import :: c_int
       integer(c_int), intent(in) :: n
       integer(c_int), intent(out) :: ok
     end subroutine gpu_sph_tree_held
     subroutine gpu_sph_stayed(same) bind(C, name='gpu_sph_stayed_')
       import :: c_int
       integer(c_int), intent(out) :: same
     end subroutine gpu_sph_stayed
     subroutine gpu_tree_make(n, nkernel, theta2, lim, order, maxnear, np, ip, hp) bind(C, name='gpu_tree_make_')
       import :: c_int, c_double
       integer(c_int), intent(in) :: n, nkernel, lim(3), order, maxnear, np, ip(*)
       real(c_double), intent(in) :: theta2, hp(*)
     end subroutine gpu_tree_make
     subroutine gpu_tree_bring_order(n, pg) bind(C, name='gpu_tree_bring_order_')
       import :: c_int, c_ptr
       integer(c_int), intent(in) :: n
       type(c_ptr), intent(out) :: pg
     end subroutine gpu_tree_bring_order
     subroutine gpu_tree_wait(ierr) bind(C, name='gpu_tree_wait_')
       import :: c_int
       integer(c_int), intent(out) :: ierr
     end subroutine gpu_tree_wait
     subroutine gpu_tree_bring() bind(C, name='gpu_tree_bring_')
     end subroutine gpu_tree_bring
     subroutine gpu_sph_bring() bind(C, name='gpu_sph_bring_')
     end subroutine gpu_sph_bring
     subroutine gpu_sph_direct_now(yes) bind(C, name='gpu_sph_direct_now_')
       import :: c_int
       integer(c_int), intent(out) :: yes
     end subroutine gpu_sph_direct_now
     subroutine gpu_sph_solved(yes) bind(C, name='gpu_sph_solved_')
       import :: c_int
       integer(c_int), intent(out) :: yes
     end subroutine gpu_sph_solved
     subroutine gpu_sph_int_gind(g, n) bind(C, name='gpu_sph_int_gind_')
       import :: c_int
       integer(c_int), intent(in) :: g(*)
       integer(c_int), intent(in) :: n
     end subroutine gpu_sph_int_gind
  end interface
  ! work arrays of gpu_visit: the first particle of the leaf that starts at a place (the number of the node plus 1), the
  ! subtrees' offsets
  ! in the numbering without holes, the leaves of each block of places
  integer, allocatable, save :: lmark(:), soff(:), bcnt(:), boff(:)

contains

!     The tree of the n particles, its moments, and the particles in tree order (xt.. ft).  It is made in two parts: the structure
!     (the nodes and the order of the particles, from the positions only) and what the masses, the smoothing lengths and u add to it
!     (their values in tree order and the moments of the nodes).
  subroutine make_tree(n, x, y, z, am, hp, u, nleaf)
    integer, intent(in) :: n, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n), am(n), hp(n), u(n)
    st_early = .false.
    st_half = .false.
    st_dev = .false.
    call make_tree_struct(n, x, y, z, nleaf, .false.)
    call make_tree_fill(n, am, hp, u)
  end subroutine make_tree

!     The structure of the tree of the n particles: nodes, the order of the particles (gind) and their positions in that order.
!
!     ngravrebuild>1: in the steps between two constructions (see gt_step_begin_m) the structure of the last one is kept, and only the positions
!     in tree order are read again, xt(i) = x(gind(i)) (the same doubles that the construction copies into gpos).  Everything else that the
!     force reads is made again from the positions, masses and smoothing lengths of this step (the moments of the nodes, their sizes and
!     the largest 2h in node_moments and visit_hfill, the buffers of the visit in gpu_visit_pack), so the nodes only get less compact, they are
!     never wrong: gind is a permutation of 1..n whatever the particles do, a node is a set of consecutive places of it, and its size is the radius
!     of a sphere about its centre of mass that holds all its particles of now.  What the construction alone made and the force does not read
!     (the boxes and cut dimensions of gtw) goes stale.  With ngravrebuild=1 the branch is never taken and the code is the one without the option.
!
!     mayhalt: the construction may stop when the gpus have solved the smoothing lengths (st_part), and struct_rest makes what is left.
  subroutine make_tree_struct(n, x, y, z, nleaf, mayhalt)
    integer, intent(in) :: n, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n)
    logical, intent(in) :: mayhalt
    integer :: i, j
    logical :: reuse, hint
    st_part = .false.
    reuse = gt_in_step .and. .not. gt_rebuild_now .and. gt_valid .and. n == gt_n .and. nleaf == gt_nleaf
    if (reuse .and. st_dev) then
       gt_nreused = gt_nreused + 1
       nzero = count_zero(n)
       call subs_fill(n, x, y, z)
       if (gt_ginv_send) call gpu_sph_int_gind(gind, int(n, c_int))
       return
    end if
    if (reuse) then
       gt_nreused = gt_nreused + 1
!$omp parallel do simd schedule(static) private(j)
       do i = 1, n
          j = gind(i)
          xt(i) = x(j)
          yt(i) = y(j)
          zt(i) = z(j)
       end do
       ! gind has not changed: ginv is the one of the structure; the library of the integration on the device forgets the address of gind at the end of every step
       if (ginv_want) then
          if (.not. ginv_ok) then
!$omp parallel do schedule(static)
             do i = 1, n
                ginv(gind(i)) = i
             end do
             ginv_ok = .true.
          end if
          if (gt_ginv_send) call gpu_sph_int_gind(gind, int(n, c_int))
       end if
       return
    end if
    if (gt_in_step .and. .not. gt_rebuild_now) gt_age = 0
    call reserve(n, nleaf)
    hint = gind_n == n
    ! (with the order of the last tree the points are taken from x, y and z: writing gxyz, which the threads had read in another order, was a fifth of the construction)
    if (.not. tb_noxyz(n, hint)) then
!$omp parallel do simd schedule(static)
       do i = 1, n
          gxyz(1,i) = x(i)
          gxyz(2,i) = y(i)
          gxyz(3,i) = z(i)
       end do
    end if
    gind_n = 0
    hg_ok = .false.
    if (mayhalt) then
       gt_valid = .false.
       if (st_dev) then
          nzero = count_zero(n)
          call tb_build(gtw, n, gxyz, gind, gpos, nleaf, 2, h_solved, hint, sub_fill, x, y, z)
       else
          call tb_build(gtw, n, gxyz, gind, gpos, nleaf, 2, h_solved, hint, x=x, y=y, z=z)
       end if
       st_part = tb_left(gtw)
       if (st_part) return
    else
       call tb_build(gtw, n, gxyz, gind, gpos, nleaf, 2, hint=hint, x=x, y=y, z=z)
    end if
    call struct_end(n, nleaf)
  end subroutine make_tree_struct

!     true when the gpus have solved the smoothing lengths and the results have arrived
  logical function h_solved()
    integer(c_int) :: yes
    call gpu_sph_solved(yes)
    h_solved = yes /= 0
  end function h_solved

!     the subtrees that make_tree_struct left, and the end of it
  subroutine struct_rest(n, x, y, z, nleaf)
    integer, intent(in) :: n, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n)
    st_part = .false.
    if (st_dev) then
       call tb_rest(gtw, n, gxyz, gind, gpos, nleaf, 2, sub_fill, x, y, z)
    else
       call tb_rest(gtw, n, gxyz, gind, gpos, nleaf, 2, x=x, y=y, z=z)
    end if
    call struct_end(n, nleaf)
  end subroutine struct_rest

!     the particles with u=0
  integer function count_zero(n)
    integer, intent(in) :: n
    integer :: i, c
    c = 0
!$omp parallel do simd schedule(static) reduction(+:c)
    do i = 1, n
       c = c + merge(1, 0, u_p(i) == 0.d0)
    end do
    count_zero = c
  end function count_zero

!     st_dev: what is made of subtree j when its points are in their places (tb_build, after): the points in the order of the tree, and the moments of its nodes
  subroutine sub_fill(w, j, ind, pos)
    type(tbwork), intent(in), target :: w
    integer, intent(in) :: j, ind(*)
    real(dp), intent(in) :: pos(3,*)
    integer :: i, a, b
    if (j == 0) then
       call nodes_room(w%nidmax)
       return
    end if
    a = w%nl(w%sub_id(j))
    b = w%nu(w%sub_id(j))
    do i = a, b
       xt(i) = pos(1,i)
       yt(i) = pos(2,i)
       zt(i) = pos(3,i)
    end do
    do i = a, b
       hg(i) = ind(i)
       mt(i) = am_p(ind(i))
    end do
    call sub_moments(j)
  end subroutine sub_fill

!     the same for all the subtrees of a structure that is used again
  subroutine subs_fill(n, x, y, z)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), y(n), z(n)
    integer :: i, j, k
!$omp parallel do schedule(dynamic,1) private(i, k)
    do j = 1, gtw%nsub
       do i = gtw%nl(gtw%sub_id(j)), gtw%nu(gtw%sub_id(j))
          k = gind(i)
          xt(i) = x(k)
          yt(i) = y(k)
          zt(i) = z(k)
          mt(i) = am_p(k)
          if (.not. hg_ok) hg(i) = k
       end do
       call sub_moments(j)
    end do
    hg_ok = .true.
    call gpu_tree_send_order(int(n, c_int))
  end subroutine subs_fill

!     room for the moments of the nodes 1..nid (nothing is kept)
  subroutine nodes_room(nid)
    integer, intent(in) :: nid
    if (size(nd,2) < nid) then
       deallocate (nd)
       allocate (nd(nfd,nid))
    end if
    if (gt_o4) then
       if (.not. allocated(no3)) allocate (no3(10,size(nd,2)))
       if (size(no3,2) < size(nd,2)) then
          deallocate (no3)
          allocate (no3(10,size(nd,2)))
       end if
    end if
  end subroutine nodes_room

!     what follows the construction: the positions in tree order and the places of the particles
  subroutine struct_end(n, nleaf)
    integer, intent(in) :: n, nleaf
    ginv_ok = .false.
    if (st_dev) then
       hg_ok = .true.
       call gpu_tree_send_order(int(n, c_int))
    else
       ! (the builder may have needed more node numbers than the estimate of reserve)
       call nodes_room(gtw%nidmax)
       call struct_points(n)
       if (ginv_want) call make_ginv(n)
    end if
    ! the integration on the device adds the gravity to the accelerations itself and needs the order of the particles in the tree: it keeps the address of gind
    if (ginv_want .and. gt_ginv_send) call gpu_sph_int_gind(gind, int(n, c_int))
    gt_valid = gt_in_step
    gt_n = n
    gt_nleaf = nleaf
    gt_nbuilt = gt_nbuilt + 1
    gind_n = n
  end subroutine struct_end

!     the positions in tree order
  subroutine struct_points(n)
    integer, intent(in) :: n
    integer :: i
!$omp parallel do simd schedule(static)
    do i = 1, n
       xt(i) = gpos(1,i)
       yt(i) = gpos(2,i)
       zt(i) = gpos(3,i)
    end do
  end subroutine struct_points

!     the place of each particle in the tree (gind is a permutation of 1..n: the places are written once each)
  subroutine make_ginv(n)
    integer, intent(in) :: n
    integer :: i
!$omp parallel do schedule(static)
    do i = 1, n
       ginv(gind(i)) = i
    end do
    ginv_ok = .true.
  end subroutine make_ginv

!     advance, before the forces of a step: whether the structure of the tree is made in this step.  rebuild: ngravrebuild (1: every step).  dumped: the checkpoint
!     restartrad.sph was written since the last step (all the ranks are told by the caller): a run that goes on and one that starts from it make the structure at the
!     same step, the first one after the file.  A force that is asked outside advance (the first one of a run, eatem, a jump ahead) does not
!     count as a step and makes the structure without keeping it.
  subroutine gt_step_begin_m(rebuild, dumped)
    integer, intent(in) :: rebuild
    logical, intent(in) :: dumped
    gt_rebuild = rebuild
    gt_in_step = .true.
    if (dumped) gt_valid = .false.
    if (rebuild <= 1 .or. .not. gt_valid .or. gt_age + 1 >= rebuild) then
       gt_rebuild_now = .true.
       gt_age = 0
    else
       gt_rebuild_now = .false.
       gt_age = gt_age + 1
    end if
  end subroutine gt_step_begin_m

!     advance, after the gravity of the step is collected
  subroutine gt_step_end_m()
    gt_in_step = .false.
  end subroutine gt_step_end_m

!     output.f, the checkpoint restartrad.sph was written (on rank 0)
  subroutine gt_dumped_m()
    gt_dumped = .true.
  end subroutine gt_dumped_m

!     the file was written: the flag is given and cleared
  subroutine gt_dumped_take_m(dumped)
    logical, intent(out) :: dumped
    dumped = gt_dumped
    gt_dumped = .false.
  end subroutine gt_dumped_take_m

!     the counts of the constructions, of the steps that kept the structure, of the visits on the gpus and of those whose particles the device made, for the report at the end of a run
  subroutine gt_report_m(nbuilt, nreused, nvisit, ndev)
    integer, intent(out) :: nbuilt, nreused, nvisit, ndev
    nbuilt = gt_nbuilt
    nreused = gt_nreused
    nvisit = gt_visits
    ndev = gt_ndev
  end subroutine gt_report_m

!     The masses, 2h and the flag of a point particle in tree order, and the moments of the nodes (after make_tree_struct).
  subroutine make_tree_fill(n, am, hp, u)
    integer, intent(in) :: n
    real(dp), intent(in) :: am(n), hp(n), u(n)
    integer :: i, j
!$omp parallel do simd schedule(static) private(j)
    do i = 1, n
       j = gind(i)
       mt(i) = am(j)
       ht(i) = 2*hp(j)
       h2t(i) = ht(i)*ht(i)
       if (u(j) /= 0.d0) then
          ft(i) = 1.d0
       else
          ft(i) = 0.d0
       end if
    end do
    call find_points(n)
    call moments()
  end subroutine make_tree_fill

!     The point particles of the tree (after ft): pt_n and pt_i, in the order of the tree.
  subroutine find_points(n)
    integer, intent(in) :: n
    integer :: i, c
    c = 0
!$omp parallel do simd schedule(static) reduction(+:c)
    do i = 1, n
       c = c + merge(1, 0, ft(i) == 0.d0)
    end do
    pt_n = 0
    if (c == 0 .or. c > maxpt) return
    do i = 1, n
       if (ft(i) /= 0.d0) cycle
       pt_n = pt_n + 1
       pt_i(pt_n) = i
       if (pt_n == c) exit
    end do
  end subroutine find_points

!     Everything of the tree and of the buffers of the visit that does not depend on the smoothing lengths, for gt_start to find it made (it is
!     the work that the cpus do while the gpus solve the smoothing lengths, see gpusph.f90): the structure, the masses and the moments of the
!     nodes (the size of a node and its mass moments come from the positions and the masses; 2h and the largest 2h of the nodes are the
!     only values that come from h), and the buffers of the visit.  The positions, masses and the particles to do must not change before
!     gt_start.
  subroutine gt_early(n, x, y, z, am, u, act, blk, ilow, ihigh, nleaf, half)
    integer, intent(in) :: n, ilow, ihigh, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n)
    real(dp), intent(in), target :: am(n), u(n)
    logical, intent(in) :: act(n), blk, half
    integer(c_int) :: ok
    type(c_ptr) :: cpg
    ginv_want = .true.
    st_dev = .false.
    if (dt_wanted(n, blk, ilow, ihigh) > 0) then
       ! (the device makes the tree: only the point particles are looked for here)
       call dt_points(n, u)
       return
    end if
    if (half .and. .not. blk .and. ilow == 1 .and. ihigh == n) then
       call gpu_sph_tree_src(int(n, c_int), ok)
       st_dev = ok > 0
    end if
    ! (the cpus read the positions from here on)
    call gpu_sph_bring
    if (st_dev) then
       am_p => am
       u_p => u
       call gpu_tree_order_buf(int(n, c_int), cpg)
       call c_f_pointer(cpg, hg, [n])
    end if
    call make_tree_struct(n, x, y, z, nleaf, half)
    nullify (am_p, u_p)
    if (half) then
       ! (the rest is made by gt_start: the caller has something for the gpus first)
       st_half = .true.
       st_half_n = n
       return
    end if
    call early_rest(n, am, u, act, blk, ilow, ihigh)
  end subroutine gt_early

  subroutine early_rest(n, am, u, act, blk, ilow, ihigh)
    integer, intent(in) :: n, ilow, ihigh
    real(dp), intent(in) :: am(n), u(n)
    logical, intent(in) :: act(n), blk
    integer :: i, j
    type(c_ptr) :: cph, cnh
    ! the masses and the flags of the point particles in tree order, 2h not known yet (zero: the moments do not use it but for the
    ! largest 2h of the nodes, which visit_hfill makes)
!$omp parallel do simd schedule(static) private(j)
    do i = 1, n
       j = gind(i)
       mt(i) = am(j)
       ht(i) = 0.d0
       if (u(j) /= 0.d0) then
          ft(i) = 1.d0
       else
          ft(i) = 0.d0
       end if
    end do
    call find_points(n)
    call moments()
    call gpu_visit_pack(n, ilow, ihigh, act, blk)
    ! (with one gpu what is in the buffers goes to it now, while the cpus do visit_hfill)
    nullify (vp_ph, vp_nh)
    call gpu_tree_send(int(n, c_int), int(ps_nnode, c_int), int(ps_nwork, c_int), cph, cnh)
    if (c_associated(cph)) then
       call c_f_pointer(cph, vp_ph, [n])
       call c_f_pointer(cnh, vp_nh, [ps_nnode])
    end if
    st_early = .true.
    st_early_n = n
  end subroutine early_rest

!     Gravity on the particles ilow..ihigh (and, with block steps, only the active ones: the others get zero).
  subroutine gt_forces(n, x, y, z, am, hp, u, act, blk, ilow, ihigh, nk, theta, nleaf, gx, gy, gz, gpot)
    integer, intent(in) :: n, ilow, ihigh, nk, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n), am(n), hp(n), u(n), theta
    logical, intent(in) :: act(n), blk
    real(dp), intent(inout) :: gx(n), gy(n), gz(n), gpot(n)
    integer :: i, id, nlf
    real(dp) :: theta2
    theta2 = theta*theta
!$omp parallel do simd schedule(static)
    do i = ilow, ihigh
       gx(i) = 0.d0
       gy(i) = 0.d0
       gz(i) = 0.d0
       gpot(i) = 0.d0
    end do
    if (gt_gpu) ginv_want = .true.
    call make_tree(n, x, y, z, am, hp, u, nleaf)
    if (gt_gpu) then
       ! the visit on the gpus
       call gpu_visit(n, ilow, ihigh, act, blk, nk, theta2, gx, gy, gz, gpot)
       return
    end if
    call leaflist(nlf)
!$omp parallel default(shared) private(i,id)
    call walk_setup()
!$omp do schedule(dynamic,leafchunk)
    do i = 1, nlf
       id = leaves(i)
       call walk_leaf(id, nk, theta2, ilow, ihigh, act, blk, gx, gy, gz, gpot, n)
    end do
!$omp end do
!$omp end parallel
  end subroutine gt_forces

!     ngravtree=2 with ngravoverlap=1: the tree is made and the visit is queued on the gpus (gt_start), the cpus do something
!     else, and
!     the results are collected later (gt_finish).  The same calculation as gt_forces with gt_gpu = .true., in two halves: the
!     bits are
!     the same.  Between the two the positions, the masses, the smoothing lengths and u must not change.
  subroutine gt_start(n, x, y, z, am, hp, u, act, blk, ilow, ihigh, nk, theta, nleaf)
    integer, intent(in) :: n, ilow, ihigh, nk, nleaf
    real(dp), intent(in) :: x(n), y(n), z(n), hp(n), u(n), theta
    real(dp), intent(in), target :: am(n)
    logical, intent(in) :: act(n), blk
    integer(c_int) :: ok
    ginv_want = .true.
    gt_noinv = .false.
    dt_last = .false.
    if (dt_wanted(n, blk, ilow, ihigh) == 2) then
       call dt_start(n, hp, u, nk, theta, nleaf)
       return
    end if
    dt_pts = .false.
    call gpu_sph_bring
    if (st_half .and. st_half_n == n) then
       if (st_part) then
          am_p => am
          call struct_rest(n, x, y, z, nleaf)
          nullify (am_p)
       end if
       if (st_dev) then
          st_dev = .false.
          ok = 0
          if (nzero == 0 .and. .not. blk .and. ilow == 1 .and. ihigh == n) call gpu_sph_tree_src(int(n, c_int), ok)
          if (ok == 2) then
             st_half = .false.
             call top_moments()
             call gpu_visit_pack_nodes(n)
             call gpu_visit_launch(n, nk, theta*theta)
             ! (only who collects the results reads it: made when the device has its work, if the cpus are going to)
             call gpu_sph_direct_now(ok)
             gt_noinv = ok == 1
             if (.not. (ginv_ok .or. gt_noinv)) call make_ginv(n)
             return
          end if
          ! the device cannot make the particles of the visit after all
          if (.not. ginv_ok) call make_ginv(n)
       end if
       call early_rest(n, am, u, act, blk, ilow, ihigh)
    end if
    st_half = .false.
    if (st_early .and. st_early_n == n) then
       ! the tree and the buffers were made while the gpus solved the smoothing lengths: what comes from h is added
       st_early = .false.
       call visit_hfill(n, hp)
    else
       call make_tree(n, x, y, z, am, hp, u, nleaf)
       call gpu_visit_pack(n, ilow, ihigh, act, blk)
    end if
    call gpu_visit_launch(n, nk, theta*theta)
  end subroutine gt_start

!     The tree of this step made on the device (gt_devtree): 2 yes; 1 yes, if the smoothing lengths that are being solved there are; 0 no
  integer function dt_wanted(n, blk, ilow, ihigh)
    integer, intent(in) :: n, ilow, ihigh
    logical, intent(in) :: blk
    integer(c_int) :: ok
    dt_wanted = 0
    if (.not. gt_devtree .or. .not. gt_in_step .or. blk .or. ilow /= 1 .or. ihigh /= n) return
    call gpu_sph_tree_held(int(n, c_int), ok)
    dt_wanted = ok
  end function dt_wanted

!     its point particles, by their numbers (as find_points, which gives their places in the order of the tree).  Particles that have been on the device since the last look are the same
  subroutine dt_points(n, u)
    integer, intent(in) :: n
    real(dp), intent(in) :: u(n)
    integer(c_int) :: same
    integer, save :: seen = 0
    integer :: i, c
    call gpu_sph_stayed(same)
    if (same /= 0 .and. seen == n) then
       dt_pts = .true.
       return
    end if
    seen = n
    c = 0
!$omp parallel do simd schedule(static) reduction(+:c)
    do i = 1, n
       c = c + merge(1, 0, u(i) == 0.d0)
    end do
    dt_pts = .true.
    pt_n = 0
    if (c == 0 .or. c > maxpt) return
    do i = 1, n
       if (u(i) /= 0.d0) cycle
       pt_n = pt_n + 1
       pt_i(pt_n) = i
       if (pt_n == c) exit
    end do
  end subroutine dt_points

!     The tree and its visit, queued on the device: nothing of the tree of before stands.  The limits of the leaves: a cell of the curve is a cube, or half of one, or a quarter
  subroutine dt_start(n, hp, u, nk, theta, nleaf)
    integer, intent(in) :: n, nk, nleaf
    real(dp), intent(in) :: hp(n), u(n), theta
    type(c_ptr) :: cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout
    integer(c_int) :: lim(3)
    if (gt_pend) call gpu_visit_discard()
    if (.not. dt_pts) call dt_points(n, u)
    dt_pts = .false.
    st_half = .false.
    st_early = .false.
    st_part = .false.
    gt_valid = .false.
    ginv_ok = .false.
    gt_noinv = .true.
    call gpu_tree_reserve(int(n, c_int), 1_c_int, cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout)
    call c_f_pointer(cpout, ps_out, [4, n])
    lim(1) = min(32, (4*nleaf)/3)
    lim(2) = min(32, nleaf)
    lim(3) = max(1, min(32, (2*nleaf)/3))
    call gpu_tree_make(int(n, c_int), int(nk, c_int), real(theta*theta, c_double), lim, int(merge(4, 3, gt_o4), c_int), &
         int(maxnear4, c_int), int(pt_n, c_int), int(pt_i, c_int), hp)
    dt_last = .true.
    ps_n = n
    ps_ilow = 1
    ps_ihigh = n
    ps_nwork = 1
    ps_nnode = 0
    ps_all = .true.
    gt_pend = .true.
    gt_visits = gt_visits + 1
    gt_ndt = gt_ndt + 1
  end subroutine dt_start

!     the order of the tree that the device made, when its results are collected here
  subroutine dt_order(n)
    integer, intent(in) :: n
    integer :: i
    type(c_ptr) :: cpg
    integer(c_int), pointer, contiguous :: g(:)
    call reserve(n, 1)
    call gpu_tree_bring_order(int(n, c_int), cpg)
    call c_f_pointer(cpg, g, [n])
!$omp parallel do schedule(static)
    do i = 1, n
       gind(i) = g(i)
    end do
    ! (the next tree of the cpus does not start from this order)
    gind_n = 0
  end subroutine dt_order

!     the second half: wait for the visit queued by gt_start and put the forces of the particles ilow..ihigh of gt_start in gx,
!     gy, gz, gpot
  subroutine gt_finish(n, gx, gy, gz, gpot)
    integer, intent(in) :: n
    real(dp), intent(inout) :: gx(n), gy(n), gz(n), gpot(n)
    call gpu_visit_finish(gx, gy, gz, gpot)
  end subroutine gt_finish

!     arrays for n particles, and the buffers of the threads
  subroutine reserve(n, nleaf)
    integer, intent(in) :: n, nleaf
    integer :: nthr, ncap
    ncap = 2*n + 4*(n/2048) + 64
    if (nsave < n .or. .not. allocated(gxyz)) then
       if (allocated(gxyz)) deallocate (gxyz, gpos, gind, ginv, xt, yt, zt, mt, ht, h2t, ft, nd, leaves, leafcnt, leafoff)
       allocate (gxyz(3,n), gpos(3,n), gind(n), ginv(n), xt(n), yt(n), zt(n), mt(n), ht(n), h2t(n), ft(n))
       allocate (nd(nfd,ncap))
       allocate (leaves(n), leafcnt(4*(n/2048)+64), leafoff(4*(n/2048)+64))
       nsave = n
       gind_n = 0
    end if
    nthr = 1
!$  nthr = omp_get_max_threads()
    if (.not. allocated(wb)) allocate (wb(0:nthr-1))
    if (size(wb) < nthr) then
       deallocate (wb)
       allocate (wb(0:nthr-1))
    end if
  end subroutine reserve

!     the buffer of the calling thread
  subroutine walk_setup()
    integer :: it
    it = 0
!$  it = omp_get_thread_num()
    if (wb(it)%capm == 0) then
       wb(it)%capm = 2048
       wb(it)%capn = 4096
       wb(it)%capc = 4096
       allocate (wb(it)%mb(2056,merge(17,10,gt_o4)))
       allocate (wb(it)%nb(4104,4), wb(it)%cb(4104,8), wb(it)%ci(4104), wb(it)%sb(4104,6), wb(it)%si(4104))
       allocate (wb(it)%stack(stackmax))
    end if
  end subroutine walk_setup

!     The moments of all the nodes, from the bottom of the tree up: the subtrees, then the nodes above them.
  subroutine moments()
    integer :: j
!$omp parallel do schedule(dynamic,1)
    do j = 1, gtw%nsub
       call sub_moments(j)
    end do
    call top_moments()
  end subroutine moments

!     the nodes of subtree j and its root
  subroutine sub_moments(j)
    integer, intent(in) :: j
    integer :: k
    do k = gtw%sub_base(j) + gtw%sub_used(j), gtw%sub_base(j) + 1, -1
       call node_moments(k)
    end do
    call node_moments(gtw%sub_id(j))
  end subroutine sub_moments

!     the nodes made while the big ones were divided (their children have the larger numbers), after those of all the subtrees
  subroutine top_moments()
    integer :: id
    do id = gtw%ntop, 1, -1
       if (gtw%lc(id) /= 0) call node_moments(id)
    end do
  end subroutine top_moments

!     the moments of node id: from its particles if it is a leaf, from its two children otherwise
  subroutine node_moments(id)
    integer, intent(in) :: id
    integer :: i, l, u, a, b
    real(dp) :: m, sx, sy, sz, cx, cy, cz, dx, dy, dz, r2max, hm
    real(dp) :: qxx, qxy, qxz, qyy, qyz, qzz, ma, mb, dax, day, daz, dbx, dby, dbz, sa, sb
    if (gtw%lc(id) == 0) then
       l = gtw%nl(id)
       u = gtw%nu(id)
       m = 0.d0
       sx = 0.d0
       sy = 0.d0
       sz = 0.d0
       hm = 0.d0
       do i = l, u
          m = m + mt(i)
          sx = sx + mt(i)*xt(i)
          sy = sy + mt(i)*yt(i)
          sz = sz + mt(i)*zt(i)
          hm = max(hm, ht(i))
       end do
       cx = sx/m
       cy = sy/m
       cz = sz/m
       qxx = 0.d0
       qxy = 0.d0
       qxz = 0.d0
       qyy = 0.d0
       qyz = 0.d0
       qzz = 0.d0
       r2max = 0.d0
       do i = l, u
          dx = xt(i) - cx
          dy = yt(i) - cy
          dz = zt(i) - cz
          qxx = qxx + mt(i)*dx*dx
          qxy = qxy + mt(i)*dx*dy
          qxz = qxz + mt(i)*dx*dz
          qyy = qyy + mt(i)*dy*dy
          qyz = qyz + mt(i)*dy*dz
          qzz = qzz + mt(i)*dz*dz
          r2max = max(r2max, dx*dx + dy*dy + dz*dz)
       end do
       nd(1,id) = cx
       nd(2,id) = cy
       nd(3,id) = cz
       nd(4,id) = sqrt(r2max)
       nd(5,id) = hm
       nd(6,id) = m
       nd(7,id) = qxx
       nd(8,id) = qxy
       nd(9,id) = qxz
       nd(10,id) = qyy
       nd(11,id) = qyz
       nd(12,id) = qzz
    else
       a = gtw%lc(id)
       b = gtw%rc(id)
       ma = nd(6,a)
       mb = nd(6,b)
       m = ma + mb
       cx = (ma*nd(1,a) + mb*nd(1,b))/m
       cy = (ma*nd(2,a) + mb*nd(2,b))/m
       cz = (ma*nd(3,a) + mb*nd(3,b))/m
       dax = nd(1,a) - cx
       day = nd(2,a) - cy
       daz = nd(3,a) - cz
       dbx = nd(1,b) - cx
       dby = nd(2,b) - cy
       dbz = nd(3,b) - cz
       nd(1,id) = cx
       nd(2,id) = cy
       nd(3,id) = cz
       sa = sqrt(dax*dax + day*day + daz*daz) + nd(4,a)
       sb = sqrt(dbx*dbx + dby*dby + dbz*dbz) + nd(4,b)
       nd(4,id) = max(sa, sb)
       nd(5,id) = max(nd(5,a), nd(5,b))
       nd(6,id) = m
       nd(7,id) = nd(7,a) + nd(7,b) + ma*dax*dax + mb*dbx*dbx
       nd(8,id) = nd(8,a) + nd(8,b) + ma*dax*day + mb*dbx*dby
       nd(9,id) = nd(9,a) + nd(9,b) + ma*dax*daz + mb*dbx*dbz
       nd(10,id) = nd(10,a) + nd(10,b) + ma*day*day + mb*dby*dby
       nd(11,id) = nd(11,a) + nd(11,b) + ma*day*daz + mb*dby*dbz
       nd(12,id) = nd(12,a) + nd(12,b) + ma*daz*daz + mb*dbz*dbz
    end if
    if (gt_o4) call node_third(id)
  end subroutine node_moments

!     The third moments of node id about its centre of mass (after node_moments has made the others): from its particles if it is a leaf, from
!     the second and third moments of its two children otherwise.
  subroutine node_third(id)
    integer, intent(in) :: id
    integer :: i, k, c
    real(dp) :: dx, dy, dz, m, t(10)
    t = 0.d0
    if (gtw%lc(id) == 0) then
       do i = gtw%nl(id), gtw%nu(id)
          dx = xt(i) - nd(1,id)
          dy = yt(i) - nd(2,id)
          dz = zt(i) - nd(3,id)
          m = mt(i)
          t(1) = t(1) + m*dx*dx*dx
          t(2) = t(2) + m*dx*dx*dy
          t(3) = t(3) + m*dx*dx*dz
          t(4) = t(4) + m*dx*dy*dy
          t(5) = t(5) + m*dx*dy*dz
          t(6) = t(6) + m*dx*dz*dz
          t(7) = t(7) + m*dy*dy*dy
          t(8) = t(8) + m*dy*dy*dz
          t(9) = t(9) + m*dy*dz*dz
          t(10) = t(10) + m*dz*dz*dz
       end do
    else
       do k = 1, 2
          c = gtw%lc(id)
          if (k == 2) c = gtw%rc(id)
          dx = nd(1,c) - nd(1,id)
          dy = nd(2,c) - nd(2,id)
          dz = nd(3,c) - nd(3,id)
          m = nd(6,c)
          ! (nd(7:12): xx xy xz yy yz zz)
          t(1) = t(1) + no3(1,c) + 3.d0*dx*nd(7,c) + m*dx*dx*dx
          t(2) = t(2) + no3(2,c) + 2.d0*dx*nd(8,c) + dy*nd(7,c) + m*dx*dx*dy
          t(3) = t(3) + no3(3,c) + 2.d0*dx*nd(9,c) + dz*nd(7,c) + m*dx*dx*dz
          t(4) = t(4) + no3(4,c) + 2.d0*dy*nd(8,c) + dx*nd(10,c) + m*dx*dy*dy
          t(5) = t(5) + no3(5,c) + dx*nd(11,c) + dy*nd(9,c) + dz*nd(8,c) + m*dx*dy*dz
          t(6) = t(6) + no3(6,c) + 2.d0*dz*nd(9,c) + dx*nd(12,c) + m*dx*dz*dz
          t(7) = t(7) + no3(7,c) + 3.d0*dy*nd(10,c) + m*dy*dy*dy
          t(8) = t(8) + no3(8,c) + 2.d0*dy*nd(11,c) + dz*nd(10,c) + m*dy*dy*dz
          t(9) = t(9) + no3(9,c) + 2.d0*dz*nd(11,c) + dy*nd(12,c) + m*dy*dz*dz
          t(10) = t(10) + no3(10,c) + 3.d0*dz*nd(12,c) + m*dz*dz*dz
       end do
    end if
    no3(1:10,id) = t
  end subroutine node_third

!     The third moments without their traces (the traces do nothing in a field of 1/r): xxx xxy xxz xyy xyz yyy yyz, the others follow from them
  pure subroutine third_free(id, o)
    integer, intent(in) :: id
    real(dp), intent(out) :: o(7)
    real(dp) :: tx, ty, tz
    tx = 0.2d0*(no3(1,id) + no3(4,id) + no3(6,id))
    ty = 0.2d0*(no3(2,id) + no3(7,id) + no3(9,id))
    tz = 0.2d0*(no3(3,id) + no3(8,id) + no3(10,id))
    o(1) = no3(1,id) - 3.d0*tx
    o(2) = no3(2,id) - ty
    o(3) = no3(3,id) - tz
    o(4) = no3(4,id) - tx
    o(5) = no3(5,id)
    o(6) = no3(7,id) - 3.d0*ty
    o(7) = no3(8,id) - tz
  end subroutine third_free

!     the leaves, in the order of the subtrees (then the ones above them): leaves(1:nlf)
  subroutine leaflist(nlf)
    integer, intent(out) :: nlf
    integer :: j, k, c, nsub
    nsub = gtw%nsub
    if (size(leafcnt) < nsub + 1) then
       deallocate (leafcnt, leafoff)
       allocate (leafcnt(nsub+64), leafoff(nsub+64))
    end if
!$omp parallel default(shared) private(j,k,c)
!$omp do schedule(static)
    do j = 1, nsub
       c = 0
       if (gtw%lc(gtw%sub_id(j)) == 0) c = 1
       do k = gtw%sub_base(j) + 1, gtw%sub_base(j) + gtw%sub_used(j)
          if (gtw%lc(k) == 0) c = c + 1
       end do
       leafcnt(j) = c
    end do
!$omp end do
!$omp end parallel
    nlf = 0
    do j = 1, nsub
       leafoff(j) = nlf
       nlf = nlf + leafcnt(j)
    end do
!$omp parallel default(shared) private(j,k,c)
!$omp do schedule(static)
    do j = 1, nsub
       c = leafoff(j)
       if (gtw%lc(gtw%sub_id(j)) == 0) then
          c = c + 1
          leaves(c) = gtw%sub_id(j)
       end if
       do k = gtw%sub_base(j) + 1, gtw%sub_base(j) + gtw%sub_used(j)
          if (gtw%lc(k) == 0) then
             c = c + 1
             leaves(c) = k
          end if
       end do
    end do
!$omp end do
!$omp end parallel
  end subroutine leaflist

!     ngravtree=2.  The visit of the tree on the gpus, for the particles ilow..ihigh (and, with block steps, the active ones).
!
!     What the library needs (see grav_tree_gpu.cu), in host buffers that it gives: the particles in the order of the tree as
!     pairs of
!     floats (hi, lo) of their position relative to the centre of mass of the system, their mass and 2h (negative for a point
!     particle); a flag for the ones whose force is wanted; the nodes, without the holes between the subtrees (the numbers of the
!     nodes of the subtrees have bases of their own, two for each particle): the top nodes first, then the nodes of the subtrees in
!     the order of the subtrees, the root being node 0; and the leaves to do, in the order of their first particle.  The result
!     comes
!     back for the particles in the order of the tree.
  subroutine gpu_visit(n, ilow, ihigh, act, blk, nk, theta2, gx, gy, gz, gpot)
    integer, intent(in) :: n, ilow, ihigh, nk
    real(dp), intent(in) :: theta2
    logical, intent(in) :: act(n), blk
    real(dp), intent(inout) :: gx(n), gy(n), gz(n), gpot(n)
    call gpu_visit_start(n, ilow, ihigh, act, blk, nk, theta2)
    call gpu_visit_finish(gx, gy, gz, gpot)
  end subroutine gpu_visit

!     The first half: the buffers of the library are filled (the call does not queue anything on the gpus).
  subroutine gpu_visit_pack(n, ilow, ihigh, act, blk)
    integer, intent(in) :: n, ilow, ihigh
    logical, intent(in) :: act(n), blk
    integer :: ntop, nsub, nnode, nwork, nblk, i, j, k, b, c, p, id, ig, hi, base, newb
    real(dp) :: xr, yr, zr, d
    type(c_ptr) :: cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout, cpno
    real(c_float), pointer, contiguous :: pa(:,:), pb(:,:), nf(:,:)
    integer(c_signed_char), pointer, contiguous :: needf(:)
    integer(c_int), pointer, contiguous :: ni(:,:), work(:)
    real(c_double), pointer, contiguous :: out(:,:)
    real(c_float) :: fh

    if (gt_pend) call gpu_visit_discard()
    ntop = gtw%ntop
    nsub = gtw%nsub
    if (.not. allocated(soff)) then
       allocate (soff(nsub+64))
    else if (size(soff) < nsub + 1) then
       deallocate (soff)
       allocate (soff(nsub+64))
    end if
    ! the nodes of subtree j (they follow its root, which is one of the top nodes) are the numbers soff(j) .. soff(j+1)-1 (from 0)
    soff(1) = ntop
    do j = 1, nsub
       soff(j+1) = soff(j) + gtw%sub_used(j)
    end do
    nnode = soff(nsub+1)

    call gpu_tree_reserve(int(n, c_int), int(nnode, c_int), cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout)
    call c_f_pointer(cpa, pa, [4, n])
    call c_f_pointer(cpb, pb, [4, n])
    call c_f_pointer(cpneed, needf, [n])
    call c_f_pointer(cpnf, nf, [16, nnode])
    call c_f_pointer(cpni, ni, [4, nnode])
    call c_f_pointer(cpwork, work, [n])
    call c_f_pointer(cpout, out, [4, n])
    if (gt_o4) then
       call gpu_tree_order4(int(nnode, c_int), int(maxnear4, c_int), cpno)
       call c_f_pointer(cpno, po4, [8, nnode])
    end if
    if (.not. allocated(lmark)) then
       allocate (lmark(n))
    else if (size(lmark) < n) then
       deallocate (lmark)
       allocate (lmark(n))
    end if
    xr = nd(1,1)
    yr = nd(2,1)
    zr = nd(3,1)

!$omp parallel default(shared) private(i, j, k, ig, fh, d, id, base, newb)
    ! the particles: position (hi, lo), mass, 2h, and whether the force is wanted
!$omp do schedule(static)
    do i = 1, n
       lmark(i) = 0
       d = xt(i) - xr
       fh = real(d, c_float)
       pa(1,i) = fh
       pb(1,i) = real(d - real(fh, dp), c_float)
       d = yt(i) - yr
       fh = real(d, c_float)
       pa(2,i) = fh
       pb(2,i) = real(d - real(fh, dp), c_float)
       d = zt(i) - zr
       fh = real(d, c_float)
       pa(3,i) = fh
       pb(3,i) = real(d - real(fh, dp), c_float)
       pa(4,i) = real(mt(i), c_float)
       if (ft(i) /= 0.d0) then
          pb(4,i) = real(ht(i), c_float)
       else
          pb(4,i) = -real(ht(i), c_float)
       end if
       ig = gind(i)
       needf(i) = 0
       if (ig >= ilow .and. ig <= ihigh) then
          if (.not. blk) then
             needf(i) = 1
          else if (act(ig)) then
             needf(i) = 1
          end if
       end if
    end do
!$omp end do

    ! the top nodes whose children are top nodes too (or that are leaves)
!$omp do schedule(static)
    do id = 1, ntop
       if (gtw%lc(id) == 0) then
          call put_node(id, id - 1, -1, -1, xr, yr, zr, nf, ni)
       else if (gtw%lc(id) <= ntop) then
          call put_node(id, id - 1, gtw%lc(id) - 1, gtw%rc(id) - 1, xr, yr, zr, nf, ni)
       end if
    end do
!$omp end do

    ! the subtrees: the root if it was divided, and the nodes that follow it
!$omp do schedule(dynamic,1)
    do j = 1, nsub
       base = gtw%sub_base(j)
       newb = soff(j) - base - 1
       id = gtw%sub_id(j)
       if (gtw%lc(id) /= 0) call put_node(id, id - 1, gtw%lc(id) + newb, gtw%rc(id) + newb, xr, yr, zr, nf, ni)
       do k = base + 1, base + gtw%sub_used(j)
          if (gtw%lc(k) == 0) then
             call put_node(k, k + newb, -1, -1, xr, yr, zr, nf, ni)
          else
             call put_node(k, k + newb, gtw%lc(k) + newb, gtw%rc(k) + newb, xr, yr, zr, nf, ni)
          end if
       end do
    end do
!$omp end do
!$omp end parallel

    ! the leaves to do, in the order of their first particle: blocks of 4096 places, counted, then written
    nblk = (n + 4095)/4096
    if (.not. allocated(bcnt)) then
       allocate (bcnt(nblk+64), boff(nblk+64))
    else if (size(bcnt) < nblk + 1) then
       deallocate (bcnt, boff)
       allocate (bcnt(nblk+64), boff(nblk+64))
    end if
!$omp parallel do schedule(static) private(b, c, p, hi)
    do b = 1, nblk
       c = 0
       do p = (b - 1)*4096 + 1, min(n, b*4096)
          if (lmark(p) > 0) then
             hi = ni(4, lmark(p)) + 1
             if (any(needf(p:hi) /= 0)) then
                c = c + 1
             else
                lmark(p) = -lmark(p)
             end if
          end if
       end do
       bcnt(b) = c
    end do
    nwork = 0
    do b = 1, nblk
       boff(b) = nwork
       nwork = nwork + bcnt(b)
    end do
!$omp parallel do schedule(static) private(b, c, p)
    do b = 1, nblk
       c = boff(b)
       do p = (b - 1)*4096 + 1, min(n, b*4096)
          if (lmark(p) > 0) then
             c = c + 1
             work(c) = lmark(p) - 1
          end if
       end do
    end do

    ps_n = n
    ps_ilow = ilow
    ps_ihigh = ihigh
    ps_nwork = nwork
    ps_nnode = nnode
    ps_all = .false.
    ps_needf => needf
    ps_out => out
    vp_pb => pb
    vp_nf => nf
  end subroutine gpu_visit_pack

!     The first half when the device makes the particles (st_dev): the nodes, but for their largest 2h, and the leaves, all of them.
  subroutine gpu_visit_pack_nodes(n)
    integer, intent(in) :: n
    integer :: ntop, nsub, nnode, nwork, j, k, a, b, c, p, id, base, newb
    real(dp) :: xr, yr, zr
    type(c_ptr) :: cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout, cpno
    real(c_float), pointer, contiguous :: nf(:,:)
    integer(c_int), pointer, contiguous :: ni(:,:), work(:)
    real(c_double), pointer, contiguous :: out(:,:)

    if (gt_pend) call gpu_visit_discard()
    ntop = gtw%ntop
    nsub = gtw%nsub
    if (allocated(soff)) then
       if (size(soff) < nsub + 1) deallocate (soff)
    end if
    if (.not. allocated(soff)) allocate (soff(nsub+64))
    if (allocated(wcnt)) then
       if (size(wcnt) < nsub) deallocate (wcnt)
    end if
    if (.not. allocated(wcnt)) allocate (wcnt(nsub+64))
    if (allocated(wl)) then
       if (size(wl) < n) deallocate (wl, sat)
    end if
    if (.not. allocated(wl)) allocate (wl(n), sat(n))
    if (allocated(lmark)) then
       if (size(lmark) < n) deallocate (lmark)
    end if
    if (.not. allocated(lmark)) allocate (lmark(n))
    soff(1) = ntop
    do j = 1, nsub
       soff(j+1) = soff(j) + gtw%sub_used(j)
    end do
    nnode = soff(nsub+1)

    call gpu_tree_reserve(int(n, c_int), int(nnode, c_int), cpa, cpb, cpneed, cpnf, cpni, cpwork, cpout)
    call c_f_pointer(cpnf, nf, [16, nnode])
    call c_f_pointer(cpni, ni, [4, nnode])
    call c_f_pointer(cpwork, work, [n])
    call c_f_pointer(cpout, out, [4, n])
    if (gt_o4) then
       call gpu_tree_order4(int(nnode, c_int), int(maxnear4, c_int), cpno)
       call c_f_pointer(cpno, po4, [8, nnode])
    end if
    xr = nd(1,1)
    yr = nd(2,1)
    zr = nd(3,1)

!$omp parallel default(shared) private(j, k, a, b, c, p, id, base, newb)
    ! the subtrees with their roots, and the leaves of each in the order of their particles (wl from the first particle of the subtree on)
!$omp do schedule(dynamic,1)
    do j = 1, nsub
       base = gtw%sub_base(j)
       newb = soff(j) - base - 1
       id = gtw%sub_id(j)
       a = gtw%nl(id)
       b = gtw%nu(id)
       lmark(a:b) = 0
       if (gtw%lc(id) /= 0) then
          call put_node(id, id - 1, gtw%lc(id) + newb, gtw%rc(id) + newb, xr, yr, zr, nf, ni)
       else
          call put_node(id, id - 1, -1, -1, xr, yr, zr, nf, ni)
       end if
       do k = base + 1, base + gtw%sub_used(j)
          if (gtw%lc(k) == 0) then
             call put_node(k, k + newb, -1, -1, xr, yr, zr, nf, ni)
          else
             call put_node(k, k + newb, gtw%lc(k) + newb, gtw%rc(k) + newb, xr, yr, zr, nf, ni)
          end if
       end do
       c = 0
       do p = a, b
          if (lmark(p) > 0) then
             wl(a+c) = lmark(p) - 1
             c = c + 1
          end if
       end do
       wcnt(j) = c
       sat(a) = j
    end do
!$omp end do nowait
    ! the top nodes whose children are top nodes too
!$omp do schedule(static)
    do id = 1, ntop
       if (gtw%lc(id) /= 0 .and. gtw%lc(id) <= ntop) call put_node(id, id - 1, gtw%lc(id) - 1, gtw%rc(id) - 1, xr, yr, zr, nf, ni)
    end do
!$omp end do
!$omp end parallel

    ! the leaves in the order of their first particle: the subtrees one after the other (the points of all of them are 1..n)
    nwork = 0
    p = 1
    do while (p <= n)
       j = sat(p)
       work(nwork+1:nwork+wcnt(j)) = wl(p:p+wcnt(j)-1)
       nwork = nwork + wcnt(j)
       p = gtw%nu(gtw%sub_id(j)) + 1
    end do

    ps_n = n
    ps_ilow = 1
    ps_ihigh = n
    ps_nwork = nwork
    ps_nnode = nnode
    ps_all = .true.
    ps_out => out
    gt_ndev = gt_ndev + 1
    call gpu_tree_src([xr, yr, zr])
  end subroutine gpu_visit_pack_nodes

!     The second half: the visit is queued on the gpus (the call returns before it is done).
  subroutine gpu_visit_launch(n, nk, theta2)
    integer, intent(in) :: n, nk
    real(dp), intent(in) :: theta2
    if (ps_nwork > 0) then
       if (ps_all) pt_n = 0
       call gpu_tree_points(int(pt_n, c_int), int(pt_i, c_int))
       call gpu_tree_launch(int(n, c_int), int(ps_nnode, c_int), int(ps_nwork, c_int), int(nk, c_int), real(theta2, c_double))
    end if
    gt_pend = .true.
    gt_visits = gt_visits + 1
  end subroutine gpu_visit_launch

!     Both halves: the buffers are filled and the visit is queued on the gpus (the call returns before it is done).
  subroutine gpu_visit_start(n, ilow, ihigh, act, blk, nk, theta2)
    integer, intent(in) :: n, ilow, ihigh, nk
    real(dp), intent(in) :: theta2
    logical, intent(in) :: act(n), blk
    call gpu_visit_pack(n, ilow, ihigh, act, blk)
    call gpu_visit_launch(n, nk, theta2)
  end subroutine gpu_visit_start

!     What the buffers of the visit take from the smoothing lengths, for the tree that gt_early made and the buffers that gpu_visit_pack filled
!     without them: 2h of each particle in tree order (ht and pb(4,:), negative for a point particle) and the largest 2h of each node
!     (nd(5,:), nf(8,:)), the maximum over the particles of the node, which does not depend on the order in which it is taken.  When the
!     buffers have been sent (sent) the two values go in vp_ph and vp_nh, and the library puts them in their places.
  subroutine visit_hfill(n, hp)
    integer, intent(in) :: n
    real(dp), intent(in) :: hp(n)
    integer :: i, j, k, id, ntop, base, newb
    logical :: sent
    real(c_float) :: fh
    ntop = gtw%ntop
    sent = associated(vp_ph)
!$omp parallel default(shared) private(i, j, k, id, base, newb, fh)
!$omp do schedule(dynamic,1)
    do j = 1, gtw%nsub
       ! (every particle is in one subtree, a top node that was not divided being the root of one)
       do i = gtw%nl(gtw%sub_id(j)), gtw%nu(gtw%sub_id(j))
          ht(i) = 2*hp(gind(i))
          fh = real(ht(i), c_float)
          if (ft(i) == 0.d0) fh = -fh
          if (sent) then
             vp_ph(i) = fh
          else
             vp_pb(4,i) = fh
          end if
       end do
       base = gtw%sub_base(j)
       newb = soff(j) - base - 1
       do k = base + gtw%sub_used(j), base + 1, -1
          call node_hmax(k)
          if (sent) then
             vp_nh(k+newb+1) = real(nd(5,k), c_float)
          else
             vp_nf(8,k+newb+1) = real(nd(5,k), c_float)
          end if
       end do
       call node_hmax(gtw%sub_id(j))
    end do
!$omp end do
!$omp end parallel
    ! the nodes made while the big ones were divided: the children have the larger numbers
    do id = ntop, 1, -1
       if (gtw%lc(id) /= 0) call node_hmax(id)
    end do
    if (sent) then
!$omp parallel do simd schedule(static)
       do id = 1, ntop
          vp_nh(id) = real(nd(5,id), c_float)
       end do
    else
!$omp parallel do simd schedule(static)
       do id = 1, ntop
          vp_nf(8,id) = real(nd(5,id), c_float)
       end do
    end if
  end subroutine visit_hfill

!     The largest 2h of node id: of its particles if it is a leaf, of its two children otherwise
  subroutine node_hmax(id)
    integer, intent(in) :: id
    integer :: i
    real(dp) :: hm
    if (gtw%lc(id) == 0) then
       hm = 0.d0
       do i = gtw%nl(id), gtw%nu(id)
          hm = max(hm, ht(i))
       end do
       nd(5,id) = hm
    else
       nd(5,id) = max(nd(5,gtw%lc(id)), nd(5,gtw%rc(id)))
    end if
  end subroutine node_hmax

!     The second half: wait for the gpus and put the results in gx, gy, gz, gpot (those of ilow..ihigh are zero but for the
!     particles
!     that were done).
  subroutine gpu_visit_finish(gx, gy, gz, gpot)
    real(dp), intent(inout) :: gx(*), gy(*), gz(*), gpot(*)
    logical :: again
    if (.not. gt_pend) stop 'gravtree: gpu_visit_finish without a visit'
    if (ps_nwork > 0) call gpu_tree_bring()
    call gpu_visit_end(again)
    call gpu_visit_take(gx, gy, gz, gpot)
  end subroutine gpu_visit_finish

!     waits for the visit.  again: it had to be done again (the results are right, but who read them on the device before had others)
  subroutine gpu_visit_end(again)
    use gpusph_mod, only: gi_limok
    logical, intent(out) :: again
    integer(c_int) :: ierr
    again = .false.
    if (ps_nwork > 0) then
       call gpu_tree_wait(ierr)
       if (ierr == 1) then
          write (6, '(a)') 'gravtree: the stack of the tree visit on the gpu had no room (see TREE_STK in grav_tree_gpu.cu)'
          stop 'gravtree: no room in the lists of the visit on the gpu'
       else if (ierr > 0) then
          write (6, '(a)') 'gravtree: the pool of the chunks of the leaves with a long list had no room on the gpu'
          stop 'gravtree: no room in the pool of the visit on the gpu'
       end if
       ! the visit was done again: the limits of the step that the device made from its first results are not those of these ones (tstep makes them)
       again = ierr < 0
       if (again) gi_limok = .false.
    end if
    gt_pend = .false.
  end subroutine gpu_visit_end

!     the results of the visit in gx, gy, gz, gpot
  subroutine gpu_visit_take(gx, gy, gz, gpot)
    real(dp), intent(inout) :: gx(*), gy(*), gz(*), gpot(*)
    integer :: i, ig
    if (.not. ginv_ok) then
       if (dt_last) call dt_order(ps_n)
       call make_ginv(ps_n)
    end if
    if (ps_all) then
!$omp parallel do schedule(static) private(i, ig)
       do ig = 1, ps_n
          i = ginv(ig)
          gx(ig) = ps_out(1,i)
          gy(ig) = ps_out(2,i)
          gz(ig) = ps_out(3,i)
          gpot(ig) = ps_out(4,i)
       end do
       return
    end if
    ! the results back to the order of the particles: each particle ig takes its record in tree order (a read of one record at a place that is
    ! not in order, and the four arrays written in order), the particles of ilow..ihigh that have none get zero
!$omp parallel do schedule(static) private(i, ig)
    do ig = 1, ps_n
       i = ginv(ig)
       if (ps_needf(i) /= 0) then
          gx(ig) = ps_out(1,i)
          gy(ig) = ps_out(2,i)
          gz(ig) = ps_out(3,i)
          gpot(ig) = ps_out(4,i)
       else if (ig >= ps_ilow .and. ig <= ps_ihigh) then
          gx(ig) = 0.d0
          gy(ig) = 0.d0
          gz(ig) = 0.d0
          gpot(ig) = 0.d0
       end if
    end do
  end subroutine gpu_visit_take

!     A visit that was queued is not wanted (a new one starts): wait for it.
  subroutine gpu_visit_discard()
    integer :: ierr
    if (ps_nwork > 0) call gpu_tree_wait(ierr)
    gt_pend = .false.
  end subroutine gpu_visit_discard

!     the record of node old (its number from 0 in the numbering without holes: nw; its children, from 0, or -1 for a leaf), in
!     the buffers of the library: 16 reals (centre of mass relative to (xr,yr,zr) as hi and lo, size, hmax, mass, second moments), 4
!     integers (children, first and last particle from 0)
  subroutine put_node(old, nw, lcn, rcn, xr, yr, zr, nf, ni)
    integer, intent(in) :: old, nw, lcn, rcn
    real(dp), intent(in) :: xr, yr, zr
    real(c_float), intent(inout) :: nf(16,*)
    integer(c_int), intent(inout) :: ni(4,*)
    real(dp) :: ex, ey, ez, o(7)
    real(c_float) :: hx, hy, hz
    integer :: q
    ex = nd(1,old) - xr
    ey = nd(2,old) - yr
    ez = nd(3,old) - zr
    hx = real(ex, c_float)
    hy = real(ey, c_float)
    hz = real(ez, c_float)
    nf(1,nw+1) = hx
    nf(2,nw+1) = hy
    nf(3,nw+1) = hz
    nf(4,nw+1) = real(nd(4,old), c_float)
    nf(5,nw+1) = real(ex - real(hx, dp), c_float)
    nf(6,nw+1) = real(ey - real(hy, dp), c_float)
    nf(7,nw+1) = real(ez - real(hz, dp), c_float)
    nf(8,nw+1) = real(nd(5,old), c_float)
    do q = 6, 12
       nf(q+3,nw+1) = real(nd(q,old), c_float)
    end do
    nf(16,nw+1) = 0.0
    if (gt_o4) then
       call third_free(old, o)
       po4(1:7,nw+1) = real(o, c_float)
       po4(8,nw+1) = 0.0
    end if
    ni(1,nw+1) = lcn
    ni(2,nw+1) = rcn
    ni(3,nw+1) = gtw%nl(old) - 1
    ni(4,nw+1) = gtw%nu(old) - 1
    if (lcn < 0) lmark(gtw%nl(old)) = nw + 1
  end subroutine put_node

!     The force on the particles of leaf lf that are in ilow..ihigh (and active).
!
!     The tree is walked once for the leaf.  The nodes that are well separated go to the list m (their quadrupoles are summed
!     into the Taylor coefficients in a vectorised loop); the particles of the leaves that are too near go to the list n if
!     they cannot be inside a softening of any particle of this leaf (their distance from the centre of the leaf is more than
!     size_L + max(hmax_L, 2h_j)), to the list c otherwise.  The force on a particle of the leaf is then the Taylor series, a
!     branch-free sum over n, and a sum over c in which the pairs inside a softening are done together in a vectorised loop.
  subroutine walk_leaf(lf, nk, theta2, ilow, ihigh, act, blk, gx, gy, gz, gpot, n)
    integer, intent(in) :: lf, nk, ilow, ihigh, n
    real(dp), intent(in) :: theta2
    logical, intent(in) :: act(n), blk
    real(dp), intent(inout) :: gx(n), gy(n), gz(n), gpot(n)
    integer :: l, u, i, ig, ngr, gr(33), m, m2
    logical :: need, cut
    l = gtw%nl(lf)
    u = gtw%nu(lf)
    ! is there a particle to do in this leaf?
    need = .false.
    do i = l, u
       ig = gind(i)
       if (ig >= ilow .and. ig <= ihigh) then
          if (.not. blk) then
             need = .true.
          else if (act(ig)) then
             need = .true.
          end if
       end if
    end do
    if (.not. need) return
    ! What is visited is the leaf.  With maxnear4>0 a leaf with more than maxnear4 near leaves is one whose particles are far
    ! apart, or have a large softening length: they are divided in two groups at the middle of the longest side of their box, and
    ! each has a visit of its own, with its centre, size and softening length (gr: the groups still to do; the bit i-l of a group
    ! is set if the particle i is in it, -1 is the leaf).  A group is divided by the same rule, down to one particle.
    ngr = 1
    gr(1) = -1
    do while (ngr > 0)
       m = gr(ngr)
       ngr = ngr - 1
       call walk_group(lf, m, nk, theta2, ilow, ihigh, act, blk, gx, gy, gz, gpot, n, cut)
       if (.not. cut) cycle
       if (m == -1) m = ibits(-1, 0, u - l + 1)
       call group_cut(l, u, m, m2)
       if (group_wanted(l, u, m2, ilow, ihigh, act, blk, n)) then
          ngr = ngr + 1
          gr(ngr) = m2
       end if
       if (group_wanted(l, u, m, ilow, ihigh, act, blk, n)) then
          ngr = ngr + 1
          gr(ngr) = m
       end if
    end do
  end subroutine walk_leaf

!     The visit of the tree for the group m of the particles of the leaf lf (m=-1: all of them), and the forces on them.
!     cut: the group has to be divided, and nothing was done
  subroutine walk_group(lf, m, nk, theta2, ilow, ihigh, act, blk, gx, gy, gz, gpot, n, cut)
    integer, intent(in) :: lf, m, nk, ilow, ihigh, n
    real(dp), intent(in) :: theta2
    logical, intent(in) :: act(n), blk
    real(dp), intent(inout) :: gx(n), gy(n), gz(n), gpot(n)
    logical, intent(out) :: cut
    integer :: it, l, u, i, ig, s, ns, a, b, jj, nm, nn, nc, nmp, nnp, ncp, nlf
    real(dp) :: xl, yl, zl, szl, hml, dx, dy, dz, r2, sz, rc, fnode(lenf), thr, rj2, f4(lenf4), o(7)
    real(dp) :: xi, yi, zi, h2i, hi, ax, ay, az, pt
    it = 0
!$  it = omp_get_thread_num()
    l = gtw%nl(lf)
    u = gtw%nu(lf)
    if (m == -1) then
       xl = nd(1,lf)
       yl = nd(2,lf)
       zl = nd(3,lf)
       szl = nd(4,lf)
       hml = nd(5,lf)
    else
       call group_size(l, u, m, xl, yl, zl, szl, hml)
    end if
    cut = .false.
    nlf = 0
    nm = 0
    nn = 0
    nc = 0
    ns = 1
    wb(it)%stack(1) = 1
    do while (ns > 0)
       s = wb(it)%stack(ns)
       ns = ns - 1
       dx = xl - nd(1,s)
       dy = yl - nd(2,s)
       dz = zl - nd(3,s)
       r2 = dx*dx + dy*dy + dz*dz
       sz = szl + nd(4,s)
       rc = sz + max(hml, nd(5,s))
       if (theta2*r2 > sz*sz .and. r2 > rc*rc) then
          ! well separated: to the list of the nodes
          if (nm + 1 > wb(it)%capm) call grow_m(it, nm + 1)
          nm = nm + 1
          wb(it)%mb(nm,1) = dx
          wb(it)%mb(nm,2) = dy
          wb(it)%mb(nm,3) = dz
          wb(it)%mb(nm,4) = nd(6,s)
          wb(it)%mb(nm,5) = nd(7,s)
          wb(it)%mb(nm,6) = nd(8,s)
          wb(it)%mb(nm,7) = nd(9,s)
          wb(it)%mb(nm,8) = nd(10,s)
          wb(it)%mb(nm,9) = nd(11,s)
          wb(it)%mb(nm,10) = nd(12,s)
          if (gt_o4) then
             call third_free(s, o)
             wb(it)%mb(nm,11:17) = o
          end if
       else if (gtw%lc(s) == 0) then
          ! a leaf too near: its particles are summed directly
          nlf = nlf + 1
          if (maxnear4 > 0 .and. nlf > maxnear4 .and. u - l < 32 .and. popcnt(m) > 1 .and. u > l) then
             cut = .true.
             return
          end if
          a = gtw%nl(s)
          b = gtw%nu(s)
          if (nn + (b - a + 1) > wb(it)%capn) call grow_n(it, nn + (b - a + 1))
          if (nc + (b - a + 1) > wb(it)%capc) call grow_c(it, nc + (b - a + 1))
          do jj = a, b
             dx = xt(jj) - xl
             dy = yt(jj) - yl
             dz = zt(jj) - zl
             rj2 = dx*dx + dy*dy + dz*dz
             thr = (szl + max(hml, ht(jj)))*(1.d0 + 1.d-9)
             if (rj2 >= thr*thr) then
                nn = nn + 1
                wb(it)%nb(nn,1) = xt(jj)
                wb(it)%nb(nn,2) = yt(jj)
                wb(it)%nb(nn,3) = zt(jj)
                wb(it)%nb(nn,4) = mt(jj)
             else
                nc = nc + 1
                wb(it)%cb(nc,1) = xt(jj)
                wb(it)%cb(nc,2) = yt(jj)
                wb(it)%cb(nc,3) = zt(jj)
                wb(it)%cb(nc,4) = mt(jj)
                wb(it)%cb(nc,5) = ht(jj)
                wb(it)%cb(nc,6) = h2t(jj)
                wb(it)%cb(nc,7) = ft(jj)
                wb(it)%ci(nc) = jj
             end if
          end do
       else
          if (ns + 2 > stackmax) stop 'gravtree: the stack of the walk of the tree is too small'
          ns = ns + 1
          wb(it)%stack(ns) = gtw%rc(s)
          ns = ns + 1
          wb(it)%stack(ns) = gtw%lc(s)
       end if
    end do
    ! the Taylor coefficients of the far field
    nmp = 8*((nm + 7)/8)
    if (nm > 0) then
       if (nmp > wb(it)%capm) call grow_m(it, nmp)
       do jj = nm + 1, nmp
          wb(it)%mb(jj,1) = 1.d0
          wb(it)%mb(jj,2) = 0.d0
          wb(it)%mb(jj,3) = 0.d0
          wb(it)%mb(jj,4:) = 0.d0
       end do
    end if
    if (gt_o4) then
       call m2l4_loop(nmp, size(wb(it)%mb,1), wb(it)%mb, f4)
    else
       call m2l_loop(nmp, size(wb(it)%mb,1), wb(it)%mb, fnode)
    end if
    ! sources without mass, far away, to fill the last group of 8 of each list
    nnp = 8*((nn + 7)/8)
    ncp = 8*((nc + 7)/8)
    if (nnp > wb(it)%capn) call grow_n(it, nnp)
    if (ncp > wb(it)%capc) call grow_c(it, ncp)
    do jj = nn + 1, nnp
       wb(it)%nb(jj,1) = 1.d100
       wb(it)%nb(jj,2) = 0.d0
       wb(it)%nb(jj,3) = 0.d0
       wb(it)%nb(jj,4) = 0.d0
    end do
    do jj = nc + 1, ncp
       wb(it)%cb(jj,1) = 1.d100
       wb(it)%cb(jj,2) = 0.d0
       wb(it)%cb(jj,3) = 0.d0
       wb(it)%cb(jj,4) = 0.d0
       wb(it)%cb(jj,5) = 1.d0
       wb(it)%cb(jj,6) = 0.d0
       wb(it)%cb(jj,7) = 0.d0
       wb(it)%ci(jj) = 0
    end do
    do i = l, u
       if (m /= -1) then
          if (.not. btest(m, i - l)) cycle
       end if
       ig = gind(i)
       if (ig < ilow .or. ig > ihigh) cycle
       if (blk) then
          if (.not. act(ig)) cycle
       end if
       xi = xt(i)
       yi = yt(i)
       zi = zt(i)
       hi = ht(i)
       h2i = h2t(i)
       if (pt_n > 0 .and. ft(i) == 0.d0) then
          call point_sum(n, i, nk, ax, ay, az, pt)
       else
          if (gt_o4) then
             call expand4(f4, xi - xl, yi - yl, zi - zl, ax, ay, az, pt)
          else
             call expand_taylor(fnode, xi - xl, yi - yl, zi - zl, ax, ay, az, pt)
          end if
          call near_sum(it, nn, nc, nnp, ncp, i, xi, yi, zi, h2i, hi, nk, ax, ay, az, pt)
       end if
       gx(ig) = ax
       gy(ig) = ay
       gz(ig) = az
       gpot(ig) = pt
    end do
  end subroutine walk_group

!     The groups of particles of a leaf (walk_leaf, ngravorder=4): the bit i-l of m is set if the particle i is in the group.
!     The centre is the one of the box of the particles.
  subroutine group_size(l, u, m, xg, yg, zg, sg, hg)
    integer, intent(in) :: l, u, m
    real(dp), intent(out) :: xg, yg, zg, sg, hg
    real(dp) :: lo(3), hi(3)
    integer :: i
    call group_box(l, u, m, lo, hi)
    xg = 0.5d0*(lo(1) + hi(1))
    yg = 0.5d0*(lo(2) + hi(2))
    zg = 0.5d0*(lo(3) + hi(3))
    sg = 0.d0
    hg = 0.d0
    do i = l, u
       if (.not. btest(m, i - l)) cycle
       sg = max(sg, (xt(i) - xg)**2 + (yt(i) - yg)**2 + (zt(i) - zg)**2)
       hg = max(hg, ht(i))
    end do
    sg = sqrt(sg)*(1.d0 + 1.d-9)
  end subroutine group_size

  subroutine group_box(l, u, m, lo, hi)
    integer, intent(in) :: l, u, m
    real(dp), intent(out) :: lo(3), hi(3)
    integer :: i
    lo = huge(1.d0)
    hi = -huge(1.d0)
    do i = l, u
       if (.not. btest(m, i - l)) cycle
       lo(1) = min(lo(1), xt(i))
       lo(2) = min(lo(2), yt(i))
       lo(3) = min(lo(3), zt(i))
       hi(1) = max(hi(1), xt(i))
       hi(2) = max(hi(2), yt(i))
       hi(3) = max(hi(3), zt(i))
    end do
  end subroutine group_box

!     the group m is divided: m keeps the first part, m2 is the second one
  subroutine group_cut(l, u, m, m2)
    integer, intent(in) :: l, u
    integer, intent(inout) :: m
    integer, intent(out) :: m2
    real(dp) :: lo(3), hi(3), ex, ey, ez, v, mid
    integer :: i, k, m1, half
    call group_box(l, u, m, lo, hi)
    ex = hi(1) - lo(1)
    ey = hi(2) - lo(2)
    ez = hi(3) - lo(3)
    k = 1
    if (ez > max(ex, ey)) then
       k = 3
    else if (ey > ex) then
       k = 2
    end if
    mid = 0.5d0*(lo(k) + hi(k))
    m1 = 0
    do i = l, u
       if (.not. btest(m, i - l)) cycle
       v = xt(i)
       if (k == 2) v = yt(i)
       if (k == 3) v = zt(i)
       if (v <= mid) m1 = ibset(m1, i - l)
    end do
    if (m1 == 0 .or. m1 == m) then
       ! points that coincide: the first half of them
       half = popcnt(m)/2
       m1 = 0
       do i = l, u
          if (popcnt(m1) == half) exit
          if (btest(m, i - l)) m1 = ibset(m1, i - l)
       end do
    end if
    m2 = iand(m, not(m1))
    m = m1
  end subroutine group_cut

  logical function group_wanted(l, u, m, ilow, ihigh, act, blk, n)
    integer, intent(in) :: l, u, m, ilow, ihigh, n
    logical, intent(in) :: act(n), blk
    integer :: i, ig
    group_wanted = .false.
    do i = l, u
       if (.not. btest(m, i - l)) cycle
       ig = gind(i)
       if (ig < ilow .or. ig > ihigh) cycle
       if (blk) then
          if (.not. act(ig)) cycle
       end if
       group_wanted = .true.
       return
    end do
  end function group_wanted

!     The direct sum for the point particle i over all the n particles, mb of them at a time.
  subroutine point_sum(n, i, nk, ax, ay, az, pt)
    integer, intent(in) :: n, i, nk
    real(dp), intent(out) :: ax, ay, az, pt
    integer, parameter :: mb = 512
    integer :: j0, j, k, m, mp
    real(dp) :: c(mb,8), gacc, gpt, selff
    ax = 0.d0
    ay = 0.d0
    az = 0.d0
    pt = 0.d0
    do j0 = 0, n - 1, mb
       m = min(mb, n - j0)
       mp = 8*((m + 7)/8)
       do k = 1, m
          j = j0 + k
          c(k,1) = xt(j)
          c(k,2) = yt(j)
          c(k,3) = zt(j)
          c(k,4) = mt(j)
          c(k,5) = ht(j)
          c(k,6) = h2t(j)
          c(k,7) = ft(j)
       end do
       ! (sources without mass, far away, to fill the last group of 8)
       do k = m + 1, mp
          c(k,1) = 1.d100
          c(k,2:7) = 0.d0
       end do
       call newton_masked(mp, mb, xt(i), yt(i), zt(i), h2t(i), c, ax, ay, az, pt)
       do k = 1, m
          if (c(k,8) >= max(h2t(i), c(k,6))) cycle
          selff = 0.5d0
          if (j0 + k == i) selff = 1.d0
          call grav_soft(nk, c(k,8), ht(i), c(k,5), c(k,4), c(k,7), selff, gacc, gpt)
          ax = ax + gacc*(c(k,1) - xt(i))
          ay = ay + gacc*(c(k,2) - yt(i))
          az = az + gacc*(c(k,3) - zt(i))
          pt = pt + gpt
       end do
    end do
  end subroutine point_sum

!     The direct sum for the particle i over the lists n (all the pairs are Newtonian) and c of the thread it.
  subroutine near_sum(it, nn, nc, nnp, ncp, i, xi, yi, zi, h2i, hi, nk, ax, ay, az, pt)
    integer, intent(in) :: it, nn, nc, nnp, ncp, i, nk
    real(dp), intent(in) :: xi, yi, zi, h2i, hi
    real(dp), intent(inout) :: ax, ay, az, pt
    integer :: jj, k, ns, nsp, nsoft
    real(dp) :: sx, sy, sz, sp, r2, gacc, gpt, selff
    sx = 0.d0
    sy = 0.d0
    sz = 0.d0
    sp = 0.d0
    call newton_all(nnp, size(wb(it)%nb,1), xi, yi, zi, wb(it)%nb, sx, sy, sz, sp)
    call newton_masked(ncp, size(wb(it)%cb,1), xi, yi, zi, h2i, wb(it)%cb, sx, sy, sz, sp)
    ! The pairs inside a softening: their places in c are found without a branch (in order), then they are collected and done
    ! together
    nsoft = 0
    do jj = 1, nc
       wb(it)%si(nsoft+1) = jj
       nsoft = nsoft + merge(1, 0, wb(it)%cb(jj,8) < max(h2i, wb(it)%cb(jj,6)))
    end do
    ns = 0
    do k = 1, nsoft
       jj = wb(it)%si(k)
       r2 = wb(it)%cb(jj,8)
       if (r2 <= 0.d0 .or. nk /= 2) then
          ! at zero distance (the particle itself), and the kernels other than the Wendland C4, one by one
          selff = 0.5d0
          if (wb(it)%ci(jj) == i) selff = 1.d0
          call grav_soft(nk, r2, hi, wb(it)%cb(jj,5), wb(it)%cb(jj,4), wb(it)%cb(jj,7), selff, gacc, gpt)
          sx = sx + gacc*(wb(it)%cb(jj,1) - xi)
          sy = sy + gacc*(wb(it)%cb(jj,2) - yi)
          sz = sz + gacc*(wb(it)%cb(jj,3) - zi)
          sp = sp + gpt
       else
          ns = ns + 1
          wb(it)%sb(ns,1) = r2
          wb(it)%sb(ns,2) = wb(it)%cb(jj,1) - xi
          wb(it)%sb(ns,3) = wb(it)%cb(jj,2) - yi
          wb(it)%sb(ns,4) = wb(it)%cb(jj,3) - zi
          wb(it)%sb(ns,5) = wb(it)%cb(jj,5)
          wb(it)%sb(ns,6) = wb(it)%cb(jj,4)
       end if
    end do
    if (ns > 0) then
       nsp = 8*((ns + 7)/8)
       do jj = ns + 1, nsp
          wb(it)%sb(jj,1) = 1.d0
          wb(it)%sb(jj,2) = 1.d0
          wb(it)%sb(jj,3) = 0.d0
          wb(it)%sb(jj,4) = 0.d0
          wb(it)%sb(jj,5) = 1.d0
          wb(it)%sb(jj,6) = 0.d0
       end do
       call soft_loop(nsp, size(wb(it)%sb,1), h2i, hi, wb(it)%sb, sx, sy, sz, sp)
    end if
    ax = ax + sx
    ay = ay + sy
    az = az + sz
    pt = pt + sp
  end subroutine near_sum

!     the Newtonian sums over sources b(:,1:4) = x y z m (the number a multiple of 8), in 8 lanes added in a fixed order,
!     so that they do not depend on how the compiler peels or splits the loop, or on where the arrays are in memory
  subroutine newton_all(nlp, ld, xi, yi, zi, b, sx, sy, sz, sp)
    integer, intent(in) :: nlp, ld
    real(dp), intent(in) :: xi, yi, zi
    real(dp), intent(in) :: b(ld,4)
    real(dp), intent(inout) :: sx, sy, sz, sp
    integer :: jb, l, jj
    real(dp) :: dx, dy, dz, r2, rinv, mr1, mr3
    real(dp) :: accx(8), accy(8), accz(8), accp(8)
    accx = 0.d0
    accy = 0.d0
    accz = 0.d0
    accp = 0.d0
    do jb = 1, nlp, 8
!$omp simd private(jj,dx,dy,dz,r2,rinv,mr1,mr3)
       do l = 1, 8
          jj = jb + l - 1
          dx = b(jj,1) - xi
          dy = b(jj,2) - yi
          dz = b(jj,3) - zi
          r2 = dx*dx + dy*dy + dz*dz
          rinv = 1.d0/sqrt(r2)
          mr1 = rinv*b(jj,4)
          mr3 = rinv*rinv*mr1
          accx(l) = accx(l) + mr3*dx
          accy(l) = accy(l) + mr3*dy
          accz(l) = accz(l) + mr3*dz
          accp(l) = accp(l) - mr1
       end do
    end do
    sx = sx + (((accx(1) + accx(2)) + (accx(3) + accx(4))) + ((accx(5) + accx(6)) + (accx(7) + accx(8))))
    sy = sy + (((accy(1) + accy(2)) + (accy(3) + accy(4))) + ((accy(5) + accy(6)) + (accy(7) + accy(8))))
    sz = sz + (((accz(1) + accz(2)) + (accz(3) + accz(4))) + ((accz(5) + accz(6)) + (accz(7) + accz(8))))
    sp = sp + (((accp(1) + accp(2)) + (accp(3) + accp(4))) + ((accp(5) + accp(6)) + (accp(7) + accp(8))))
  end subroutine newton_all

!     r^2 of the pairs with the sources c(:,1:7) = x y z m 2h (2h)^2 flag, kept in c(:,8), and the Newtonian sums over the pairs
!     that are not inside a softening
  subroutine newton_masked(nlp, ld, xi, yi, zi, h2i, c, sx, sy, sz, sp)
    integer, intent(in) :: nlp, ld
    real(dp), intent(in) :: xi, yi, zi, h2i
    real(dp), intent(inout) :: c(ld,8)
    real(dp), intent(inout) :: sx, sy, sz, sp
    integer :: jb, l, jj
    real(dp) :: dx, dy, dz, r2, rinv, mr1, mr3, hm, mr1m, mr3m
    real(dp) :: accx(8), accy(8), accz(8), accp(8)
    accx = 0.d0
    accy = 0.d0
    accz = 0.d0
    accp = 0.d0
    do jb = 1, nlp, 8
!$omp simd private(jj,dx,dy,dz)
       do l = 1, 8
          jj = jb + l - 1
          dx = c(jj,1) - xi
          dy = c(jj,2) - yi
          dz = c(jj,3) - zi
          c(jj,8) = dx*dx + dy*dy + dz*dz
       end do
!$omp simd private(jj,dx,dy,dz,r2,rinv,mr1,mr3,hm,mr1m,mr3m)
       do l = 1, 8
          jj = jb + l - 1
          dx = c(jj,1) - xi
          dy = c(jj,2) - yi
          dz = c(jj,3) - zi
          r2 = c(jj,8)
          rinv = 1.d0/sqrt(r2)
          mr1 = rinv*c(jj,4)
          mr3 = rinv*rinv*mr1
          hm = merge(h2i, c(jj,6), h2i > c(jj,6))
          ! The pairs inside a softening add nothing here.  A select instead of an update under a condition: the compiler
          ! turns that update into a masked store of the accumulators in memory, 2.3 times slower.  The same bits: an
          ! accumulator is never -0 (it starts at +0, and a sum that is zero is +0), so adding +0 changes nothing, and mr3m*dx
          ! is still fused into the accumulator.
          mr3m = merge(mr3, 0.d0, r2 >= hm)
          mr1m = merge(-mr1, 0.d0, r2 >= hm)
          accx(l) = accx(l) + mr3m*dx
          accy(l) = accy(l) + mr3m*dy
          accz(l) = accz(l) + mr3m*dz
          accp(l) = accp(l) + mr1m
       end do
    end do
    sx = sx + (((accx(1) + accx(2)) + (accx(3) + accx(4))) + ((accx(5) + accx(6)) + (accx(7) + accx(8))))
    sy = sy + (((accy(1) + accy(2)) + (accy(3) + accy(4))) + ((accy(5) + accy(6)) + (accy(7) + accy(8))))
    sz = sz + (((accz(1) + accz(2)) + (accz(3) + accz(4))) + ((accz(5) + accz(6)) + (accz(7) + accz(8))))
    sp = sp + (((accp(1) + accp(2)) + (accp(3) + accp(4))) + ((accp(5) + accp(6)) + (accp(7) + accp(8))))
  end subroutine newton_masked

!     The pairs inside a softening, Wendland C4 kernel (nkernel=2), for the particle with 2h = hi, 8 at a time:
!     s(:,1:6) = r^2, dx, dy, dz, 2h_j, m_j.  The same expressions as grav_soft (gravpair.f90), without the branches.
  subroutine soft_loop(nsp, ld, h2i, hi, s, sx, sy, sz, sp)
    integer, intent(in) :: nsp, ld
    real(dp), intent(in) :: h2i, hi
    real(dp), intent(in) :: s(ld,6)
    real(dp), intent(inout) :: sx, sy, sz, sp
    integer :: jb, l, jj
    real(dp) :: r2, rinv, mrinv1, mrinv3, qq1, qq2, q21, q22, acc1, acc2, pot1, pot2, hj, h2j, mj
    real(dp) :: mj11, mj12, mj21, mj22, gacc, gpot, dx, dy, dz
    logical :: in1, in2
    real(dp) :: accx(8), accy(8), accz(8), accp(8)
    accx = 0.d0
    accy = 0.d0
    accz = 0.d0
    accp = 0.d0
    do jb = 1, nsp, 8
!$omp simd private(jj,r2,rinv,mrinv1,mrinv3,qq1,qq2,q21,q22,acc1,acc2,pot1,pot2,hj,h2j,mj,mj11,mj12,mj21,mj22,gacc,gpot, &
!$omp dx,dy,dz,in1,in2)
       do l = 1, 8
          jj = jb + l - 1
          r2 = s(jj,1)
          dx = s(jj,2)
          dy = s(jj,3)
          dz = s(jj,4)
          hj = s(jj,5)
          mj = s(jj,6)
          h2j = hj*hj
          rinv = 1.d0/sqrt(r2)
          mrinv1 = rinv*mj
          mrinv3 = rinv*rinv*mrinv1
          qq1 = 1.d0/(rinv*hi)
          qq2 = 1.d0/(rinv*hj)
          q21 = qq1*qq1
          q22 = qq2*qq2
          mj11 = mj/hi
          mj12 = mj/hj
          mj21 = mj11/h2i
          mj22 = mj12/h2j
          in1 = (r2 <= h2i)
          in2 = (r2 <= h2j)
          acc1 = 20.625d0 + q21*((-115.5d0) + q21*(618.75d0 + qq1*((-1155.d0) + qq1*(962.5d0 + qq1*((-396.d0) + 65.625d0*qq1)))))
          acc2 = 20.625d0 + q22*((-115.5d0) + q22*(618.75d0 + qq2*((-1155.d0) + qq2*(962.5d0 + qq2*((-396.d0) + 65.625d0*qq2)))))
          pot1 = (-3.4375d0) + q21*(10.3125d0 + q21*((-28.875d0) + q21*(103.125d0 + qq1*((-165.d0) &
               + qq1*(120.3125d0 + qq1*((-44.d0) + 6.5625d0*qq1))))))
          pot2 = (-3.4375d0) + q22*(10.3125d0 + q22*((-28.875d0) + q22*(103.125d0 + qq2*((-165.d0) &
               + qq2*(120.3125d0 + qq2*((-44.d0) + 6.5625d0*qq2))))))
          gacc = 0.5d0*(merge(mj21*acc1, mrinv3, in1) + merge(mj22*acc2, mrinv3, in2))
          gpot = 0.5d0*(merge(mj11*pot1, -mrinv1, in1) + merge(mj12*pot2, -mrinv1, in2))
          accx(l) = accx(l) + gacc*dx
          accy(l) = accy(l) + gacc*dy
          accz(l) = accz(l) + gacc*dz
          accp(l) = accp(l) + gpot
       end do
    end do
    sx = sx + (((accx(1) + accx(2)) + (accx(3) + accx(4))) + ((accx(5) + accx(6)) + (accx(7) + accx(8))))
    sy = sy + (((accy(1) + accy(2)) + (accy(3) + accy(4))) + ((accy(5) + accy(6)) + (accy(7) + accy(8))))
    sz = sz + (((accz(1) + accz(2)) + (accz(3) + accz(4))) + ((accz(5) + accz(6)) + (accz(7) + accz(8))))
    sp = sp + (((accp(1) + accp(2)) + (accp(3) + accp(4))) + ((accp(5) + accp(6)) + (accp(7) + accp(8))))
  end subroutine soft_loop

!     The Taylor coefficients of the force at the centre of the leaf from the nodes of the list m(:,1:10) = dx dy dz q0 qxx qxy qxz
!     qyy qyz qzz (the number a multiple of 8), 8 nodes at a time with the sums kept in 8 lanes.
!     (Adapted from Phantom (Price et al. 2018, PASA 35, e031), src/main/kdtree.F90, routine compute_M2L, after Dehnen 2002; GPLv3.)
!     fnode(1:3) the acceleration, (4:9) its derivatives xx xy xz yy yz zz, (10:19) its second derivatives
!     xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz, (20) the potential.
  subroutine m2l_loop(nmp, ld, m, fnode)
    integer, intent(in) :: nmp, ld
    real(dp), intent(in) :: m(ld,10)
    real(dp), intent(inout) :: fnode(lenf)
    integer :: jb, l, jj, k
    real(dp) :: dx, dy, dz, q0, qxx, qxy, qxz, qyy, qyz, qzz, dx2, dx3, dy2, dy3, dz2, dz3, r2, dr1
    real(dp) :: dr12, g0, g1, g2, g3, g2dx, g2dy, g2dz
    real(dp) :: d31, d32, d33, d34, d35, d36, d37, d38, d39, d310, d21, d22, d23, d24, d25, d26, d11, d12, d13
    real(dp) :: f(8,lenf)
    f = 0.d0
    do jb = 1, nmp, 8
!$omp simd private(jj,dx,dy,dz,q0,qxx,qxy,qxz,qyy,qyz,qzz,dx2,dx3,dy2,dy3,dz2,dz3,r2,dr1,dr12,g0,g1,g2,g3,g2dx,g2dy,g2dz, &
!$omp d31,d32,d33,d34,d35,d36,d37,d38,d39,d310,d21,d22,d23,d24,d25,d26,d11,d12,d13)
       do l = 1, 8
          jj = jb + l - 1
          dx = m(jj,1)
          dy = m(jj,2)
          dz = m(jj,3)
          q0 = m(jj,4)
          qxx = m(jj,5)
          qxy = m(jj,6)
          qxz = m(jj,7)
          qyy = m(jj,8)
          qyz = m(jj,9)
          qzz = m(jj,10)
          r2 = dx*dx + dy*dy + dz*dz
          dr1 = 1.d0/sqrt(r2)
          dr12 = dr1*dr1
          dx2 = dx*dx
          dx3 = dx*dx2
          dy2 = dy*dy
          dy3 = dy*dy2
          dz2 = dz*dz
          dz3 = dz*dz2
          g0 = -dr1
          g1 = dr12*g0
          g2 = -3.d0*dr12*g1
          g3 = -5.d0*dr12*g2
          g2dx = g2*dx
          g2dy = g2*dy
          g2dz = g2*dz
          d31 = 3.d0*g2dx + g3*dx3
          d32 = g2dy + g3*dx2*dy
          d33 = g2dz + g3*dx2*dz
          d34 = g2dx + g3*dy2*dx
          d35 = g3*dx*dy*dz
          d36 = g2dx + g3*dz2*dx
          d37 = 3.d0*g2dy + g3*dy3
          d38 = g2dz + g3*dy2*dz
          d39 = g2dy + g3*dz2*dy
          d310 = 3.d0*g2dz + g3*dz3
          d21 = g1 + g2*dx2
          d22 = g2dx*dy
          d23 = g2dx*dz
          d24 = g1 + g2*dy2
          d25 = g2dy*dz
          d26 = g1 + g2*dz2
          d11 = g1*dx
          d12 = g1*dy
          d13 = g1*dz
          f(l,1) = f(l,1) + (d11*q0 + 0.5d0*(d31*qxx + 2.d0*(d32*qxy + d33*qxz + d35*qyz) + d34*qyy + d36*qzz))
          f(l,2) = f(l,2) + (d12*q0 + 0.5d0*(d32*qxx + 2.d0*(d34*qxy + d35*qxz + d38*qyz) + d37*qyy + d39*qzz))
          f(l,3) = f(l,3) + (d13*q0 + 0.5d0*(d33*qxx + 2.d0*(d35*qxy + d36*qxz + d39*qyz) + d38*qyy + d310*qzz))
          f(l,4) = f(l,4) + d21*q0
          f(l,5) = f(l,5) + d22*q0
          f(l,6) = f(l,6) + d23*q0
          f(l,7) = f(l,7) + d24*q0
          f(l,8) = f(l,8) + d25*q0
          f(l,9) = f(l,9) + d26*q0
          f(l,10) = f(l,10) + d31*q0
          f(l,11) = f(l,11) + d32*q0
          f(l,12) = f(l,12) + d33*q0
          f(l,13) = f(l,13) + d34*q0
          f(l,14) = f(l,14) + d35*q0
          f(l,15) = f(l,15) + d36*q0
          f(l,16) = f(l,16) + d37*q0
          f(l,17) = f(l,17) + d38*q0
          f(l,18) = f(l,18) + d39*q0
          f(l,19) = f(l,19) + d310*q0
          f(l,20) = f(l,20) + g0*q0 - 0.5d0*(d21*qxx + d24*qyy + d26*qzz + 2*(d22*qxy + d23*qxz + d25*qyz))
       end do
    end do
    do k = 1, lenf
       fnode(k) = (((f(1,k) + f(2,k)) + (f(3,k) + f(4,k))) + ((f(5,k) + f(6,k)) + (f(7,k) + f(8,k))))
    end do
  end subroutine m2l_loop

!     ngravorder=4: one order more than m2l_loop (the octupole of the node, the gradient of the force of its quadrupole, the third derivatives of
!     the force of its mass).  m(:,1:17) = dx dy dz q0 qxx qxy qxz qyy qyz qzz and the third moments of third_free.  The tensors of the
!     derivatives of 1/r have no trace: of each one only the components with at most one z are kept.  f(1) is the sum of m/r, (2:4) its gradient,
!     the acceleration, (5:9) its second derivatives xx xy xz yy yz, (10:16) the third ones xxx xxy xxz xyy xyz yyy yyz, (17:25) the
!     fourth ones xxxx xxxy xxxz xxyy xxyz xyyy xyyz yyyy yyyz.  (m2l4_add of SPHgrav_lib2/grav_tree_gpu.cu has the same expressions.)
  subroutine m2l4_loop(nmp, ld, m, fnode)
    integer, intent(in) :: nmp, ld
    real(dp), intent(in) :: m(ld,17)
    real(dp), intent(out) :: fnode(lenf4)
    integer :: jb, l, jj, k
    real(dp) :: dx, dy, dz, q0, qxx, qxy, qxz, qyy, qyz, qzz, t, dr1, dr2, u3, u5, u7, u9, px, py, pz, s2, s3, wx, wy, wz
    real(dp) :: xx, yy, zz, xy, xz, yz, oxxx, oxxy, oxxz, oxyy, oxyz, oyyy, oyyz, oxzz, oyzz, ozzz
    real(dp) :: c1, h7, mu5, mu7, mu9, c2, e2, ax, ay, bx, by
    real(dp) :: f(8,lenf4)
    real(dp), parameter :: th = 1.d0/3.d0, sx = 1.d0/6.d0
    f = 0.d0
    do jb = 1, nmp, 8
!$omp simd private(jj,dx,dy,dz,q0,qxx,qxy,qxz,qyy,qyz,qzz,t,dr1,dr2,u3,u5,u7,u9,px,py,pz,s2,s3,wx,wy,wz,xx,yy,zz,xy,xz,yz, &
!$omp oxxx,oxxy,oxxz,oxyy,oxyz,oyyy,oyyz,oxzz,oyzz,ozzz,c1,h7,mu5,mu7,mu9,c2,e2,ax,ay,bx,by)
       do l = 1, 8
          jj = jb + l - 1
          dx = m(jj,1)
          dy = m(jj,2)
          dz = m(jj,3)
          q0 = m(jj,4)
          t = (m(jj,5) + m(jj,8) + m(jj,10))*th
          qxx = m(jj,5) - t
          qxy = m(jj,6)
          qxz = m(jj,7)
          qyy = m(jj,8) - t
          qyz = m(jj,9)
          qzz = m(jj,10) - t
          oxxx = m(jj,11)
          oxxy = m(jj,12)
          oxxz = m(jj,13)
          oxyy = m(jj,14)
          oxyz = m(jj,15)
          oyyy = m(jj,16)
          oyyz = m(jj,17)
          oxzz = -(oxxx + oxyy)
          oyzz = -(oxxy + oyyy)
          ozzz = -(oxxz + oyyz)
          xx = dx*dx
          yy = dy*dy
          zz = dz*dz
          xy = dx*dy
          xz = dx*dz
          yz = dy*dz
          dr1 = 1.d0/sqrt(xx + yy + zz)
          dr2 = dr1*dr1
          u3 = dr1*dr2
          u5 = 3.d0*u3*dr2
          u7 = 5.d0*u5*dr2
          u9 = 7.d0*u7*dr2
          px = qxx*dx + qxy*dy + qxz*dz
          py = qxy*dx + qyy*dy + qyz*dz
          pz = qxz*dx + qyz*dy + qzz*dz
          s2 = px*dx + py*dy + pz*dz
          wx = oxxx*xx + oxyy*yy + oxzz*zz + 2.d0*(oxxy*xy + oxxz*xz + oxyz*yz)
          wy = oxxy*xx + oyyy*yy + oyzz*zz + 2.d0*(oxyy*xy + oxyz*xz + oyyz*yz)
          wz = oxxz*xx + oyyz*yy + ozzz*zz + 2.d0*(oxyz*xy + oxzz*xz + oyzz*yz)
          s3 = wx*dx + wy*dy + wz*dz
          f(l,1) = f(l,1) + (q0*dr1 + 0.5d0*u5*s2 + sx*u7*s3)
          c1 = -(q0*u3 + 0.5d0*u7*s2 + sx*u9*s3)
          h7 = 0.5d0*u7
          f(l,2) = f(l,2) + (c1*dx + u5*px + h7*wx)
          f(l,3) = f(l,3) + (c1*dy + u5*py + h7*wy)
          f(l,4) = f(l,4) + (c1*dz + u5*pz + h7*wz)
          mu5 = q0*u5
          mu7 = q0*u7
          mu9 = q0*u9
          c2 = mu5 + 0.5d0*u9*s2
          e2 = q0*u3 + h7*s2
          f(l,5) = f(l,5) + (c2*xx - e2 - 2.d0*u7*dx*px + u5*qxx)
          f(l,6) = f(l,6) + (c2*xy - u7*(dx*py + dy*px) + u5*qxy)
          f(l,7) = f(l,7) + (c2*xz - u7*(dx*pz + dz*px) + u5*qxz)
          f(l,8) = f(l,8) + (c2*yy - e2 - 2.d0*u7*dy*py + u5*qyy)
          f(l,9) = f(l,9) + (c2*yz - u7*(dy*pz + dz*py) + u5*qyz)
          ax = mu5 - mu7*xx
          ay = mu5 - mu7*yy
          f(l,10) = f(l,10) + dx*(ax + 2.d0*mu5)
          f(l,11) = f(l,11) + dy*ax
          f(l,12) = f(l,12) + dz*ax
          f(l,13) = f(l,13) + dx*ay
          f(l,14) = f(l,14) - mu7*xy*dz
          f(l,15) = f(l,15) + dy*(ay + 2.d0*mu5)
          f(l,16) = f(l,16) + dz*ay
          bx = mu9*xx - mu7
          by = mu9*yy - mu7
          f(l,17) = f(l,17) + (xx*(bx - 5.d0*mu7) + 3.d0*mu5)
          f(l,18) = f(l,18) + xy*(bx - 2.d0*mu7)
          f(l,19) = f(l,19) + xz*(bx - 2.d0*mu7)
          f(l,20) = f(l,20) + (bx*yy - mu7*xx + mu5)
          f(l,21) = f(l,21) + yz*bx
          f(l,22) = f(l,22) + xy*(by - 2.d0*mu7)
          f(l,23) = f(l,23) + xz*by
          f(l,24) = f(l,24) + (yy*(by - 5.d0*mu7) + 3.d0*mu5)
          f(l,25) = f(l,25) + yz*(by - 2.d0*mu7)
       end do
    end do
    do k = 1, lenf4
       fnode(k) = (((f(1,k) + f(2,k)) + (f(3,k) + f(4,k))) + ((f(5,k) + f(6,k)) + (f(7,k) + f(8,k))))
    end do
  end subroutine m2l4_loop

!     The force and the potential at (x,y,z) from the centre of the leaf from the series of m2l4_loop
  pure subroutine expand4(f, x, y, z, fxi, fyi, fzi, poti)
    real(dp), intent(in) :: f(lenf4), x, y, z
    real(dp), intent(out) :: fxi, fyi, fzi, poti
    real(dp) :: axxx, axxy, axxz, axyy, axyz, ayyy, ayyz, bxx, bxy, bxz, byy, byz, cxx, cxy, cxz, cyy, cyz
    real(dp) :: gx, gy, gz, hx, hy, hz, ix, iy, iz
    real(dp), parameter :: sx = 1.d0/6.d0, tw = 1.d0/24.d0
    ! the fourth derivatives times the vector: a tensor of three indices without trace
    axxx = f(17)*x + f(18)*y + f(19)*z
    axxy = f(18)*x + f(20)*y + f(21)*z
    axxz = f(19)*x + f(21)*y - (f(17) + f(20))*z
    axyy = f(20)*x + f(22)*y + f(23)*z
    axyz = f(21)*x + f(23)*y - (f(18) + f(22))*z
    ayyy = f(22)*x + f(24)*y + f(25)*z
    ayyz = f(23)*x + f(25)*y - (f(20) + f(24))*z
    ! times the vector again, and the third derivatives times it: two indices
    bxx = axxx*x + axxy*y + axxz*z
    bxy = axxy*x + axyy*y + axyz*z
    bxz = axxz*x + axyz*y - (axxx + axyy)*z
    byy = axyy*x + ayyy*y + ayyz*z
    byz = axyz*x + ayyz*y - (axxy + ayyy)*z
    cxx = f(10)*x + f(11)*y + f(12)*z
    cxy = f(11)*x + f(13)*y + f(14)*z
    cxz = f(12)*x + f(14)*y - (f(10) + f(13))*z
    cyy = f(13)*x + f(15)*y + f(16)*z
    cyz = f(14)*x + f(16)*y - (f(11) + f(15))*z
    ! the terms of the acceleration of order 1, 2 and 3
    gx = f(5)*x + f(6)*y + f(7)*z
    gy = f(6)*x + f(8)*y + f(9)*z
    gz = f(7)*x + f(9)*y - (f(5) + f(8))*z
    hx = cxx*x + cxy*y + cxz*z
    hy = cxy*x + cyy*y + cyz*z
    hz = cxz*x + cyz*y - (cxx + cyy)*z
    ix = bxx*x + bxy*y + bxz*z
    iy = bxy*x + byy*y + byz*z
    iz = bxz*x + byz*y - (bxx + byy)*z
    fxi = f(2) + gx + 0.5d0*hx + sx*ix
    fyi = f(3) + gy + 0.5d0*hy + sx*iy
    fzi = f(4) + gz + 0.5d0*hz + sx*iz
    poti = -(f(1) + (x*(f(2) + 0.5d0*gx + sx*hx + tw*ix) + y*(f(3) + 0.5d0*gy + sx*hy + tw*iy) &
         + z*(f(4) + 0.5d0*gz + sx*hz + tw*iz)))
  end subroutine expand4

!     more room in the lists of thread it
  subroutine grow_m(it, need)
    integer, intent(in) :: it, need
    integer :: nc
    real(dp), allocatable :: t(:,:)
    nc = max(need, 2*wb(it)%capm)
    allocate (t(nc+8,size(wb(it)%mb,2)))
    t(1:wb(it)%capm,:) = wb(it)%mb(1:wb(it)%capm,:)
    call move_alloc(t, wb(it)%mb)
    wb(it)%capm = nc
  end subroutine grow_m

  subroutine grow_n(it, need)
    integer, intent(in) :: it, need
    integer :: nc
    real(dp), allocatable :: t(:,:)
    nc = max(need, 2*wb(it)%capn)
    allocate (t(nc+8,4))
    t(1:wb(it)%capn,:) = wb(it)%nb(1:wb(it)%capn,:)
    call move_alloc(t, wb(it)%nb)
    wb(it)%capn = nc
  end subroutine grow_n

!     the list c, and the list of the pairs inside a softening, which is never longer than c
  subroutine grow_c(it, need)
    integer, intent(in) :: it, need
    integer :: nc
    real(dp), allocatable :: t(:,:)
    integer, allocatable :: ti(:)
    nc = max(need, 2*wb(it)%capc)
    allocate (t(nc+8,8))
    t(1:wb(it)%capc,:) = wb(it)%cb(1:wb(it)%capc,:)
    call move_alloc(t, wb(it)%cb)
    allocate (ti(nc+8))
    ti(1:wb(it)%capc) = wb(it)%ci(1:wb(it)%capc)
    call move_alloc(ti, wb(it)%ci)
    deallocate (wb(it)%sb, wb(it)%si)
    allocate (wb(it)%sb(nc+8,6), wb(it)%si(nc+8))
    wb(it)%capc = nc
  end subroutine grow_c

!     The force and the potential at (dx,dy,dz) from the centre of the leaf from the Taylor series of the force
!     (adapted from Phantom, src/main/kdtree.F90, routine expand_fgrav_in_taylor_series; GPLv3).  The potential is the integral
!     of the series: Phantom's expression for it has a coefficient 1/2 where the cubic term has 1/6.
  pure subroutine expand_taylor(f, dx, dy, dz, fxi, fyi, fzi, poti)
    real(dp), intent(in) :: f(lenf), dx, dy, dz
    real(dp), intent(out) :: fxi, fyi, fzi, poti
    real(dp) :: fx0, fy0, fz0, dfxx, dfxy, dfxz, dfyy, dfyz, dfzz
    real(dp) :: d2fxxx, d2fxxy, d2fxxz, d2fxyy, d2fxyz, d2fxzz, d2fyyy, d2fyyz, d2fyzz, d2fzzz
    real(dp) :: ux, uy, uz, t3
    fx0 = f(1)
    fy0 = f(2)
    fz0 = f(3)
    dfxx = f(4)
    dfxy = f(5)
    dfxz = f(6)
    dfyy = f(7)
    dfyz = f(8)
    dfzz = f(9)
    d2fxxx = f(10)
    d2fxxy = f(11)
    d2fxxz = f(12)
    d2fxyy = f(13)
    d2fxyz = f(14)
    d2fxzz = f(15)
    d2fyyy = f(16)
    d2fyyz = f(17)
    d2fyzz = f(18)
    d2fzzz = f(19)
    ! u_i = (dx . H_i)(dx) / 2, the second order term of component i
    ux = 0.5d0*(dx*(dx*d2fxxx + dy*d2fxxy + dz*d2fxxz) + dy*(dx*d2fxxy + dy*d2fxyy + dz*d2fxyz) &
         + dz*(dx*d2fxxz + dy*d2fxyz + dz*d2fxzz))
    uy = 0.5d0*(dx*(dx*d2fxxy + dy*d2fxyy + dz*d2fxyz) + dy*(dx*d2fxyy + dy*d2fyyy + dz*d2fyyz) &
         + dz*(dx*d2fxyz + dy*d2fyyz + dz*d2fyzz))
    uz = 0.5d0*(dx*(dx*d2fxxz + dy*d2fxyz + dz*d2fxzz) + dy*(dx*d2fxyz + dy*d2fyyz + dz*d2fyzz) &
         + dz*(dx*d2fxzz + dy*d2fyzz + dz*d2fzzz))
    fxi = fx0 + dx*dfxx + dy*dfxy + dz*dfxz + ux
    fyi = fy0 + dx*dfxy + dy*dfyy + dz*dfyz + uy
    fzi = fz0 + dx*dfxz + dy*dfyz + dz*dfzz + uz
    ! phi = phi0 - f0.d - (1/2) d.J.d - (1/6) H d d d
    t3 = dx*ux + dy*uy + dz*uz
    poti = f(20) - (fx0*dx + fy0*dy + fz0*dz) &
         - 0.5d0*(dx*(dx*dfxx + dy*dfxy + dz*dfxz) + dy*(dx*dfxy + dy*dfyy + dz*dfyz) + dz*(dx*dfxz + dy*dfyz + dz*dfzz)) &
         - t3/3.d0
  end subroutine expand_taylor

!     The integration on the device (gpusph.f90, gi_*), at the start of a step: whether this step's tree has to send the order of its particles to the device, and the count of the
!     visits queued so far.
  subroutine gt_int_mark_m(send)
    logical, intent(in) :: send
    gt_ginv_send = send
    gt_visits_mark = gt_visits
  end subroutine gt_int_mark_m

!     At the end of a step: ok=1 if the visit of this step (one, since gt_int_mark_m) was for all the n particles and has been collected, and its order of the particles is the one the
!     device holds, so that the device can add the gravity to the accelerations itself.
  subroutine gt_int_ok_m(n, ok)
    integer, intent(in) :: n
    integer, intent(out) :: ok
    ok = 0
    if (gt_pend .or. .not. (ginv_ok .or. gt_noinv)) return
    if (ps_n /= n .or. ps_ilow /= 1 .or. ps_ihigh /= n .or. ps_nwork <= 0) return
    if (gt_visits /= gt_visits_mark + 1) return
    ok = 1
  end subroutine gt_int_ok_m

!     Before the forces: ok=1 if the visit of this step has been queued on the gpus (and not collected: the device waits for its second pass) for all the n particles, with the order
!     of its particles in tree order the one the device holds.
  subroutine gt_int_early_ok_m(n, ok)
    integer, intent(in) :: n
    integer, intent(out) :: ok
    ok = 0
    if (.not. gt_pend .or. .not. (ginv_ok .or. gt_noinv)) return
    if (ps_n /= n .or. ps_ilow /= 1 .or. ps_ihigh /= n .or. ps_nwork <= 0) return
    if (gt_visits /= gt_visits_mark + 1) return
    ok = 1
  end subroutine gt_int_early_ok_m

end module gravtree

!***********************************************************************
!     The call from the fixed-form code: the gravity of the particles ngrav_lower..ngrav_upper of this rank in gx, gy, gz, grpot,
!     as lasthalf_grav_forces gives them for the gpu.  Used when ngravtree=1 (the visit on the cpus) and 2 (the visit on the gpus).
!***********************************************************************
subroutine tree_grav_forces(ntot_in, gxo, gyo, gzo, grpoto)
  use gravtree
  include 'starsmasher.h'
  integer ntot_in
  real*8 gxo(ntot_in), gyo(ntot_in), gzo(ntot_in), grpoto(ntot_in)
  logical blk
  if (gt_pend) then
     ! the visit was queued by tree_gpu_start
     call gt_finish(ntot_in, gxo, gyo, gzo, grpoto)
     return
  end if
  blk = (nblock.eq.1)
  if (blk) blk = (count(actblk(1:ntot_in)).lt.ntot_in)
  gt_gpu = (ngravtree.eq.2)
  call gt_forces(ntot_in, x, y, z, am, hp, u, actblk, blk, ngrav_lower, ngrav_upper, nkernel, treeacc, nleafgrav, &
       gxo, gyo, gzo, grpoto)
  return
end subroutine tree_grav_forces

!***********************************************************************
!     The tree of the gravity and the buffers of its visit, but for what comes from the smoothing lengths, made while the gpus solve them
!     (gpusph_work in gpusph.f90); the particles must not move before tree_gpu_start, which finds it made.
!***********************************************************************
subroutine tree_early_struct(half)
  use gravtree
  include 'starsmasher.h'
  logical blk, half
  if (ngravtree.ne.2 .or. ngravoverlap.eq.0) return
  if (myrank.ge.ngravprocs) return
  blk = (nblock.eq.1)
  if (blk) blk = (count(actblk(1:ntot)).lt.ntot)
  gt_devtree = (ngravdevtree.eq.1)
  call gt_early(ntot, x, y, z, am, u, actblk, blk, ngrav_lower, ngrav_upper, nleafgrav, half)
  return
end subroutine tree_early_struct

!***********************************************************************
!     ngravtree=2 with ngravoverlap=1, to be called where the direct sum on the gpus is started (gravforce): the tree is made
!     and the
!     visit queued on the gpus; grav_collect finishes it.
!***********************************************************************
subroutine tree_gpu_start
  use gravtree
  include 'starsmasher.h'
  logical blk
  if (ngravtree.ne.2 .or. ngravoverlap.eq.0) return
  if (myrank.ge.ngravprocs) return
  blk = (nblock.eq.1)
  if (blk) blk = (count(actblk(1:ntot)).lt.ntot)
  gt_devtree = (ngravdevtree.eq.1)
  call gt_start(ntot, x, y, z, am, hp, u, actblk, blk, ngrav_lower, ngrav_upper, nkernel, treeacc, nleafgrav)
  return
end subroutine tree_gpu_start

!***********************************************************************
!     The gravity of the particles ngrav_lower..ngrav_upper of this rank, to be called where the gpu's is collected
!     (lasthalf_grav_forces): from the tree when ngravtree=1 or 2, from the library of the gpu otherwise.
!***********************************************************************
subroutine grav_collect(ntot_in, gxo, gyo, gzo, grpoto)
  include 'starsmasher.h'
  integer ntot_in
  real*8 gxo(ntot_in), gyo(ntot_in), gzo(ntot_in), grpoto(ntot_in)
  if (ngravtree.ne.0) then
     call tree_grav_forces(ntot_in, gxo, gyo, gzo, grpoto)
  else
     call lasthalf_grav_forces(ntot_in, gxo, gyo, gzo, grpoto)
  end if
  return
end subroutine grav_collect

!***********************************************************************
!     The integration on the device (gpusph.f90, gi_*): the calls of the fixed-form code (see gt_int_mark_m and gt_int_ok_m)
!***********************************************************************
subroutine gt_int_mark(send)
  use gravtree
  logical send
  call gt_int_mark_m(send)
  return
end subroutine gt_int_mark

subroutine gt_int_ok(n, ok)
  use gravtree
  integer n, ok
  call gt_int_ok_m(n, ok)
  return
end subroutine gt_int_ok

!     the end of a visit whose results the device gives to the cpus by itself (gpusph_dend in gpusph.f90), and the results of one that was done again
subroutine gt_visit_end(again)
  use gravtree
  logical again
  call gpu_visit_end(again)
  return
end subroutine gt_visit_end

subroutine gt_visit_take(gxo, gyo, gzo, grpoto)
  use gravtree
  real*8 gxo(*), gyo(*), gzo(*), grpoto(*)
  call gpu_visit_take(gxo, gyo, gzo, grpoto)
  return
end subroutine gt_visit_take

subroutine gt_int_early_ok(n, ok)
  use gravtree
  integer n, ok
  call gt_int_early_ok_m(n, ok)
  return
end subroutine gt_int_early_ok

!***********************************************************************
!     ngravrebuild>1 (see make_tree_struct): the calls of the fixed-form code.  gt_step_begin: at the start of the forces of a step of advance
!     (every rank: rank 0 knows whether the checkpoint was written, and tells the others); gt_step_end: when the gravity of the step is collected;
!     gt_dumped: checkpt (output.f) wrote the checkpoint; gt_report: the counts, for the log at the end of a run.
!***********************************************************************
subroutine gt_step_begin
  use gravtree
  use gravrate_mod, only: gr_begin,gr_e2,gr_g2
  include 'starsmasher.h'
  include 'mpif.h'
  logical dumped
  integer idump,ierr
  real*8 esum(2)
  call gt_dumped_take_m(dumped)
  if ((ngravrebuild.gt.1 .or. ngravevery.gt.1) .and. nprocs.gt.1) then
     idump=0
     if (dumped) idump=1
     call mpi_bcast(idump,1,mpi_integer,0,mpi_comm_world,ierr)
     dumped=(idump.ne.0)
  end if
  if (ngravevery.gt.1 .and. nprocs.gt.1) then
     ! (the ranks that do no gravity have no sums; every rank decides the same)
     esum(1)=gr_e2
     esum(2)=gr_g2
     call mpi_allreduce(mpi_in_place,esum,2,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
     gr_e2=esum(1)
     gr_g2=esum(2)
  end if
  call gr_begin(ngravevery,gravevtol,ntot,t,dumped,mod(nit,nitch).eq.0)
  call gt_step_begin_m(ngravrebuild,dumped)
  call gt_order_say(.true.)
  return
end subroutine gt_step_begin

subroutine gt_step_end
  use gravtree
  use gravrate_mod, only: gr_end
  call gr_end
  call gt_step_end_m()
  call gt_order_say(.false.)
  return
end subroutine gt_step_end

!     In this run the device makes the tree of the gravity in every step of advance (ngravdevtree=1; with ngpusph and one device)
logical function gt_devorder()
  include 'starsmasher.h'
  gt_devorder = ngravdevtree.eq.1 .and. ngravtree.eq.2 .and. ngravoverlap.ne.0 .and. ngr.ne.0 .and. nprocs.eq.1 .and. nblock.eq.0
  return
end function gt_devorder

!     The structure of that tree is the order of the particles along the curve, in which the device searches the neighbours too: with ngravrebuild>1 it is that order that is made in some of the
!     steps and held in the others (Order in sph_gpu.cu).  Their number tells which ones make it: the first one after a checkpoint (written every nitch steps, output.f) and every ngravrebuild-th
!     from there.  So a run that goes on and one that starts from the file make it in the same steps, and the device can be told of the next step, which it begins before this one is over (gi_go in
!     gpusph.f90).  instep: the forces of a step of advance begin; else they are over, and the forces that somebody asks for before the next step make an order of their own
subroutine gt_order_say(instep)
  include 'starsmasher.h'
  logical, intent(in) :: instep
  logical, external :: gt_devorder
  integer step, next
  if (ngpusph.eq.0) return
  step = -1
  if (instep) step = 0
  next = 0
  if (ngravrebuild.gt.1) then
     if (gt_devorder()) then
        if (instep .and. mod(mod(nit-1,nitch),ngravrebuild).ne.0) step = 1
        if (mod(mod(nit,nitch),ngravrebuild).ne.0) next = 1
     end if
  end if
  call gpu_sph_order(step,next)
  return
end subroutine gt_order_say

subroutine gt_dumped
  use gravtree
  call gt_dumped_m()
  return
end subroutine gt_dumped

!     The order of the expansion of the far field of the tree (ngravorder): called by init after the input is read
subroutine gt_order(k, theta, nleaf, nnb)
  use gravtree, only: gt_o4, maxnear4
  implicit none
  integer, intent(in) :: k, nleaf, nnb
  real*8, intent(in) :: theta
  real*8 :: s, r
  gt_o4 = k == 4
  ! The leaves with more than 224 near leaves are divided (the list of the kernel holds 256).  Not where 224 is less than about
  ! twice the near leaves of a leaf of normal size, because most leaves would be divided then, which is slow.  In units of the
  ! distance between the particles, s is the size of the leaf, 2.1*(nnb/23)**(1/3) the softening length 2h, and r the distance at
  ! which a node like it is far enough
  s = 2.2d0*(nleaf/24.d0)**(1.d0/3.d0)
  r = max(2*s + 2.1d0*(nnb/23.d0)**(1.d0/3.d0), 2*s/max(theta, 1.d-2))
  maxnear4 = 0
  if (gt_o4 .and. 190*(r/7.33d0)**3*24.d0/nleaf <= 224.d0) maxnear4 = 224
end subroutine gt_order

subroutine gt_report_dev(ndt)
  use gravtree
  integer ndt
  ndt = gt_ndt
  return
end subroutine gt_report_dev

subroutine gt_report(nbuilt,nreused,nvisit,ndev)
  use gravtree
  integer nbuilt,nreused,nvisit,ndev
  call gt_report_m(nbuilt,nreused,nvisit,ndev)
  return
end subroutine gt_report
