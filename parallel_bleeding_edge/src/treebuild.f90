!***********************************************************************
!     Parallel build of a binary k-d tree over points in three dimensions.
!
!     The kd tree of the neighbour search (kdtree2.f90) and the tree of the
!     gravity (gravtree.f90) are both made here.  The tree is returned as
!     arrays of nodes (struct of arrays), and the points as a permutation
!     and a copy of their positions in tree order, so that the points of
!     a node are the consecutive elements l..u of these.
!
!     A node is split along the dimension of its largest extent, at the mean
!     of the coordinate (rule 1, as kdtree2 always did) or at the middle of
!     the box (rule 2, as the gravity tree of Phantom); the points with a
!     coordinate not above the cut go to the left child.  A node with
!     leafmax points or fewer is a leaf.
!
!     How it is done, in the manner of build_top_parallel of Phantom (Price
!     et al. 2018, PASA 35, e031, src/main/kdtree.F90): the big nodes are
!     divided level by level, all the threads working on all the nodes of
!     a level.  The points of a node are cut into chunks of tbchunk points
!     (a fixed size: not a function of the number of threads), each chunk
!     counts its points on the left, and then writes them, in their old
!     order, into the other one of two buffers, at places that follow from
!     the counts of the chunks before it.  The bounding box and the sums of
!     the coordinates of the two halves are taken by the chunk that wrote
!     them, on data still in its cache, and added in the order of the
!     chunks.  The nodes that have fewer than tbtopmin points are built each
!     by one thread, in place, as a task of a dynamic loop.  Neither the
!     chunks nor the order of the additions depend on the number of threads,
!     so the tree is the same for any number of them.
!
!     The coordinates are carried along with the permutation, so that every
!     level reads and writes consecutive memory, and the positions in tree
!     order (what kdtree2 calls rearranged_data) come out of the build
!     itself instead of from a gather at the end.
!
!     Node numbers.  The nodes made while the big ones are divided are
!     numbered 1..ntop in order of creation (the root is 1, a node comes
!     before its children).  The nodes of a small subtree are numbered from
!     a base of its own, sub_base(j)+1..sub_base(j)+sub_used(j), parent
!     before children; the root of the subtree is one of the first ntop.
!     The bases are laid out in the order of the subtrees (2 numbers per
!     point of the subtree are kept for it) so the numbering is the same
!     whatever the threads do.  A pass from the bottom of the tree to the top
!     is a loop over the subtrees (each backwards over its numbers, then its
!     root) followed by a backwards loop over 1..ntop.
!***********************************************************************
module treebuild
!$ use omp_lib
  implicit none
  private
  public :: tbwork, tb_build, tb_left, tb_rest, tb_noxyz
  integer, parameter :: dp = kind(1.d0)
  ! points per chunk of the parallel passes over the big nodes
  integer, parameter :: tbchunk = 2048
  ! a node of this many points or more is divided by all the threads; the smaller ones are subtrees
  integer, parameter :: tbtopmin = 2048
  ! points of a brick (see top_bricks)
  integer, parameter :: tbbrick = 32

  type tbwork
     integer :: n = 0, ncap = 0
     ! nodes used: 1..ntop and the ranges of the subtrees
     integer :: ntop = 0, nsub = 0, nidmax = 0
     ! the last subtree given to a thread, and whether the threads are to take no more of them (see subtrees)
     integer :: next = 0, halt = 0
     ! l..u: the points of the node; lc, rc: the children (0 for a leaf); cdim: the dimension of the cut (0 for a leaf)
     integer, allocatable :: nl(:), nu(:), lc(:), rc(:), cdim(:)
     ! bounding box of the points of the node
     real(dp), allocatable :: lo(:,:), hi(:,:)
     ! the subtrees: root, base of the numbers of the other nodes, how many of them are used
     ! (sub_buf: where its points are, 0 pos_out, 1 posb, 2 still to be copied to pos_out by the numbers of ind_out)
     integer, allocatable :: sub_id(:), sub_base(:), sub_used(:), sub_buf(:)
     real(dp), allocatable :: sub_lo(:,:), sub_hi(:,:), sub_sm(:,:)
     ! the second buffer
     integer, allocatable :: indb(:)
     ! the points of a chunk that go to the left (from the first place of the chunk up) and to the right (from the last one down), see chunk_count
     integer, allocatable :: pl(:)
     real(dp), allocatable :: posb(:,:)
     ! lists of the big nodes of a level (current and next) and their chunks
     integer, allocatable :: wk_id(:), wk_l(:), wk_u(:), wk_c(:), wk_chf(:), wk_nch(:)
     real(dp), allocatable :: wk_cv(:), wk_lo(:,:), wk_hi(:,:), wk_sm(:,:)
     integer, allocatable :: nx_id(:), nx_l(:), nx_u(:)
     real(dp), allocatable :: nx_lo(:,:), nx_hi(:,:), nx_sm(:,:)
     integer, allocatable :: ch_k(:), ch_a(:), ch_b(:), ch_cnt(:)
     real(dp), allocatable :: ch_st(:,:)
     ! top_bricks: the points and their numbers in the order of the bricks; the bricks (first point, how many, node); what each thread found of
     ! the two halves of a node; the node of the next level (or minus the subtree) of each half; the subtree of each point; counts per thread
     integer :: nbk = 0, nthr = 0
     real(dp), allocatable :: bpos(:,:), blo(:,:), bhi(:,:), ac(:,:,:)
     integer, allocatable :: bind(:), bf(:), bn(:), bk(:), map(:), lab(:), tcnt(:,:)
  end type tbwork

  abstract interface
     logical function tbstop()
     end function tbstop
     subroutine tbafter(w, j, ind, pos)
       import :: tbwork, dp
       type(tbwork), intent(in), target :: w
       integer, intent(in) :: j, ind(*)
       real(dp), intent(in) :: pos(3,*)
     end subroutine tbafter
  end interface

contains

!     true if tb_build with this hint takes the points from x, y and z and does not read xyz (rule 2)
  logical function tb_noxyz(n, hint)
    integer, intent(in) :: n
    logical, intent(in) :: hint
    tb_noxyz = hint .and. n >= 4*tbtopmin
  end function tb_noxyz

!     make the arrays of w big enough for n points
  subroutine tb_reserve(w, n)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: n
    integer :: ncap, nwk, nch, nsb
    ncap = 2*n + 4*(n/tbtopmin) + 64
    nwk = n/tbtopmin + 8
    nch = n/tbchunk + 2*nwk + 8
    nsb = 4*(n/tbtopmin) + 16
    if (w%ncap >= ncap .and. w%n >= n) return
    ! the part of the nodes that is not used is never touched, so the memory costs nothing until it is
    if (allocated(w%nl)) deallocate (w%nl, w%nu, w%lc, w%rc, w%cdim, w%lo, w%hi, w%sub_id, w%sub_base, w%sub_used, w%sub_buf, &
         w%sub_lo, w%sub_hi, w%sub_sm, w%indb, w%pl, w%posb, w%wk_id, w%wk_l, w%wk_u, w%wk_c, w%wk_chf, w%wk_nch, w%wk_cv, &
         w%wk_lo, w%wk_hi, w%wk_sm, w%nx_id, w%nx_l, w%nx_u, w%nx_lo, w%nx_hi, w%nx_sm, w%ch_k, w%ch_a, w%ch_b, w%ch_cnt, w%ch_st)
    allocate (w%nl(ncap), w%nu(ncap), w%lc(ncap), w%rc(ncap), w%cdim(ncap), w%lo(3,ncap), w%hi(3,ncap))
    allocate (w%sub_id(nsb), w%sub_base(nsb), w%sub_used(nsb), w%sub_buf(nsb), w%sub_lo(3,nsb), w%sub_hi(3,nsb), w%sub_sm(3,nsb))
    allocate (w%indb(n), w%pl(n), w%posb(3,n))
    allocate (w%wk_id(nwk), w%wk_l(nwk), w%wk_u(nwk), w%wk_c(nwk), w%wk_chf(nwk), w%wk_nch(nwk), w%wk_cv(nwk), &
         w%wk_lo(3,nwk), w%wk_hi(3,nwk), w%wk_sm(3,nwk))
    allocate (w%nx_id(nwk), w%nx_l(nwk), w%nx_u(nwk), w%nx_lo(3,nwk), w%nx_hi(3,nwk), w%nx_sm(3,nwk))
    allocate (w%ch_k(nch), w%ch_a(nch), w%ch_b(nch), w%ch_cnt(nch), w%ch_st(18,nch))
    w%ncap = ncap
    w%n = n
  end subroutine tb_reserve

!     Build the tree of the n points xyz(:,1:n).  ind_out gets the permutation (the point at place i of the tree
!     is xyz(:,ind_out(i))) and pos_out their positions in that order.
!     stop: a function that the first thread asks between a subtree and the next.  Once it says yes the subtrees not begun are left, tb_left is true and
!     nothing of w, ind_out and pos_out may be used until tb_rest has made them.  The tree is the same: a subtree depends on its own points only.
!     hint: ind_out holds on entry some permutation of 1..n, better if points that are near in it are near in space (the one that the last call
!     gave, when the points have moved little).  It is used to find the big nodes sooner (see top_bricks, for rule 2) and changes nothing of the tree.
!     after: what the caller does with a subtree as soon as it is made, on the thread that made it, which has its points in its cache: after(w,j,ind,pos)
!     is called when the nodes of subtree j and what ind and pos (ind_out and pos_out) hold of its points are final (and with j=0 once, by one thread, before the first of them, when
!     the numbers of the nodes that will be used are known: nidmax).
  subroutine tb_build(w, n, xyz, ind_out, pos_out, leafmax, rule, stop, hint, after, x, y, z)
    type(tbwork), intent(inout), target :: w
    integer, intent(in) :: n, leafmax, rule
    real(dp), intent(in) :: xyz(3,n)
    integer, intent(inout) :: ind_out(n)
    real(dp), intent(inout) :: pos_out(3,n)
    procedure(tbstop), optional :: stop
    logical, intent(in), optional :: hint
    procedure(tbafter), optional :: after
    real(dp), intent(in), optional :: x(*), y(*), z(*)
    integer :: nthr, nwk, nnx, nch, nid, nsub, src, nrootch
    integer :: ic, k, a, b, ntot, nl, offl, kl, kr, cntl, cntr, jj
    integer :: lcid, rcid
    real(dp) :: slo(3), shi(3), ssm(3), lolo(3), lohi(3), losm(3), rolo(3), rohi(3), rosm(3)

    call tb_reserve(w, n)
    nthr = 1
!$  if (.not. omp_in_parallel() .and. n >= 4*tbtopmin) nthr = omp_get_max_threads()
    if (present(hint)) then
       if (rule == 2 .and. tb_noxyz(n, hint)) then
          call top_bricks(w, n, xyz, ind_out, leafmax, nthr, x, y, z)
          if (present(after)) call after(w, 0, ind_out, pos_out)
!$omp parallel default(shared) num_threads(nthr)
          call subtrees(w, leafmax, rule, xyz, ind_out, pos_out, stop, after, x, y, z)
!$omp end parallel
          return
       end if
    end if
    nrootch = (n + tbchunk - 1)/tbchunk
    nwk = 0
    nnx = 0
    nch = 0
    nsub = 0
    nid = 1
    src = 1

!$omp parallel default(shared) num_threads(nthr) &
!$omp private(ic,k,a,b,ntot,nl,offl,kl,kr,cntl,cntr,jj,lcid,rcid,slo,shi,ssm,lolo,lohi,losm,rolo,rohi,rosm)

!     the root: copy the points into the second buffer and take their box and sums, chunk by chunk
!$omp do schedule(static)
    do ic = 1, nrootch
       a = (ic - 1)*tbchunk + 1
       b = min(n, ic*tbchunk)
       call copy_stats(xyz, w%posb, w%indb, a, b, w%ch_st(1:9,ic))
    end do
!$omp end do

!$omp single
    call combine(w%ch_st(1:9,1:nrootch), nrootch, slo, shi, ssm)
    w%nl(1) = 1
    w%nu(1) = n
    w%lo(:,1) = slo
    w%hi(:,1) = shi
    w%lc(1) = 0
    w%rc(1) = 0
    w%cdim(1) = 0
    if (n >= tbtopmin) then
       nwk = 1
       w%wk_id(1) = 1
       w%wk_l(1) = 1
       w%wk_u(1) = n
       w%wk_lo(:,1) = slo
       w%wk_hi(:,1) = shi
       w%wk_sm(:,1) = ssm
    else
       nsub = 1
       w%sub_id(1) = 1
       w%sub_buf(1) = 1
       w%sub_lo(:,1) = slo
       w%sub_hi(:,1) = shi
       w%sub_sm(:,1) = ssm
    end if
    call level_setup(w, nwk, nch, leafmax, rule)
!$omp end single

!     the big nodes, a level at a time
    do while (nwk > 0)
!$omp do schedule(static)
       do ic = 1, nch
          k = w%ch_k(ic)
          if (w%wk_c(k) == 0) then
             w%ch_cnt(ic) = 0
          else if (src == 1) then
             call chunk_count(w%posb, w%ch_a(ic), w%ch_b(ic), w%wk_c(k), w%wk_cv(k), w%pl, w%ch_cnt(ic))
          else
             call chunk_count(pos_out, w%ch_a(ic), w%ch_b(ic), w%wk_c(k), w%wk_cv(k), w%pl, w%ch_cnt(ic))
          end if
       end do
!$omp end do

!$omp do schedule(static)
       do ic = 1, nch
          k = w%ch_k(ic)
          if (w%wk_c(k) == 0) cycle
          a = w%ch_a(ic)
          b = w%ch_b(ic)
          ! the points on the left in the chunks before this one, and in the whole node
          offl = 0
          nl = 0
          do jj = w%wk_chf(k), w%wk_chf(k) + w%wk_nch(k) - 1
             if (jj < ic) offl = offl + w%ch_cnt(jj)
             nl = nl + w%ch_cnt(jj)
          end do
          ntot = w%wk_u(k) - w%wk_l(k) + 1
          if (nl == 0 .or. nl == ntot) cycle
          kl = w%wk_l(k) + offl
          kr = w%wk_l(k) + nl + (a - w%wk_l(k) - offl)
          cntl = w%ch_cnt(ic)
          cntr = b - a + 1 - cntl
          if (src == 1) then
             call chunk_move(w%posb, w%indb, pos_out, ind_out, a, b, w%pl, cntl, kl, kr)
             call stats(pos_out, kl, kl + cntl - 1, w%ch_st(1:9,ic), rule == 1)
             call stats(pos_out, kr, kr + cntr - 1, w%ch_st(10:18,ic), rule == 1)
          else
             call chunk_move(pos_out, ind_out, w%posb, w%indb, a, b, w%pl, cntl, kl, kr)
             call stats(w%posb, kl, kl + cntl - 1, w%ch_st(1:9,ic), rule == 1)
             call stats(w%posb, kr, kr + cntr - 1, w%ch_st(10:18,ic), rule == 1)
          end if
       end do
!$omp end do

!$omp single
!      the nodes of the level are done: make their children, and the lists of the next level
       nnx = 0
       do k = 1, nwk
          ntot = w%wk_u(k) - w%wk_l(k) + 1
          nl = 0
          do jj = w%wk_chf(k), w%wk_chf(k) + w%wk_nch(k) - 1
             nl = nl + w%ch_cnt(jj)
          end do
          if (w%wk_c(k) == 0 .or. nl == 0 .or. nl == ntot) then
             call undivided(w, k, src, nsub)
             cycle
          end if
          ! boxes and sums of the two halves, added in the order of the chunks
          call combine_lr(w%ch_st(:,w%wk_chf(k):w%wk_chf(k)+w%wk_nch(k)-1), w%wk_nch(k), lolo, lohi, losm, rolo, rohi, rosm)
          call divided(w, k, nl, lolo, lohi, losm, rolo, rohi, rosm, 1 - src, nid, nsub, nnx, lcid, rcid)
       end do
       call next_level(w, nnx, nwk)
       src = 1 - src
       call level_setup(w, nwk, nch, leafmax, rule)
!$omp end single
    end do

!$omp single
    call number_subs(w, nid, nsub, leafmax)
    if (present(after)) call after(w, 0, ind_out, pos_out)
!$omp end single

    call subtrees(w, leafmax, rule, xyz, ind_out, pos_out, stop, after)
!$omp end parallel
  end subroutine tb_build

!     node k of the level cannot be divided (the points are all the same, or the cut is at an end): a leaf holding them all, where they are
!     (in the buffer buf)
  subroutine undivided(w, k, buf, nsub)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: k, buf
    integer, intent(inout) :: nsub
    call grow_subs(w, nsub + 1, nsub)
    nsub = nsub + 1
    w%sub_id(nsub) = w%wk_id(k)
    w%sub_buf(nsub) = buf
    w%sub_lo(:,nsub) = w%wk_lo(:,k)
    w%sub_hi(:,nsub) = w%wk_hi(:,k)
    w%sub_sm(:,nsub) = w%wk_sm(:,k)
    w%cdim(w%wk_id(k)) = -1
  end subroutine undivided

!     the two children of node k of the level, of which the first has nl points; l.. and r.. are their boxes and sums, buf the buffer where their points
!     are.  Each is put in the list of the next level (lcode, rcode: its place there) or in the one of the subtrees (minus its place).
  subroutine divided(w, k, nl, lolo, lohi, losm, rolo, rohi, rosm, buf, nid, nsub, nnx, lcode, rcode)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: k, nl, buf
    real(dp), intent(in) :: lolo(3), lohi(3), losm(3), rolo(3), rohi(3), rosm(3)
    integer, intent(inout) :: nid, nsub, nnx
    integer, intent(out) :: lcode, rcode
    integer :: lcid, rcid
    call grow_nodes(w, nid + 2, nid)
    lcid = nid + 1
    rcid = nid + 2
    nid = nid + 2
    w%lc(w%wk_id(k)) = lcid
    w%rc(w%wk_id(k)) = rcid
    w%cdim(w%wk_id(k)) = w%wk_c(k)
    call child(w, lcid, w%wk_l(k), w%wk_l(k) + nl - 1, lolo, lohi, losm, buf, nsub, nnx, lcode)
    call child(w, rcid, w%wk_l(k) + nl, w%wk_u(k), rolo, rohi, rosm, buf, nsub, nnx, rcode)
  end subroutine divided

  subroutine child(w, id, l, u, lo, hi, sm, buf, nsub, nnx, code)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: id, l, u, buf
    real(dp), intent(in) :: lo(3), hi(3), sm(3)
    integer, intent(inout) :: nsub, nnx
    integer, intent(out) :: code
    w%nl(id) = l
    w%nu(id) = u
    w%lo(:,id) = lo
    w%hi(:,id) = hi
    w%lc(id) = 0
    w%rc(id) = 0
    w%cdim(id) = 0
    if (u - l + 1 >= tbtopmin) then
       nnx = nnx + 1
       w%nx_id(nnx) = id
       w%nx_l(nnx) = l
       w%nx_u(nnx) = u
       w%nx_lo(:,nnx) = lo
       w%nx_hi(:,nnx) = hi
       w%nx_sm(:,nnx) = sm
       code = nnx
    else
       call grow_subs(w, nsub + 1, nsub)
       nsub = nsub + 1
       w%sub_id(nsub) = id
       w%sub_buf(nsub) = buf
       w%sub_lo(:,nsub) = lo
       w%sub_hi(:,nsub) = hi
       w%sub_sm(:,nsub) = sm
       code = -nsub
    end if
  end subroutine child

!     the list of the next level becomes the one of the level
  subroutine next_level(w, nnx, nwk)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: nnx
    integer, intent(out) :: nwk
    integer :: k
    nwk = nnx
    do k = 1, nwk
       w%wk_id(k) = w%nx_id(k)
       w%wk_l(k) = w%nx_l(k)
       w%wk_u(k) = w%nx_u(k)
       w%wk_lo(:,k) = w%nx_lo(:,k)
       w%wk_hi(:,k) = w%nx_hi(:,k)
       w%wk_sm(:,k) = w%nx_sm(:,k)
    end do
  end subroutine next_level

!     the numbers of the nodes of the subtrees, laid out in the order of the subtrees
  subroutine number_subs(w, nid, nsub, leafmax)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: nid, nsub, leafmax
    integer :: j, cnt, nbase
    w%ntop = nid
    nbase = nid
    do j = 1, nsub
       w%sub_base(j) = nbase
       cnt = w%nu(w%sub_id(j)) - w%nl(w%sub_id(j)) + 1
       if (cnt > leafmax .and. w%cdim(w%sub_id(j)) >= 0) nbase = nbase + 2*cnt
       w%sub_used(j) = 0
    end do
    w%nsub = nsub
    w%nidmax = nbase
!   the numbers up to nbase may be used: the arrays of the nodes must reach it
    call grow_nodes(w, nbase, w%ntop)
    w%next = 0
    w%halt = 0
  end subroutine number_subs

!     The big nodes of rule 2, as the level loop of tb_build makes them, with the points moved once instead of once per level.
!
!     The level loop leaves the points of a subtree in the order of their numbers (every division keeps the old order in both halves), so
!     it is enough to know the subtree of each point, and the points can be put in place at the end.  To know it, only the boxes and
!     the counts of the nodes are needed.  The points are taken in the order ind (the permutation of the last tree) and cut in bricks of tbbrick of them, near
!     each other in space; each has its box.  At a level most of the bricks are on one side of the cut of their node, which the box says; the
!     others are divided in two bricks by looking at their points.  The boxes and the counts of the halves come from those of the bricks: the smallest and
!     the largest of the same numbers, whatever the order.  So the tree is the one of the level loop for any ind, which only makes it quick or slow.
!     Each thread keeps the same bricks at all the levels.
  subroutine top_bricks(w, n, xyz, ind, leafmax, nthr, x, y, z)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: n, leafmax, nthr
    real(dp), intent(in) :: xyz(3,n)
    real(dp), intent(in), optional :: x(*), y(*), z(*)
    integer, intent(inout) :: ind(n)
    integer :: nid, nsub, nnx, nwk, nch, me, nt, p1, p2, nb, k, q, l, nl, ntot, lcode, rcode, b
    real(dp) :: sm(3)
    if (w%nbk < n .or. w%nthr < nthr) then
       if (allocated(w%bpos)) deallocate (w%bpos, w%blo, w%bhi, w%ac, w%bind, w%bf, w%bn, w%bk, w%map, w%lab)
       allocate (w%bpos(3,n), w%blo(3,n), w%bhi(3,n), w%ac(14,n/tbtopmin+8,nthr))
       allocate (w%bind(n), w%bf(n), w%bn(n), w%bk(n), w%map(2*(n/tbtopmin+8)+1), w%lab(n))
       w%nbk = n
       w%nthr = nthr
    end if
    sm = 0.d0
    nid = 1
    nsub = 0
    nnx = 0
    nwk = 0
    nt = 1
!$omp parallel default(shared) num_threads(nthr) private(me,p1,p2,nb,k,q,l,nl,ntot,lcode,rcode,b)
    me = 0
!$omp single
!$  nt = omp_get_num_threads()
!$omp end single
!$  me = omp_get_thread_num()
    ! the bricks of this thread hold the places p1..p2 of the order ind
    p1 = int(int(n,8)*me/nt/tbbrick)*tbbrick + 1
    p2 = int(int(n,8)*(me+1)/nt/tbbrick)*tbbrick
    if (me == nt - 1) p2 = n
    call bricks_start(w, xyz, ind, p1, p2, nb, x, y, z)
    w%ac(:,1,me+1) = w%ac(:,2,me+1)
!$omp barrier
!$omp single
    w%nl(1) = 1
    w%nu(1) = n
    w%lc(1) = 0
    w%rc(1) = 0
    w%cdim(1) = 0
    do q = 2, nt
       w%ac(1:3,1,1) = min(w%ac(1:3,1,1), w%ac(1:3,1,q))
       w%ac(4:6,1,1) = max(w%ac(4:6,1,1), w%ac(4:6,1,q))
    end do
    w%lo(:,1) = w%ac(1:3,1,1)
    w%hi(:,1) = w%ac(4:6,1,1)
    w%nx_id(1) = 1
    w%nx_l(1) = 1
    w%nx_u(1) = n
    w%nx_lo(:,1) = w%lo(:,1)
    w%nx_hi(:,1) = w%hi(:,1)
    w%nx_sm(:,1) = 0.d0
    w%map(2) = 1
    call next_level(w, 1, nwk)
    call level_setup(w, nwk, nch, leafmax, 2)
!$omp end single
    do while (nwk > 0)
       call bricks_level(w, p1, nb, nwk, w%ac(:,:,me+1))
!$omp barrier
!$omp do schedule(static)
       do k = 1, nwk
          do q = 2, nt
             do l = 1, 3
                w%ac(l,k,1) = min(w%ac(l,k,1), w%ac(l,k,q))
                w%ac(l+3,k,1) = max(w%ac(l+3,k,1), w%ac(l+3,k,q))
                w%ac(l+7,k,1) = min(w%ac(l+7,k,1), w%ac(l+7,k,q))
                w%ac(l+10,k,1) = max(w%ac(l+10,k,1), w%ac(l+10,k,q))
             end do
             w%ac(7,k,1) = w%ac(7,k,1) + w%ac(7,k,q)
          end do
       end do
!$omp end do
!$omp single
       nnx = 0
       do k = 1, nwk
          ntot = w%wk_u(k) - w%wk_l(k) + 1
          nl = nint(w%ac(7,k,1))
          if (w%wk_c(k) == 0 .or. nl == 0 .or. nl == ntot) then
             call undivided(w, k, 2, nsub)
             lcode = -nsub
             rcode = -nsub
          else
             call divided(w, k, nl, w%ac(1:3,k,1), w%ac(4:6,k,1), sm, w%ac(8:10,k,1), w%ac(11:13,k,1), sm, 2, &
                  nid, nsub, nnx, lcode, rcode)
          end if
          w%map(2*k) = lcode
          w%map(2*k+1) = rcode
       end do
       call next_level(w, nnx, nwk)
       call level_setup(w, nwk, nch, leafmax, 2)
!$omp end single
    end do
    ! the subtree of the points of the bricks that are left
    do b = p1, p1 + nb - 1
       call brick_label(w, w%bf(b), w%bn(b), -w%map(w%bk(b)))
    end do
!$omp barrier
!$omp single
    call number_subs(w, nid, nsub, leafmax)
    if (allocated(w%tcnt)) then
       if (size(w%tcnt,1) < nsub .or. size(w%tcnt,2) < nt) deallocate (w%tcnt)
    end if
    if (.not. allocated(w%tcnt)) allocate (w%tcnt(2*nsub,nt))
!$omp end single
    ! the numbers of the points to their places, those of a subtree in order (the points follow in subtrees)
    p1 = int(int(n,8)*me/nt) + 1
    p2 = int(int(n,8)*(me+1)/nt)
    w%tcnt(1:nsub,me+1) = 0
    do k = p1, p2
       w%tcnt(w%lab(k),me+1) = w%tcnt(w%lab(k),me+1) + 1
    end do
!$omp barrier
!$omp do schedule(static)
    do k = 1, nsub
       l = w%nl(w%sub_id(k))
       do q = 1, nt
          b = w%tcnt(k,q)
          w%tcnt(k,q) = l
          l = l + b
       end do
    end do
!$omp end do
    do k = p1, p2
       q = w%lab(k)
       ind(w%tcnt(q,me+1)) = k
       w%tcnt(q,me+1) = w%tcnt(q,me+1) + 1
    end do
!$omp end parallel
  end subroutine top_bricks

!     the places p1..p2 of the order ind to the bricks, which are nb and are numbered from p1; ac(:,2) of the thread gets the box of all of them
  subroutine bricks_start(w, xyz, ind, p1, p2, nb, x, y, z)
    type(tbwork), intent(inout) :: w
    real(dp), intent(in) :: xyz(3,*)
    real(dp), intent(in), optional :: x(*), y(*), z(*)
    integer, intent(in) :: ind(*), p1, p2
    integer, intent(out) :: nb
    integer :: p, i, b, m, t
    real(dp) :: st(9), lo(3), hi(3)
    t = 1
!$  t = omp_get_thread_num() + 1
    if (present(x)) then
       do p = p1, p2
          i = ind(p)
          w%bind(p) = i
          w%bpos(1,p) = x(i); w%bpos(2,p) = y(i); w%bpos(3,p) = z(i)
       end do
    else
       do p = p1, p2
          i = ind(p)
          w%bind(p) = i
          w%bpos(1,p) = xyz(1,i); w%bpos(2,p) = xyz(2,i); w%bpos(3,p) = xyz(3,i)
       end do
    end if
    lo = huge(1.d0)
    hi = -huge(1.d0)
    nb = 0
    do p = p1, p2, tbbrick
       m = min(tbbrick, p2 - p + 1)
       b = p1 + nb
       nb = nb + 1
       call stats(w%bpos, p, p + m - 1, st, .false.)
       w%bf(b) = p
       w%bn(b) = m
       w%bk(b) = 2
       w%blo(:,b) = st(1:3)
       w%bhi(:,b) = st(4:6)
       lo = min(lo, st(1:3))
       hi = max(hi, st(4:6))
    end do
    w%ac(1:3,2,t) = lo
    w%ac(4:6,2,t) = hi
  end subroutine bricks_start

!     The nb bricks of a thread (numbered from b0) at a level of nwk nodes.  bk is 2*k+s for a brick that at the level before was in half s (0, 1) of node k,
!     and map says what that half has become.  ac(1:7,k): box and count of the points of this thread in the first half of node k, ac(8:13,k): box of the second.
  subroutine bricks_level(w, b0, nb, nwk, ac)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: b0, nwk
    integer, intent(inout) :: nb
    real(dp), intent(out) :: ac(14,nwk)
    integer :: b, o, e, k, c, f, m, s, ml, i, j, it
    real(dp) :: cv, x1, x2, x3, st(9)
    ac(1:3,:) = huge(1.d0)
    ac(4:6,:) = -huge(1.d0)
    ac(7,:) = 0.d0
    ac(8:10,:) = huge(1.d0)
    ac(11:13,:) = -huge(1.d0)
    ac(14,:) = 0.d0
    o = b0 - 1          ! the last brick kept
    e = b0 + nb - 1     ! the last brick, with the new ones
    do b = b0, b0 + nb - 1
       k = w%map(w%bk(b))
       f = w%bf(b)
       m = w%bn(b)
       if (k < 0) then
          call brick_label(w, f, m, -k)
          cycle
       end if
       o = o + 1
       if (o /= b) then
          w%bf(o) = f
          w%bn(o) = m
          w%blo(1,o) = w%blo(1,b); w%blo(2,o) = w%blo(2,b); w%blo(3,o) = w%blo(3,b)
          w%bhi(1,o) = w%bhi(1,b); w%bhi(2,o) = w%bhi(2,b); w%bhi(3,o) = w%bhi(3,b)
       end if
       c = w%wk_c(k)
       if (c == 0) then
          w%bk(o) = 2*k
          cycle
       end if
       cv = w%wk_cv(k)
       if (w%bhi(c,o) <= cv) then
          s = 0
       else if (w%blo(c,o) > cv) then
          s = 1
       else
          ! points on both sides: the ones above the cut to the end of the brick, and they become a new one
          i = f
          j = f + m - 1
          do while (i <= j)
             if (w%bpos(c,i) <= cv) then
                i = i + 1
             else
                x1 = w%bpos(1,i); x2 = w%bpos(2,i); x3 = w%bpos(3,i); it = w%bind(i)
                w%bpos(1,i) = w%bpos(1,j); w%bpos(2,i) = w%bpos(2,j); w%bpos(3,i) = w%bpos(3,j); w%bind(i) = w%bind(j)
                w%bpos(1,j) = x1; w%bpos(2,j) = x2; w%bpos(3,j) = x3; w%bind(j) = it
                j = j - 1
             end if
          end do
          ml = i - f
          e = e + 1
          w%bf(e) = i
          w%bn(e) = m - ml
          w%bk(e) = 2*k + 1
          call stats(w%bpos, i, f + m - 1, st, .false.)
          w%blo(:,e) = st(1:3)
          w%bhi(:,e) = st(4:6)
          call grow_box(ac(8,k), ac(11,k), w%blo(1,e), w%bhi(1,e))
          call stats(w%bpos, f, i - 1, st, .false.)
          w%blo(:,o) = st(1:3)
          w%bhi(:,o) = st(4:6)
          m = ml
          w%bn(o) = m
          s = 0
       end if
       w%bk(o) = 2*k + s
       if (s == 0) then
          ac(7,k) = ac(7,k) + m
          call grow_box(ac(1,k), ac(4,k), w%blo(1,o), w%bhi(1,o))
       else
          call grow_box(ac(8,k), ac(11,k), w%blo(1,o), w%bhi(1,o))
       end if
    end do
    ! the new bricks after the ones kept
    do b = b0 + nb, e
       o = o + 1
       if (o /= b) then
          w%bf(o) = w%bf(b)
          w%bn(o) = w%bn(b)
          w%bk(o) = w%bk(b)
          w%blo(:,o) = w%blo(:,b)
          w%bhi(:,o) = w%bhi(:,b)
       end if
    end do
    nb = o - b0 + 1
  end subroutine bricks_level

  subroutine grow_box(lo, hi, l, h)
    real(dp), intent(inout) :: lo(3), hi(3)
    real(dp), intent(in) :: l(3), h(3)
    integer :: q
    do q = 1, 3
       lo(q) = merge(l(q), lo(q), l(q) < lo(q))
       hi(q) = merge(h(q), hi(q), h(q) > hi(q))
    end do
  end subroutine grow_box

  subroutine brick_label(w, f, m, j)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: f, m, j
    integer :: p
    do p = f, f + m - 1
       w%lab(w%bind(p)) = j
    end do
  end subroutine brick_label

!     true if tb_build was stopped before the last subtree
  logical function tb_left(w)
    type(tbwork), intent(in) :: w
    tb_left = w%next < w%nsub
  end function tb_left

!     the subtrees that tb_build left (the other arguments are the ones it had)
  subroutine tb_rest(w, n, xyz, ind_out, pos_out, leafmax, rule, after, x, y, z)
    type(tbwork), intent(inout), target :: w
    integer, intent(in) :: n, leafmax, rule
    real(dp), intent(in) :: xyz(3,n)
    integer, intent(inout) :: ind_out(n)
    real(dp), intent(inout) :: pos_out(3,n)
    procedure(tbafter), optional :: after
    real(dp), intent(in), optional :: x(*), y(*), z(*)
    w%halt = 0
!$omp parallel default(shared)
    call subtrees(w, leafmax, rule, xyz, ind_out, pos_out, after=after, x=x, y=y, z=z)
!$omp end parallel
  end subroutine tb_rest

!     the subtrees, each made by the thread that takes it (called by all the threads)
  subroutine subtrees(w, leafmax, rule, xyz, ind_out, pos_out, stop, after, x, y, z)
    type(tbwork), intent(inout), target :: w
    integer, intent(in) :: leafmax, rule
    real(dp), intent(in) :: xyz(3,*)
    integer, intent(inout) :: ind_out(*)
    real(dp), intent(inout) :: pos_out(3,*)
    procedure(tbstop), optional :: stop
    procedure(tbafter), optional :: after
    real(dp), intent(in), optional :: x(*), y(*), z(*)
    integer :: j, k, a, b, nidl, me, ih, i, q
    me = 0
!$  me = omp_get_thread_num()
    do
       if (me == 0 .and. present(stop)) then
          if (stop()) then
!$omp atomic write
             w%halt = 1
          end if
       end if
!$omp atomic read
       ih = w%halt
       if (ih /= 0) exit
!$omp atomic capture
       w%next = w%next + 1
       j = w%next
!$omp end atomic
       if (j > w%nsub) exit
       k = w%sub_id(j)
       nidl = w%sub_base(j)
       a = w%nl(k)
       b = w%nu(k)
       if (w%sub_buf(j) == 2) then
          ! (top_bricks has left the numbers of the points only)
          if (present(x)) then
             do q = a, b
                i = ind_out(q)
                pos_out(1,q) = x(i); pos_out(2,q) = y(i); pos_out(3,q) = z(i)
             end do
          else
             do q = a, b
                i = ind_out(q)
                pos_out(1,q) = xyz(1,i); pos_out(2,q) = xyz(2,i); pos_out(3,q) = xyz(3,i)
             end do
          end if
       end if
       if (w%cdim(k) >= 0) then
          if (w%sub_buf(j) == 1) then
             call sub_build(w, k, nidl, leafmax, rule, w%indb, w%posb, w%sub_sm(:,j))
          else
             call sub_build(w, k, nidl, leafmax, rule, ind_out, pos_out, w%sub_sm(:,j))
          end if
       else
          w%cdim(k) = 0
       end if
       w%sub_used(j) = nidl - w%sub_base(j)
       ! the points of the subtree go to the final buffer if they are not in it
       if (w%sub_buf(j) == 1) then
          ind_out(a:b) = w%indb(a:b)
          pos_out(:,a:b) = w%posb(:,a:b)
       end if
       if (present(after)) call after(w, j, ind_out, pos_out)
    end do
  end subroutine subtrees

!     The sizes given by tb_reserve are estimates: how many nodes and how many subtrees there are depends on how the points are
!     distributed (a diffuse halo gives many thin big nodes).  These make the arrays larger when the build needs more.
!     Called by one thread, where the others wait.
  subroutine grow_nodes(w, need, nused)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: need, nused
    integer :: ncap
    if (need <= w%ncap) return
    ncap = max(need, w%ncap + w%ncap/2)
    call grow_i(w%nl, ncap, nused)
    call grow_i(w%nu, ncap, nused)
    call grow_i(w%lc, ncap, nused)
    call grow_i(w%rc, ncap, nused)
    call grow_i(w%cdim, ncap, nused)
    call grow_r(w%lo, ncap, nused)
    call grow_r(w%hi, ncap, nused)
    w%ncap = ncap
  end subroutine grow_nodes

!     room for need subtrees, of which nused are filled
  subroutine grow_subs(w, need, nused)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: need, nused
    integer :: ncap
    if (need <= size(w%sub_id)) return
    ncap = max(need, size(w%sub_id) + size(w%sub_id)/2)
    call grow_i(w%sub_id, ncap, nused)
    call grow_i(w%sub_base, ncap, nused)
    call grow_i(w%sub_used, ncap, nused)
    call grow_i(w%sub_buf, ncap, nused)
    call grow_r(w%sub_lo, ncap, nused)
    call grow_r(w%sub_hi, ncap, nused)
    call grow_r(w%sub_sm, ncap, nused)
  end subroutine grow_subs

  subroutine grow_i(a, ncap, nused)
    integer, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: ncap, nused
    integer, allocatable :: t(:)
    allocate (t(ncap))
    t(1:nused) = a(1:nused)
    call move_alloc(t, a)
  end subroutine grow_i

  subroutine grow_r(a, ncap, nused)
    real(dp), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: ncap, nused
    real(dp), allocatable :: t(:,:)
    allocate (t(3,ncap))
    t(:,1:nused) = a(:,1:nused)
    call move_alloc(t, a)
  end subroutine grow_r

!     The nodes of the next level: the cut of each (dimension of the largest extent, and the value) and the chunks
  subroutine level_setup(w, nwk, nch, leafmax, rule)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: nwk, leafmax, rule
    integer, intent(out) :: nch
    integer :: k, c, cnt, nc, j, a
    real(dp) :: ext(3)
    nch = 0
    do k = 1, nwk
       cnt = w%wk_u(k) - w%wk_l(k) + 1
       ext = w%wk_hi(:,k) - w%wk_lo(:,k)
       c = 1
       if (ext(2) > ext(c)) c = 2
       if (ext(3) > ext(c)) c = 3
       if (ext(c) <= 0.d0 .or. cnt <= leafmax) then
          w%wk_c(k) = 0
          w%wk_cv(k) = 0.d0
       else
          w%wk_c(k) = c
          if (rule == 1) then
             w%wk_cv(k) = w%wk_sm(c,k)/real(cnt, dp)
          else
             w%wk_cv(k) = 0.5d0*(w%wk_lo(c,k) + w%wk_hi(c,k))
          end if
       end if
       nc = (cnt + tbchunk - 1)/tbchunk
       w%wk_chf(k) = nch + 1
       w%wk_nch(k) = nc
       do j = 1, nc
          nch = nch + 1
          a = w%wk_l(k) + (j - 1)*tbchunk
          w%ch_k(nch) = k
          w%ch_a(nch) = a
          w%ch_b(nch) = min(w%wk_u(k), a + tbchunk - 1)
       end do
    end do
  end subroutine level_setup

!     copy the points a..b of x into the second buffer (with their numbers) and take their box and sums
  subroutine copy_stats(x, pos, ind, a, b, st)
    real(dp), intent(in) :: x(3,*)
    real(dp), intent(out) :: pos(3,*)
    integer, intent(out) :: ind(*)
    integer, intent(in) :: a, b
    real(dp), intent(out) :: st(9)
    integer :: i
    real(dp) :: x1, x2, x3, l1, l2, l3, h1, h2, h3, s1, s2, s3
    l1 = huge(1.d0); l2 = l1; l3 = l1
    h1 = -huge(1.d0); h2 = h1; h3 = h1
    s1 = 0.d0; s2 = 0.d0; s3 = 0.d0
    do i = a, b
       x1 = x(1,i); x2 = x(2,i); x3 = x(3,i)
       pos(1,i) = x1; pos(2,i) = x2; pos(3,i) = x3
       ind(i) = i
       l1 = min(l1, x1); l2 = min(l2, x2); l3 = min(l3, x3)
       h1 = max(h1, x1); h2 = max(h2, x2); h3 = max(h3, x3)
       s1 = s1 + x1; s2 = s2 + x2; s3 = s3 + x3
    end do
    st(1) = l1; st(2) = l2; st(3) = l3; st(4) = h1; st(5) = h2; st(6) = h3; st(7) = s1; st(8) = s2; st(9) = s3
  end subroutine copy_stats

!     box and sums of pos(:,a:b): st = lo(3), hi(3), sum(3)  (an empty range gives an empty box)
  subroutine stats(pos, a, b, st, wantsum)
    real(dp), intent(in) :: pos(3,*)
    integer, intent(in) :: a, b
    real(dp), intent(out) :: st(9)
    logical, intent(in) :: wantsum
    integer :: i
    real(dp) :: x1, x2, x3, l1, l2, l3, h1, h2, h3, s1, s2, s3
    l1 = huge(1.d0); l2 = l1; l3 = l1
    h1 = -huge(1.d0); h2 = h1; h3 = h1
    s1 = 0.d0; s2 = 0.d0; s3 = 0.d0
    if (wantsum) then
       do i = a, b
          x1 = pos(1,i); x2 = pos(2,i); x3 = pos(3,i)
          l1 = min(l1, x1); l2 = min(l2, x2); l3 = min(l3, x3)
          h1 = max(h1, x1); h2 = max(h2, x2); h3 = max(h3, x3)
          s1 = s1 + x1; s2 = s2 + x2; s3 = s3 + x3
       end do
    else
       call box(pos(1,a), b - a + 1, st)
       st(7:9) = 0.d0
       return
    end if
    st(1) = l1; st(2) = l2; st(3) = l3; st(4) = h1; st(5) = h2; st(6) = h3; st(7) = s1; st(8) = s2; st(9) = s3
  end subroutine stats

!     the box of m points: st = lo(3), hi(3) (four points at a time: twelve numbers side by side, which the compiler makes with vectors)
  subroutine box(q, m, st)
    integer, intent(in) :: m
    real(dp), intent(in) :: q(*)
    real(dp), intent(out) :: st(9)
    integer :: i, k
    real(dp) :: vl(12), vh(12)
    vl = huge(1.d0)
    vh = -huge(1.d0)
    do i = 0, 3*m - 12, 12
       do k = 1, 12
          vl(k) = merge(q(i+k), vl(k), q(i+k) < vl(k))
          vh(k) = merge(q(i+k), vh(k), q(i+k) > vh(k))
       end do
    end do
    do i = 3*(m - mod(m, 4)), 3*m - 3, 3
       do k = 1, 3
          vl(k) = merge(q(i+k), vl(k), q(i+k) < vl(k))
          vh(k) = merge(q(i+k), vh(k), q(i+k) > vh(k))
       end do
    end do
    do k = 1, 3
       st(k) = min(vl(k), vl(k+3), vl(k+6), vl(k+9))
       st(k+3) = max(vh(k), vh(k+3), vh(k+6), vh(k+9))
    end do
  end subroutine box

!     the box and sums of the union of the chunks, added in the order of the chunks
  subroutine combine(st, nc, lo, hi, sm)
    integer, intent(in) :: nc
    real(dp), intent(in) :: st(9,nc)
    real(dp), intent(out) :: lo(3), hi(3), sm(3)
    integer :: j
    lo = st(1:3,1)
    hi = st(4:6,1)
    sm = st(7:9,1)
    do j = 2, nc
       lo = min(lo, st(1:3,j))
       hi = max(hi, st(4:6,j))
       sm = sm + st(7:9,j)
    end do
  end subroutine combine

  subroutine combine_lr(st, nc, lolo, lohi, losm, rolo, rohi, rosm)
    integer, intent(in) :: nc
    real(dp), intent(in) :: st(18,nc)
    real(dp), intent(out) :: lolo(3), lohi(3), losm(3), rolo(3), rohi(3), rosm(3)
    integer :: j
    lolo = st(1:3,1)
    lohi = st(4:6,1)
    losm = st(7:9,1)
    rolo = st(10:12,1)
    rohi = st(13:15,1)
    rosm = st(16:18,1)
    do j = 2, nc
       lolo = min(lolo, st(1:3,j))
       lohi = max(lohi, st(4:6,j))
       losm = losm + st(7:9,j)
       rolo = min(rolo, st(10:12,j))
       rohi = max(rohi, st(13:15,j))
       rosm = rosm + st(16:18,j)
    end do
  end subroutine combine_lr

!     The points a..b with coordinate c not above cv: how many they are (cnt), and which: pl(a:a+cnt-1) are their places, in order, and
!     pl(b:a+cnt:-1) those of the others.  (Every place is written in both lists and only one of the two goes on: no jump that depends on the
!     points, which the processor would guess wrong half of the times.)
  subroutine chunk_count(pos, a, b, c, cv, pl, cnt)
    real(dp), intent(in) :: pos(3,*)
    integer, intent(in) :: a, b, c
    real(dp), intent(in) :: cv
    integer, intent(inout) :: pl(*)
    integer, intent(out) :: cnt
    integer :: i, l, r, t
    l = a
    r = b
    do i = a, b
       t = merge(1, 0, pos(c,i) <= cv)
       pl(l) = i
       pl(r) = i
       l = l + t
       r = r - 1 + t
    end do
    cnt = l - a
  end subroutine chunk_count

!     write the points a..b of the source buffer into the destination, the cnt that chunk_count put on the left from kl on and
!     the others from kr on, each group in its old order
  subroutine chunk_move(ps, is, pd, id, a, b, pl, cnt, kl, kr)
    real(dp), intent(in) :: ps(3,*)
    integer, intent(in) :: is(*)
    real(dp), intent(inout) :: pd(3,*)
    integer, intent(inout) :: id(*)
    integer, intent(in) :: a, b, pl(*), cnt, kl, kr
    integer :: i, q
    do q = 0, cnt - 1
       i = pl(a+q)
       pd(1,kl+q) = ps(1,i); pd(2,kl+q) = ps(2,i); pd(3,kl+q) = ps(3,i)
       id(kl+q) = is(i)
    end do
    do q = 0, b - a - cnt
       i = pl(b-q)
       pd(1,kr+q) = ps(1,i); pd(2,kr+q) = ps(2,i); pd(3,kr+q) = ps(3,i)
       id(kr+q) = is(i)
    end do
  end subroutine chunk_move

!     The subtree of node k, whose points are the elements l..u of ind and pos, built in place by one thread.
!     nid is the last number of a node used (the numbers of the nodes of the subtree follow it).
  recursive subroutine sub_build(w, k, nid, leafmax, rule, ind, pos, sm)
    type(tbwork), intent(inout) :: w
    integer, intent(in) :: k, leafmax, rule
    integer, intent(inout) :: nid
    integer, intent(inout) :: ind(*)
    real(dp), intent(inout) :: pos(3,*)
    real(dp), intent(in) :: sm(3)
    integer :: l, u, cnt, c, m, lcid, rcid
    real(dp) :: cv, ext(3), st(9), lsm(3), rsm(3)
    l = w%nl(k)
    u = w%nu(k)
    cnt = u - l + 1
    w%lc(k) = 0
    w%rc(k) = 0
    w%cdim(k) = 0
    if (cnt <= leafmax) return
    ext = w%hi(:,k) - w%lo(:,k)
    c = 1
    if (ext(2) > ext(c)) c = 2
    if (ext(3) > ext(c)) c = 3
    if (ext(c) <= 0.d0) return
    if (rule == 1) then
       cv = sm(c)/real(cnt, dp)
    else
       cv = 0.5d0*(w%lo(c,k) + w%hi(c,k))
    end if
    call part_inplace(ind, pos, l, u, c, cv, w%pl, m)
    if (m < l .or. m >= u) return
    lcid = nid + 1
    rcid = nid + 2
    nid = nid + 2
    w%lc(k) = lcid
    w%rc(k) = rcid
    w%cdim(k) = c
    w%nl(lcid) = l
    w%nu(lcid) = m
    w%nl(rcid) = m + 1
    w%nu(rcid) = u
    call stats(pos, l, m, st, rule == 1 .and. m - l + 1 > leafmax)
    w%lo(:,lcid) = st(1:3)
    w%hi(:,lcid) = st(4:6)
    lsm = st(7:9)
    call stats(pos, m + 1, u, st, rule == 1 .and. u - m > leafmax)
    w%lo(:,rcid) = st(1:3)
    w%hi(:,rcid) = st(4:6)
    rsm = st(7:9)
    call sub_build(w, lcid, nid, leafmax, rule, ind, pos, lsm)
    call sub_build(w, rcid, nid, leafmax, rule, ind, pos, rsm)
  end subroutine sub_build

!     The points l..u with coordinate c not above cv to the front, in place; m is the last of them.  The order is the one of the loop
!        i = l, j = u;  while i <= j:  if point i is not above cv, i = i+1;  if it is, it is exchanged with point j, and j = j-1
!     written without the jumps on the points.  Let h(1) < h(2) .. h(nh) be the places up to m of points above the cut, and g(1) > g(2) .. g(nh) the
!     places after m of points not above it (they are as many).  The loop puts point g(k) in place h(k); it moves each point after m+1 above the
!     cut one place down; point h(1) goes to the last place, point h(k+1) to the place below g(k), and point m+1, if it is above the cut, to the place
!     below g(nh) (the last place if nh = 0).
  subroutine part_inplace(ind, pos, l, u, c, cv, pl, m)
    integer, intent(inout) :: ind(*)
    real(dp), intent(inout) :: pos(3,*)
    integer, intent(in) :: l, u, c
    real(dp), intent(in) :: cv
    integer, intent(inout) :: pl(*)
    integer, intent(out) :: m
    integer :: cnt, nh, k, p, h, g, i, it, itc
    real(dp) :: x1, x2, x3, y1, y2, y3
    call chunk_count(pos, l, u, c, cv, pl, cnt)
    m = l + cnt - 1
    if (m >= u) return
    ! (pl(l:m) are the places of the points for the left, in order, pl(u:m+1:-1) those of the others)
    nh = 0
    do while (nh < cnt)
       if (pl(m-nh) <= m) exit
       nh = nh + 1
    end do
    ! (the point m+1 goes last: x is the point on its way to the place p)
    x1 = pos(1,m+1); x2 = pos(2,m+1); x3 = pos(3,m+1); it = ind(m+1)
    if (nh == 0) then
       do p = m + 1, u - 1
          pos(1,p) = pos(1,p+1); pos(2,p) = pos(2,p+1); pos(3,p) = pos(3,p+1)
          ind(p) = ind(p+1)
       end do
       pos(1,u) = x1; pos(2,u) = x2; pos(3,u) = x3; ind(u) = it
       return
    end if
    ! from the last hole to the first: point g(k) to h(k), the points after g(k) and before g(k-1) one place down, point h(k) below g(k-1)
    g = pl(m-nh+1)
    do p = m + 1, g - 2
       pos(1,p) = pos(1,p+1); pos(2,p) = pos(2,p+1); pos(3,p) = pos(3,p+1)
       ind(p) = ind(p+1)
    end do
    if (g > m + 1) then
       y1 = pos(1,g); y2 = pos(2,g); y3 = pos(3,g); itc = ind(g)
       pos(1,g-1) = x1; pos(2,g-1) = x2; pos(3,g-1) = x3; ind(g-1) = it
       x1 = y1; x2 = y2; x3 = y3; it = itc
    end if
    do k = nh, 1, -1
       ! x is the point g(k)
       h = pl(u-k+1)
       y1 = pos(1,h); y2 = pos(2,h); y3 = pos(3,h); itc = ind(h)
       pos(1,h) = x1; pos(2,h) = x2; pos(3,h) = x3; ind(h) = it
       if (k > 1) then
          p = pl(m-k+2)
          x1 = pos(1,p); x2 = pos(2,p); x3 = pos(3,p); it = ind(p)
       else
          p = u + 1
       end if
       do i = g, p - 2
          pos(1,i) = pos(1,i+1); pos(2,i) = pos(2,i+1); pos(3,i) = pos(3,i+1)
          ind(i) = ind(i+1)
       end do
       pos(1,p-1) = y1; pos(2,p-1) = y2; pos(3,p-1) = y3; ind(p-1) = itc
       g = p
    end do
  end subroutine part_inplace

end module treebuild
