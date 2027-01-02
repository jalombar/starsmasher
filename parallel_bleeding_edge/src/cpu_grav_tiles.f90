!     Direct gravity on the CPUs with the particles in Morton order and a
!     Newtonian fast path for pairs of tiles that are far apart: the scheme
!     of the GPU library (SPHgrav_lib2/grav_force_direct.cu), in Fortran.
!
!     tiles_build puts the particles in the order of a 63-bit Morton key
!     over their bounding box (radix sort), keeps sorted copies of what the
!     pair loops read, and for every tile of tsz consecutive particles its
!     box and the largest 4 hp^2.  Two tiles whose boxes are at least that
!     far apart hold only pairs beyond the softening of either particle,
!     whatever the kernel (the first test of every pair formula), so their
!     forces are Newtonian: far_sym and far_one are branch-free loops the
!     compiler can vectorise.  Every other tile pair goes through pair, the
!     softened formulas of cpu_grav.f on the sorted arrays.  The sum over
!     all pairs is unchanged; only its order is, so results differ from the
!     old loops at round-off.
      module gravtiles
      implicit none
      integer, parameter :: tsz=64
      integer :: ntile=0, nalloc=0
      integer, allocatable :: perm(:), ipos(:), tbeg(:), tend(:), idxt(:)
      integer*8, allocatable :: keys(:), keyt(:)
      real*8, allocatable :: xs(:), ys(:), zs(:), ms(:), h2s(:), hs(:)
      real*8, allocatable :: gxs(:), gys(:), gzs(:), gps(:)
      real*8, allocatable :: wx(:), wy(:), wz(:), wp(:)
      real*8, allocatable :: tlo(:,:), thi(:,:), th2(:)
      logical, allocatable :: ptp(:)
      contains

      function spread3(v) result(r)
      integer*8, intent(in) :: v
      integer*8 :: r
      r = iand(v, int(z'1fffff',8))
      r = iand(ior(r, ishft(r,32)), int(z'1f00000000ffff',8))
      r = iand(ior(r, ishft(r,16)), int(z'1f0000ff0000ff',8))
      r = iand(ior(r, ishft(r,8)),  int(z'100f00f00f00f00f',8))
      r = iand(ior(r, ishft(r,4)),  int(z'10c30c30c30c30c3',8))
      r = iand(ior(r, ishft(r,2)),  int(z'1249249249249249',8))
      end function spread3

      subroutine tiles_build(nn, x, y, z, am, hp, u)
      integer, intent(in) :: nn
      real*8, intent(in) :: x(nn), y(nn), z(nn), am(nn), hp(nn), u(nn)
      integer :: k, i, t, pass, d, cnt(0:65535)
      integer*8 :: ix, iy, iz
      real*8 :: bmin(3), bmax(3), ext, inv
      if (nn > nalloc) then
         if (allocated(perm)) deallocate(perm, ipos, keys, keyt, idxt, xs, ys, zs, ms, h2s, hs, &
              gxs, gys, gzs, gps, wx, wy, wz, wp, ptp, tbeg, tend, tlo, thi, th2)
         nalloc = nn
         allocate(perm(nn), ipos(nn), keys(nn), keyt(nn), idxt(nn), xs(nn), ys(nn), zs(nn), ms(nn), &
              h2s(nn), hs(nn), gxs(nn), gys(nn), gzs(nn), gps(nn), wx(nn), wy(nn), wz(nn), wp(nn), ptp(nn))
         t = (nn + tsz - 1) / tsz
         allocate(tbeg(t), tend(t), tlo(3,t), thi(3,t), th2(t))
      end if
!     Morton keys over the bounding box, 21 bits per axis
      bmin(1) = minval(x(1:nn)); bmax(1) = maxval(x(1:nn))
      bmin(2) = minval(y(1:nn)); bmax(2) = maxval(y(1:nn))
      bmin(3) = minval(z(1:nn)); bmax(3) = maxval(z(1:nn))
      ext = max(bmax(1)-bmin(1), bmax(2)-bmin(2), bmax(3)-bmin(3), 1d-300)
      inv = 2097151d0 / ext
      do k = 1, nn
         ix = int(min(max((x(k)-bmin(1))*inv, 0d0), 2097151d0), 8)
         iy = int(min(max((y(k)-bmin(2))*inv, 0d0), 2097151d0), 8)
         iz = int(min(max((z(k)-bmin(3))*inv, 0d0), 2097151d0), 8)
         keys(k) = ior(ior(spread3(ix), ishft(spread3(iy),1)), ishft(spread3(iz),2))
         perm(k) = k
      end do
!     stable radix sort of (key, index), 16 bits a pass
      do pass = 0, 3
         cnt = 0
         do k = 1, nn
            d = int(iand(ishft(keys(k), -16*pass), int(65535,8)))
            cnt(d) = cnt(d) + 1
         end do
         t = 1
         do d = 0, 65535
            i = cnt(d); cnt(d) = t; t = t + i
         end do
         do k = 1, nn
            d = int(iand(ishft(keys(k), -16*pass), int(65535,8)))
            keyt(cnt(d)) = keys(k); idxt(cnt(d)) = perm(k); cnt(d) = cnt(d) + 1
         end do
         keys(1:nn) = keyt(1:nn); perm(1:nn) = idxt(1:nn)
      end do
!     sorted copies and the tiles
      do k = 1, nn
         i = perm(k); ipos(i) = k
         xs(k) = x(i); ys(k) = y(i); zs(k) = z(i); ms(k) = am(i)
         hs(k) = 2d0*hp(i); h2s(k) = hs(k)*hs(k); ptp(k) = (u(i) == 0d0)
      end do
      ntile = (nn + tsz - 1) / tsz
      do t = 1, ntile
         tbeg(t) = (t-1)*tsz + 1; tend(t) = min(t*tsz, nn)
         tlo(1,t) = minval(xs(tbeg(t):tend(t))); thi(1,t) = maxval(xs(tbeg(t):tend(t)))
         tlo(2,t) = minval(ys(tbeg(t):tend(t))); thi(2,t) = maxval(ys(tbeg(t):tend(t)))
         tlo(3,t) = minval(zs(tbeg(t):tend(t))); thi(3,t) = maxval(zs(tbeg(t):tend(t)))
         th2(t) = maxval(h2s(tbeg(t):tend(t)))
      end do
      end subroutine tiles_build

!     squared gap between the boxes of tiles a and b
      function tile_gap2(a, b) result(g2)
      integer, intent(in) :: a, b
      real*8 :: g2, g
      integer :: d
      g2 = 0d0
      do d = 1, 3
         g = max(tlo(d,b) - thi(d,a), tlo(d,a) - thi(d,b), 0d0)
         g2 = g2 + g*g
      end do
      end function tile_gap2

!     squared gap between a point and the box of tile b
      function point_gap2(px, py, pz, b) result(g2)
      real*8, intent(in) :: px, py, pz
      integer, intent(in) :: b
      real*8 :: g2, g
      g = max(tlo(1,b) - px, px - thi(1,b), 0d0); g2 = g*g
      g = max(tlo(2,b) - py, py - thi(2,b), 0d0); g2 = g2 + g*g
      g = max(tlo(3,b) - pz, pz - thi(3,b), 0d0); g2 = g2 + g*g
      end function point_gap2

!     Forces on particle ii (sorted order) from particles jj of tile b and,
!     with sym, the reactions on them.  Every pair is tried as Newtonian in
!     a branch-free loop with a mask (1 beyond both softenings, else 0),
!     writing the terms for ii into the scratch arrays wx..wp(jj) for one
!     sum by the caller; the pairs the mask rejects then go through pair.
!     With far the tile is known to be beyond every softening and the mask
!     and the second pass are skipped.  j1 is the first jj (ii+1 in ii's own
!     tile, where the self term is the caller's).
      subroutine tile_terms(ii, j1, j2, far, sym, nkernel)
      integer, intent(in) :: ii, j1, j2, nkernel
      logical, intent(in) :: far, sym
      integer :: jj
      real*8 :: xi, yi, zi, mi, h2i, dr1, dr2, dr3, r2, rinv, r3, wj, wi, m
      xi = xs(ii); yi = ys(ii); zi = zs(ii); mi = ms(ii); h2i = h2s(ii)
      if (far) then
         if (sym) then
            do jj = j1, j2
               dr1 = xs(jj) - xi
               dr2 = ys(jj) - yi
               dr3 = zs(jj) - zi
               r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
               rinv = 1d0/sqrt(r2)
               r3 = rinv*rinv*rinv
               wj = r3*ms(jj)
               wi = r3*mi
               wx(jj) = wj*dr1
               wy(jj) = wj*dr2
               wz(jj) = wj*dr3
               wp(jj) = rinv*ms(jj)
               gxs(jj) = gxs(jj) - wi*dr1
               gys(jj) = gys(jj) - wi*dr2
               gzs(jj) = gzs(jj) - wi*dr3
               gps(jj) = gps(jj) - rinv*mi
            end do
         else
            do jj = j1, j2
               dr1 = xs(jj) - xi
               dr2 = ys(jj) - yi
               dr3 = zs(jj) - zi
               r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
               rinv = 1d0/sqrt(r2)
               wj = rinv*rinv*rinv*ms(jj)
               wx(jj) = wj*dr1
               wy(jj) = wj*dr2
               wz(jj) = wj*dr3
               wp(jj) = rinv*ms(jj)
            end do
         end if
      else
         if (sym) then
            do jj = j1, j2
               dr1 = xs(jj) - xi
               dr2 = ys(jj) - yi
               dr3 = zs(jj) - zi
               r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
               m = merge(1d0, 0d0, r2 >= max(h2i, h2s(jj)))
               rinv = m/sqrt(max(r2, 1d-300))
               r3 = rinv*rinv*rinv
               wj = r3*ms(jj)
               wi = r3*mi
               wx(jj) = wj*dr1
               wy(jj) = wj*dr2
               wz(jj) = wj*dr3
               wp(jj) = rinv*ms(jj)
               gxs(jj) = gxs(jj) - wi*dr1
               gys(jj) = gys(jj) - wi*dr2
               gzs(jj) = gzs(jj) - wi*dr3
               gps(jj) = gps(jj) - rinv*mi
            end do
         else
            do jj = j1, j2
               dr1 = xs(jj) - xi
               dr2 = ys(jj) - yi
               dr3 = zs(jj) - zi
               r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
               m = merge(1d0, 0d0, r2 >= max(h2i, h2s(jj)))
               rinv = m/sqrt(max(r2, 1d-300))
               wj = rinv*rinv*rinv*ms(jj)
               wx(jj) = wj*dr1
               wy(jj) = wj*dr2
               wz(jj) = wj*dr3
               wp(jj) = rinv*ms(jj)
            end do
         end if
         do jj = j1, j2
            dr1 = xs(jj) - xi
            dr2 = ys(jj) - yi
            dr3 = zs(jj) - zi
            r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
            if (r2 < max(h2i, h2s(jj))) call pair(ii, jj, sym, nkernel)
         end do
      end if
      end subroutine tile_terms

!     Forces on particle ii from tile b (j1..j2 of it, far as decided by
!     the caller), the terms for ii summed from the scratch arrays here
      subroutine tile_add(ii, j1, j2, far, sym, nkernel)
      integer, intent(in) :: ii, j1, j2, nkernel
      logical, intent(in) :: far, sym
      if (j2 < j1) return
      call tile_terms(ii, j1, j2, far, sym, nkernel)
      gxs(ii) = gxs(ii) + sum(wx(j1:j2))
      gys(ii) = gys(ii) + sum(wy(j1:j2))
      gzs(ii) = gzs(ii) + sum(wz(j1:j2))
      gps(ii) = gps(ii) - sum(wp(j1:j2))
      end subroutine tile_add

!     All pairs of the tile rows this process owns (every ngravprocs-th
!     row ta; pairs within row ta and with every later tile), every pair
!     once, the self terms included.  Tile b is the outer loop so that its
!     64 particles stay in the cache while the 64 of tile a visit them.
      subroutine tile_rows(ngravprocs, myrank, nkernel)
      integer, intent(in) :: ngravprocs, myrank, nkernel
      integer :: ta, tb, ii
      logical :: far
      do ta = 1, ntile
         if (mod(ta-1, ngravprocs) /= myrank) cycle
         do ii = tbeg(ta), tend(ta)
            call pair(ii, ii, .true., nkernel)
            call tile_add(ii, ii+1, tend(ta), .false., .true., nkernel)
         end do
         do tb = ta+1, ntile
            far = tile_gap2(ta, tb) >= (1d0+1d-12)*max(th2(ta), th2(tb))
            do ii = tbeg(ta), tend(ta)
               call tile_add(ii, tbeg(tb), tend(tb), far, .true., nkernel)
            end do
         end do
      end do
      end subroutine tile_rows

!     Forces on the nl particles list(1:nl) (sorted positions, no reaction
!     on the partners: block steps), tile by tile with the list in blocks
!     of tsz so that a tile stays in the cache across the block
      subroutine active_list(nl, list, nkernel)
      integer, intent(in) :: nl, list(nl), nkernel
      integer :: k0, k, ii, tb
      logical :: far
      do k0 = 1, nl, tsz
         do tb = 1, ntile
            do k = k0, min(k0+tsz-1, nl)
               ii = list(k)
               if (tbeg(tb) <= ii .and. ii <= tend(tb)) then
                  call pair(ii, ii, .false., nkernel)
                  call tile_add(ii, tbeg(tb), ii-1, .false., .false., nkernel)
                  call tile_add(ii, ii+1, tend(tb), .false., .false., nkernel)
               else
                  far = point_gap2(xs(ii), ys(ii), zs(ii), tb) >= (1d0+1d-12)*max(h2s(ii), th2(tb))
                  call tile_add(ii, tbeg(tb), tend(tb), far, .false., nkernel)
               end if
            end do
         end do
      end do
      end subroutine active_list

!     The softened pair of cpu_grav.f for particles ii and jj of the sorted
!     order (ii == jj is the self term).  With sym the reaction on jj is
!     added too (the pair is visited once); without it only ii is changed
!     and the self term is counted in full.
      subroutine pair(ii, jj, sym, nkernel)
      integer, intent(in) :: ii, jj, nkernel
      logical, intent(in) :: sym
      real*8 :: dr1, dr2, dr3, r2, rinv, rinv2, ami, amj, massratio, mrinv1, mrinv3
      real*8 :: twohpi, twohpj, fourhpi2, fourhpj2, invq1, invq2, qq1, qq2, q21, q22, q31, q32
      real*8 :: invq21, invq22, invq31, invq32, acc1, acc2, pot1, pot2, g1, g2, mj11, mj12, mj21, mj22
      real*8 :: gacc, gpot, dgx, dgy, dgz, cself
      dr1 = xs(jj) - xs(ii)
      dr2 = ys(jj) - ys(ii)
      dr3 = zs(jj) - zs(ii)
      r2 = dr1*dr1 + dr2*dr2 + dr3*dr3
      ami = ms(ii); amj = ms(jj)
      twohpi = hs(ii); twohpj = hs(jj); fourhpi2 = h2s(ii); fourhpj2 = h2s(jj)
      massratio = ami/amj
      if (r2 >= max(fourhpi2, fourhpj2)) then
         rinv = 1d0/sqrt(r2)
         mrinv1 = rinv*amj
         mrinv3 = rinv*rinv*mrinv1
         gacc = mrinv3
         gpot = -mrinv1
      else
         if (r2 > 0d0) then
            rinv = 1d0/sqrt(r2)
            invq1 = rinv*twohpi
            invq2 = rinv*twohpj
            qq1 = 1d0/invq1
            qq2 = 1d0/invq2
         else
            rinv = 0d0
            invq1 = 0d0; invq2 = 0d0; qq1 = 0d0; qq2 = 0d0
         end if
         rinv2 = rinv*rinv
         mrinv1 = rinv*amj
         mrinv3 = rinv2*mrinv1
         q21 = qq1*qq1; q22 = qq2*qq2
         q31 = qq1*q21; q32 = qq2*q22
         invq21 = invq1*invq1; invq22 = invq2*invq2
         invq31 = invq1*invq21; invq32 = invq2*invq22
         mj11 = amj/twohpi
         mj12 = amj/twohpj
         mj21 = mj11/fourhpi2
         mj22 = mj12/fourhpj2
         if (r2 <= fourhpi2) then
            g1 = 1d0
         else
            g1 = 0d0
         end if
         if (r2 <= fourhpj2) then
            g2 = 1d0
         else
            g2 = 0d0
         end if
         select case (nkernel)
         case (0)
!     cubic spline
            if (qq1 < 0.5d0) then
               acc1 = 10.666666666667d0 + q21*(32.0d0*qq1 - 38.4d0)
               pot1 = -2.8d0 + q21*(5.333333333333d0 + q21*(6.4d0*qq1 - 9.6d0))
            else
               acc1 = 21.333333333333d0 - 48.0d0*qq1 + 38.4d0*q21 - 10.666666666667d0*q31 - 0.066666666667d0*invq31
               pot1 = -3.2d0 + 0.066666666667d0*invq1 + q21*(10.666666666667d0 + qq1*(-16.0d0 + qq1*(9.6d0 &
                  - 2.133333333333d0*qq1)))
            end if
            if (qq2 < 0.5d0) then
               acc2 = 10.666666666667d0 + q22*(32.0d0*qq2 - 38.4d0)
               pot2 = -2.8d0 + q22*(5.333333333333d0 + q22*(6.4d0*qq2 - 9.6d0))
            else
               acc2 = 21.333333333333d0 - 48.0d0*qq2 + 38.4d0*q22 - 10.666666666667d0*q32 - 0.066666666667d0*invq32
               pot2 = -3.2d0 + 0.066666666667d0*invq2 + q22*(10.666666666667d0 + qq2*(-16.0d0 + qq2*(9.6d0 &
                  - 2.133333333333d0*qq2)))
            end if
            if (r2 > 0d0) then
               gacc = 0.5d0*(g1*mj21*acc1 + (1d0-g1)*mrinv3 + g2*mj22*acc2 + (1d0-g2)*mrinv3)
               gpot = 0.5d0*(g1*mj11*pot1 + (g1-1d0)*mrinv1 + g2*mj12*pot2 + (g2-1d0)*mrinv1)
            end if
            cself = 1.4d0
         case (1)
!     Wendland W_{3,3}
            acc1 = 28.4375d0 + q21*((-187.6875d0) + q21*(804.375d0 + q21*((-4379.375d0) + qq1*(9009.d0 &
                  + qq1*((-8957.8125d0) &
                 + qq1*(5005.d0 + qq1*((-1515.9375d0) + 195.d0*qq1)))))))
            acc2 = 28.4375d0 + q22*((-187.6875d0) + q22*(804.375d0 + q22*((-4379.375d0) + qq2*(9009.d0 &
                  + qq2*((-8957.8125d0) &
                 + qq2*(5005.d0 + qq2*((-1515.9375d0) + 195.d0*qq2)))))))
            pot1 = 0d0; pot2 = 0d0
            if (r2 <= fourhpi2) pot1 = (-3.828125d0) + q21*(14.21875d0 + q21*((-46.921875d0) &
                  + q21*(134.0625d0 + q21*((-547.421875d0) &
                 + qq1*(1001.d0 + qq1*((-895.78125d0) + qq1*(455.d0 + qq1*((-126.328125d0) + 15.d0*qq1))))))))
            if (r2 <= fourhpj2) pot2 = (-3.828125d0) + q22*(14.21875d0 + q22*((-46.921875d0) &
                  + q22*(134.0625d0 + q22*((-547.421875d0) &
                 + qq2*(1001.d0 + qq2*((-895.78125d0) + qq2*(455.d0 + qq2*((-126.328125d0) + 15.d0*qq2))))))))
            if (r2 > 0d0) then
               gacc = 0.5d0*(g1*mj21*acc1 + (1d0-g1)*mrinv3 + g2*mj22*acc2 + (1d0-g2)*mrinv3)
               gpot = 0.5d0*(mj11*pot1 + (g1-1d0)*mrinv1 + mj12*pot2 + (g2-1d0)*mrinv1)
            end if
            cself = 1.9140625d0
         case default
!     Wendland C4
            acc1 = 20.625d0 + q21*((-115.5d0) + q21*(618.75d0 + qq1*((-1155.0d0) + qq1*(962.5d0 &
                  + qq1*((-396.0d0) + 65.625d0*qq1)))))
            acc2 = 20.625d0 + q22*((-115.5d0) + q22*(618.75d0 + qq2*((-1155.0d0) + qq2*(962.5d0 &
                  + qq2*((-396.0d0) + 65.625d0*qq2)))))
            pot1 = 0d0; pot2 = 0d0
            if (r2 <= fourhpi2) pot1 = (-3.4375d0) + q21*(10.3125d0 + q21*((-28.875d0) + q21*(103.125d0 &
                  + qq1*((-165.0d0) &
                 + qq1*(120.3125d0 + qq1*((-44.0d0) + 6.5625d0*qq1))))))
            if (r2 <= fourhpj2) pot2 = (-3.4375d0) + q22*(10.3125d0 + q22*((-28.875d0) + q22*(103.125d0 &
                  + qq2*((-165.0d0) &
                 + qq2*(120.3125d0 + qq2*((-44.0d0) + 6.5625d0*qq2))))))
            if (r2 > 0d0) then
               gacc = 0.5d0*(g1*mj21*acc1 + (1d0-g1)*mrinv3 + g2*mj22*acc2 + (1d0-g2)*mrinv3)
               gpot = 0.5d0*(mj11*pot1 + (g1-1d0)*mrinv1 + mj12*pot2 + (g2-1d0)*mrinv1)
            end if
            cself = 1.71875d0
         end select
         if (r2 <= 0d0) then
            gacc = 0d0
            gpot = 0d0
            if (.not. ptp(ii)) then
               gpot = -0.5d0*cself*(mj11 + mj12)   ! half the self term: the symmetric loop adds it twice
               if (.not. sym) gpot = 2d0*gpot
            end if
         end if
      end if
      dgx = gacc*dr1
      dgy = gacc*dr2
      dgz = gacc*dr3
      gxs(ii) = gxs(ii) + dgx
      gys(ii) = gys(ii) + dgy
      gzs(ii) = gzs(ii) + dgz
      gps(ii) = gps(ii) + gpot
      if (sym) then
         gxs(jj) = gxs(jj) - dgx*massratio
         gys(jj) = gys(jj) - dgy*massratio
         gzs(jj) = gzs(jj) - dgz*massratio
         gps(jj) = gps(jj) + gpot*massratio
      end if
      end subroutine pair

      end module gravtiles
