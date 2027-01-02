// Gravity with a tree on the GPUs (ngravtree=2).
//
// The tree, its moments and the list of the leaves are made on the CPUs by gravtree.f90 (the same code as ngravtree=1); only the visit
// of the tree is done here.  Physics of ngravtree=1, step by step (see gravtree.f90, routine walk_leaf):
//   - a node S is well separated from a leaf L if  theta^2 r^2 > (size_L + size_S)^2  and  r > size_L + size_S + max(hmax_L, hmax_S),
//     r being the distance of their centres of mass; then the quadrupole of S goes into the Taylor series of the force about the
//     centre of mass of L (m2l_loop);
//   - a leaf S that is not well separated is summed particle by particle with the pair formula of gravpair.f90 (grav_soft), which is
//     Newton's outside the softening of the two particles and the kernel's inside;
//   - any other node is opened.
// The force on a particle of L is the Taylor series at its position plus the sum over the leaves that are near.
//
// How it is done.  One warp for each leaf, one thread for each particle of the leaf.  The visit is cooperative: the warp takes up to 32
// nodes from a stack in shared memory, each lane tests one of them, and ballot/popc put the results in the lists in the order of the
// lanes: the nodes that are well separated (list far), the leaves that are near (list near), and the children of the nodes to open
// (back on the stack).  Nothing in that depends on anything but the tree, so the result of a leaf is the same on any GPU, with any
// number of blocks, and whatever the other leaves are.  The list far is done 32 nodes at a time, one node per lane (compute_m2l), the 20
// coefficients of the Taylor series are summed in the registers of each lane, and added over the lanes at the end of the visit by a
// butterfly of fixed order.  The list near is done one leaf at a time: its particles go to shared memory and every lane sums them for its
// particle (double-single sums).  A leaf with more than 32 particles (only points that coincide can make one) is done in passes of 32.  A leaf with at most 16 lanes at work (particles
// whose force is wanted, in 58% of the leaves of the collision of two stars) does the list two source leaves at a time, the entries e and e+1, one in each half of the warp: the lane
// 16*g+s takes the target particle s of the leaf (its data come by shuffles) and the entry e+g; the sums of the two halves go to the lanes that own the particles and are added there in
// the order of the list, so every lane gets the terms and the sums of the list done a leaf at a time.
//
// Precision.  The positions go as pairs (hi, lo) of floats relative to the centre of mass of the system, as with ngravhilo=1 of the direct
// sum: separations a - b = (a.hi - b.hi) + (a.lo - b.lo) have almost double precision.  The same for the centres of mass of the nodes.
// Moments, Taylor series and pair formulas are in float; there is no double in the inner loops (the Blackwell cards have little FP64).
// The pairs of a source leaf are added in float and the sum of the leaf goes to double-single sums; a near leaf that is farther than every
// softening length is summed without the test of each pair (the same bits).  The result of a particle is added in double (4 double per
// particle: ax, ay, az, potential), in the order of the tree.
//
// Leaves with a very long list.  A leaf that contains a particle with a large softening length (the particles thrown out of a collision) cannot
// accept any node near it: its list of near leaves is the whole system, 40 times the average, and one warp doing it alone makes the kernel last as long as that
// leaf.  The first pass notices it when the list of the near leaves has more than TREE_HEAVY entries at one of the times it is done: it
// does the far field and the entries done until then (the "head") and goes on with the visit, leaving the rest of the list in a pool on the device, in chunks of TREE_CHUNK
// consecutive entries.  A warp that finds no more leaves takes the chunks that are ready (with one device): it sums the entries of the chunk and leaves the sums in the pool; the warp that finishes
// last with a leaf (its visit or one of its chunks) adds the sums of the chunks, in the order of the list, to the head.  The second pass does the chunks that are left when the first
// ends.  A heavy leaf has the same result for any number of blocks, devices and threads.  The pool of the chunks has room for
// n/16 chunks (at least 8192); if it is not enough the call is done again with a larger pool (the result is the same).  The environment variable
// STARSMASHER_TREE_HEAVY replaces TREE_HEAVY, so that a test can make the ordinary models take the path of the heavy leaves.
//
// Sizes: the stack has TREE_STK = 768 entries per warp (the deepest visits of the collisions of two stars of 100000 particles each and of single stars of up to 2000000 particles need
// 370 at most; the shared memory it frees pays for the particles of two source leaves of the list near, see below); when a visit does not fit, gpu_tree_wait_ does the call again with
// kernels that have a stack of TREE_STKLONG = 1024 entries, and keeps them for the next calls (the result is the same); if even that is not enough, gpu_tree_wait_ says so and Fortran
// stops with a message.  The lists of far nodes and near leaves have room for 256 entries and are done when they have more than 224.
//
// The order of the leaves.  The warps take the leaves of the list one after the other, and what a leaf costs goes with the size of its cell (a larger cell has fewer nodes that are
// well separated).  The first pass sorts the leaves by the size of their cell, the largest first (a counting sort on the device), so that the leaves that wait at the end of the
// kernel are the short ones.  The result of a leaf does not depend on when it is done, nor on the order of the leaves that become heavy.
//
// Several devices for one process (ngpuperrank): each takes a run of consecutive leaves from the list of the leaves that have a
// particle to do, divided in proportion to the speed of its first pass measured in the calls before.  The leaves are independent, so the bits do not depend
// on the division.
//
// Point particles (u=0: a black hole, a compact object, the core of a giant).  The mass of one can be 1.e6 times that of the gas, and it multiplies the error of its potential in the total
// energy, so the results of the visit for the point particles (gpu_tree_points_: at most TREE_MAXPT) are replaced by a direct sum over all the particles, in double (k_point_sum, a block
// for each run of TREE_PTCH particles, and k_point_add, which adds the blocks in their order: the same bits on any device).
//
// The interface is in C for the Fortran of gravtree.f90: gpu_tree_reserve_ gives pointers to the (pinned) host buffers that Fortran fills,
// gpu_tree_launch_ queues everything (copies, kernel, copy back) on the devices and returns, gpu_tree_wait_ waits and says if the stack or
// the pool of the chunks had no room.  Nothing is allocated again unless the problem grows.
#include <cassert>
#include <cfloat>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cuda_runtime.h>
#include "cutil.h"

// defined in sph_gpu.cu: the particles of a visit from what that library holds on the device (see gpu_tree_src_)
extern "C" void gpu_sph_tree_fill_(int n, const int *gind, const double *org, float4 *pa, float4 *pb);

// defined in grav_force_direct.cu: the devices of the process when ngpuperrank > 1
namespace SPHgrav
{
  extern int ndev, dev0;
}

#ifndef TREE_WARPS
#define TREE_WARPS 4        // warps (leaves at a time) in a block
#endif
#ifndef TREE_STK
#define TREE_STK 768        // entries of the stack of a warp (the deepest visits measured need 370)
#endif
#ifndef TREE_STKLONG
#define TREE_STKLONG 1024   // the stack of the kernel that does the call again when TREE_STK was not enough
#endif
#ifndef TREE_HEAVY
#define TREE_HEAVY 768      // a leaf whose list of near leaves is longer than this (at one of the times the list is done, see tree_kernel) is divided in chunks
#endif
#ifndef TREE_CHUNK
#define TREE_CHUNK 192      // entries of the list of near leaves in a chunk of a heavy leaf (at most TREE_NEARCAP - 32)
#endif
// The registers of the kernel.  Four blocks of the tree fill 65536 registers of an SM when each thread has 128 (the limit of the launch bounds).  On an H100 (sm_90) the kernel with
// the groups used 118 of them, which is 120 for the allocation: 61440 registers for the four blocks and 4096 left, where the 111 of c65784f leave 8192.  The SPH kernels that run on the
// same device while the tree is done (rho_and_h and the forces with ngpusph) seem to need more than 4096 for a block, and wait: the kernel was 10% faster by itself, but the mean step of
// the whole code with 500000 particles was 5.0% longer with one device and 5.8% with four (the phase of the forces 0.7 ms longer).  With 112 registers the four blocks take 57344 and the
// kernel is as fast, and the step is no longer.  __maxnreg__ takes the place of the launch bounds on sm_90 with CUDA 12.4 or later (not tried on sm_80, which has the same registers).
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ == 900 && (__CUDACC_VER_MAJOR__ > 12 || (__CUDACC_VER_MAJOR__ == 12 && __CUDACC_VER_MINOR__ >= 4))
#define TREE_KERNEL_LIMITS __maxnreg__(112)
#else
#define TREE_KERNEL_LIMITS __launch_bounds__(TREE_WARPS * 32, 4)
#endif
#define TREE_MAXPT 64       // point particles whose force is a direct sum, at most (maxpt of gravtree.f90)
#define TREE_PTCH 1024      // particles that a block of k_point_sum sums
#define TREE_FARCAP 256     // entries of the list of the nodes that are well separated
#define TREE_NEARCAP 256    // entries of the list of the leaves that are near
#define FULLMASK 0xffffffffu
#if TREE_CHUNK > TREE_NEARCAP - 32 || TREE_CHUNK < TREE_NEARCAP / 2
#error "TREE_CHUNK must be from TREE_NEARCAP / 2 to TREE_NEARCAP - 32"
#endif

namespace
{

struct D4
{
  double x, y, z, w;
};

// chunks of heavy leaves found in a call (it goes on counting when the pool is full); err: bit 0 the stack did not have room, bit 1 the
// pool of the chunks was full
struct TreeStats
{
  unsigned long long nchunks;
  int err;
  int pad;
};

struct TreeArgs
{
  const float4 *pa;          // x y z (hi parts) and mass of the particles in the order of the tree
  const float4 *pb;          // x y z (lo parts) and 2h (negative for a point particle)
  const unsigned char *need; // 1 for the particles whose force is wanted
  const float4 *nf;          // 4 float4 for each node: com hi and size; com lo and hmax; mass and qxx qxy qxz; qyy qyz qzz and 0
  int maxnear;               // ngravorder=4: a group of particles with more near leaves than this is divided in two (at most TREE_NEARCAP - 32; 0: none is divided)
  const float4 *no;          // ngravorder=4: 2 float4 more for each node, its third moments without their traces: oxxx oxxy oxxz oxyy; oxyz oyyy oyyz and 0
  const int4 *ni;            // left child, right child (the left one is -1 for a leaf), first and last particle
  const int *work;           // the leaves to do
  int nwork;
  int *counter;
  float theta2;
  D4 *out;
  TreeStats *st;
  int hv;                    // heavy leaves: entries of the list near above which a leaf is divided
  int poolcap;               // chunks that fit in the pool
  int *hcount;               // [0] heavy leaves found so far, [1] chunks found so far (it goes on counting when the pool is full), [2] chunks ready and not taken
  int *counter2;             // the chunks taken
  int4 *hrec;                // for each heavy leaf: leaf, its first chunk in the pool, number of chunks, the last one (-1: one of them found no room in the pool)
  int4 *pdesc;               // for each chunk of the pool: heavy leaf (its place in hrec), number of entries, leaf, and the number of the call (tag), written last: the chunk is ready
  int *cnext;                // for each chunk of the pool: the next one of the same leaf
  int *clist;                // for each chunk of the pool: its TREE_CHUNK places of the list near
  int tag;
  bool early;                // the first pass takes chunks when its leaves are over (only with one device: with several its time gives the division of the leaves, see gpu_tree_wait_)
  int *hdone;                // for each heavy leaf: chunks done, less the number of its chunks when its visit is over (0: all is done)
  D4 *part;                  // for each chunk of the pool: 32 lanes x 4 sums
};

// 1/sqrt(x) without the test for a denormal argument that rsqrtf makes (three instructions more per pair), as the far tiles
// of the direct gravity: the same bits for every normal x, and r^2 of a pair or of a node is zero or not tiny
static __device__ __forceinline__ float rsqrt_ftz(const float x)
{
  float y;
  asm("rsqrt.approx.ftz.f32 %0, %1;" : "=f"(y) : "f"(x));
  return y;
}

// double-single sum, as the direct gravity of this library
struct tds
{
  float x, y;
  __device__ tds() : x(0.0f), y(0.0f) {}
  __device__ __forceinline__ void add(const float v)
  {
    const float vx = x + v;
    y = y - ((vx - x) - v);
    x = vx;
  }
  __device__ __forceinline__ double d() const { return (double)x + (double)y; }
};

// the softening kernels: force and potential factors for q = r/h in [0,1]  (the expressions of gravpair.f90)
template<int NK>
__device__ __forceinline__ void kern_ap(const float q, float &acc, float &pot)
{
  const float q2 = q * q;
  if (NK == 0)
  {
    // the cubic spline
    if (q < 0.5f)
    {
      acc = 10.666666666667f + q2 * (32.0f * q - 38.4f);
      pot = -2.8f + q2 * (5.333333333333f + q2 * (6.4f * q - 9.6f));
    }
    else
    {
      const float iq = 1.0f / q;
      const float q3 = q * q2;
      acc = 21.333333333333f - 48.0f * q + 38.4f * q2 - 10.666666666667f * q3 - 0.066666666667f * (iq * iq * iq);
      pot = -3.2f + 0.066666666667f * iq + q2 * (10.666666666667f + q * (-16.0f + q * (9.6f - 2.133333333333f * q)));
    }
  }
  else if (NK == 1)
  {
    // the Wendland W_{3,3} kernel
    acc = 28.4375f + q2 * (-187.6875f + q2 * (804.375f + q2 * (-4379.375f + q * (9009.0f + q * (-8957.8125f + q * (5005.0f + q * (-1515.9375f + 195.0f * q)))))));
    pot = -3.828125f + q2 * (14.21875f + q2 * (-46.921875f + q2 * (134.0625f + q2 * (-547.421875f + q * (1001.0f + q * (-895.78125f + q * (455.0f + q * (-126.328125f + 15.0f * q))))))));
  }
  else
  {
    // the Wendland C4 kernel
    acc = 20.625f + q2 * (-115.5f + q2 * (618.75f + q * (-1155.0f + q * (962.5f + q * (-396.0f + 65.625f * q)))));
    pot = -3.4375f + q2 * (10.3125f + q2 * (-28.875f + q2 * (103.125f + q * (-165.0f + q * (120.3125f + q * (-44.0f + 6.5625f * q))))));
  }
}

// The pair inside the softening of one of the two particles (grav_soft of gravpair.f90): the acceleration of i from j is gacc*(x_j - x_i)
// and the potential of i gets gpot.  hi, hj: 2h of the two; mj: mass of j; self: j is i itself; flagj: 1 for a gas particle, 0 for a
// point particle.  For a pair at zero distance: no force, and the potential of the particle itself (a point particle does not have it).
template<int NK>
__device__ __forceinline__ void soft_pair(const float r2, const float hi, const float hj, const float mj, const bool self,
                                          const float flagj, float &gacc, float &gpot)
{
  const float invhi = 1.0f / hi, invhj = 1.0f / hj;
  const float mj1i = mj * invhi, mj1j = mj * invhj;
  if (r2 <= 0.0f)
  {
    const float cself = NK == 0 ? 1.4f : (NK == 1 ? 1.9140625f : 1.71875f);
    gacc = 0.0f;
    gpot = -cself * (self ? 1.0f : 0.5f) * flagj * (mj1i + mj1j);
    return;
  }
  const float rinv = rsqrt_ftz(r2);
  const float mrinv1 = rinv * mj;
  const float mrinv3 = rinv * rinv * mrinv1;
  const float r = r2 * rinv;
  const bool inI = r2 <= hi * hi, inJ = r2 <= hj * hj;
  float ai = 0.0f, pi = 0.0f, aj = 0.0f, pj = 0.0f;
  if (inI)
    kern_ap<NK>(r * invhi, ai, pi);
  if (inJ)
    kern_ap<NK>(r * invhj, aj, pj);
  gacc = 0.5f * ((inI ? mj1i * invhi * invhi * ai : mrinv3) + (inJ ? mj1j * invhj * invhj * aj : mrinv3));
  gpot = 0.5f * ((inI ? mj1i * pi : -mrinv1) + (inJ ? mj1j * pj : -mrinv1));
}

// Taylor coefficients of the force at the centre of the leaf from a node with mass q0 and second moments q.., at (dx,dy,dz) from it,
// added to f: f[0:3] the acceleration, [3:9] its derivatives xx xy xz yy yz zz, [9:19] its second derivatives xxx xxy xxz xyy xyz xzz yyy
// yyz yzz zzz, [19] the potential.  The expressions of m2l_loop of gravtree.f90 (after Phantom, kdtree.F90, Dehnen 2002; GPLv3).
__device__ __forceinline__ void m2l_add(float (&f)[20], const float dx, const float dy, const float dz, const float dr1, const float q0,
                                        const float qxx, const float qxy, const float qxz, const float qyy, const float qyz, const float qzz)
{
  const float dr12 = dr1 * dr1;
  const float dx2 = dx * dx, dx3 = dx * dx2, dy2 = dy * dy, dy3 = dy * dy2, dz2 = dz * dz, dz3 = dz * dz2;
  const float g0 = -dr1;
  const float g1 = dr12 * g0;
  const float g2 = -3.0f * dr12 * g1;
  const float g3 = -5.0f * dr12 * g2;
  const float g2dx = g2 * dx, g2dy = g2 * dy, g2dz = g2 * dz;
  const float d31 = 3.0f * g2dx + g3 * dx3;
  const float d32 = g2dy + g3 * dx2 * dy;
  const float d33 = g2dz + g3 * dx2 * dz;
  const float d34 = g2dx + g3 * dy2 * dx;
  const float d35 = g3 * dx * dy * dz;
  const float d36 = g2dx + g3 * dz2 * dx;
  const float d37 = 3.0f * g2dy + g3 * dy3;
  const float d38 = g2dz + g3 * dy2 * dz;
  const float d39 = g2dy + g3 * dz2 * dy;
  const float d310 = 3.0f * g2dz + g3 * dz3;
  const float d21 = g1 + g2 * dx2;
  const float d22 = g2dx * dy;
  const float d23 = g2dx * dz;
  const float d24 = g1 + g2 * dy2;
  const float d25 = g2dy * dz;
  const float d26 = g1 + g2 * dz2;
  const float d11 = g1 * dx, d12 = g1 * dy, d13 = g1 * dz;
  f[0] += d11 * q0 + 0.5f * (d31 * qxx + 2.0f * (d32 * qxy + d33 * qxz + d35 * qyz) + d34 * qyy + d36 * qzz);
  f[1] += d12 * q0 + 0.5f * (d32 * qxx + 2.0f * (d34 * qxy + d35 * qxz + d38 * qyz) + d37 * qyy + d39 * qzz);
  f[2] += d13 * q0 + 0.5f * (d33 * qxx + 2.0f * (d35 * qxy + d36 * qxz + d39 * qyz) + d38 * qyy + d310 * qzz);
  f[3] += d21 * q0;
  f[4] += d22 * q0;
  f[5] += d23 * q0;
  f[6] += d24 * q0;
  f[7] += d25 * q0;
  f[8] += d26 * q0;
  f[9] += d31 * q0;
  f[10] += d32 * q0;
  f[11] += d33 * q0;
  f[12] += d34 * q0;
  f[13] += d35 * q0;
  f[14] += d36 * q0;
  f[15] += d37 * q0;
  f[16] += d38 * q0;
  f[17] += d39 * q0;
  f[18] += d310 * q0;
  f[19] += g0 * q0 - 0.5f * (d21 * qxx + d24 * qyy + d26 * qzz + 2.0f * (d22 * qxy + d23 * qxz + d25 * qyz));
}


// The force and the potential at (dx,dy,dz) from the centre of the leaf from the Taylor series (expand_taylor of gravtree.f90).
__device__ __forceinline__ void expand_taylor(const float (&f)[20], const float dx, const float dy, const float dz, float &fxi, float &fyi,
                                              float &fzi, float &poti)
{
  const float ux = 0.5f * (dx * (dx * f[9] + dy * f[10] + dz * f[11]) + dy * (dx * f[10] + dy * f[12] + dz * f[13]) +
                           dz * (dx * f[11] + dy * f[13] + dz * f[14]));
  const float uy = 0.5f * (dx * (dx * f[10] + dy * f[12] + dz * f[13]) + dy * (dx * f[12] + dy * f[15] + dz * f[16]) +
                           dz * (dx * f[13] + dy * f[16] + dz * f[17]));
  const float uz = 0.5f * (dx * (dx * f[11] + dy * f[13] + dz * f[14]) + dy * (dx * f[13] + dy * f[16] + dz * f[17]) +
                           dz * (dx * f[14] + dy * f[17] + dz * f[18]));
  fxi = f[0] + dx * f[3] + dy * f[4] + dz * f[5] + ux;
  fyi = f[1] + dx * f[4] + dy * f[6] + dz * f[7] + uy;
  fzi = f[2] + dx * f[5] + dy * f[7] + dz * f[8] + uz;
  const float t3 = dx * ux + dy * uy + dz * uz;
  poti = f[19] - (f[0] * dx + f[1] * dy + f[2] * dz) -
         0.5f * (dx * (dx * f[3] + dy * f[4] + dz * f[5]) + dy * (dx * f[4] + dy * f[6] + dz * f[7]) + dz * (dx * f[5] + dy * f[7] + dz * f[8])) -
         t3 / 3.0f;
}

// ngravorder=4: one order more than m2l_add in the expansion (the octupole of the node, the gradient of the force of its quadrupole, the third derivatives of the force of its mass).
// Every tensor of the derivatives of 1/r has no trace, so of each one only the components with at most one z are kept, and the second and third moments of the node are taken without
// their traces.  Added to f: [0] the sum of m/r, [1:4] its gradient, the acceleration, [4:9] its second derivatives xx xy xz yy yz, [9:16] the third ones xxx xxy xxz xyy xyz yyy yyz,
// [16:25] the fourth ones xxxx xxxy xxxz xxyy xxyz xyyy xyyz yyyy yyyz.  (m2l4_loop of gravtree.f90 has the same expressions.)
__device__ __forceinline__ void m2l4_add(float (&f)[25], const float dx, const float dy, const float dz, const float dr1, const float4 q0, const float4 q1, const float4 o0, const float4 o1)
{
  const float m = q0.x;
  const float dr2 = dr1 * dr1;
  const float u3 = dr1 * dr2, u5 = 3.0f * u3 * dr2, u7 = 5.0f * u5 * dr2, u9 = 7.0f * u7 * dr2;
  // the quadrupole without its trace, times the vector from the node to the leaf
  const float t = (q0.y + q1.x + q1.z) * (1.0f / 3.0f);
  const float qxx = q0.y - t, qyy = q1.x - t, qzz = q1.z - t, qxy = q0.z, qxz = q0.w, qyz = q1.y;
  const float px = qxx * dx + qxy * dy + qxz * dz;
  const float py = qxy * dx + qyy * dy + qyz * dz;
  const float pz = qxz * dx + qyz * dy + qzz * dz;
  const float s2 = px * dx + py * dy + pz * dz;
  // the octupole times the same vector, twice
  const float xx = dx * dx, yy = dy * dy, zz = dz * dz, xy = dx * dy, xz = dx * dz, yz = dy * dz;
  const float oxxx = o0.x, oxxy = o0.y, oxxz = o0.z, oxyy = o0.w, oxyz = o1.x, oyyy = o1.y, oyyz = o1.z;
  const float oxzz = -(oxxx + oxyy), oyzz = -(oxxy + oyyy), ozzz = -(oxxz + oyyz);
  const float wx = oxxx * xx + oxyy * yy + oxzz * zz + 2.0f * (oxxy * xy + oxxz * xz + oxyz * yz);
  const float wy = oxxy * xx + oyyy * yy + oyzz * zz + 2.0f * (oxyy * xy + oxyz * xz + oyyz * yz);
  const float wz = oxxz * xx + oyyz * yy + ozzz * zz + 2.0f * (oxyz * xy + oxzz * xz + oyzz * yz);
  const float s3 = wx * dx + wy * dy + wz * dz;
  f[0] += m * dr1 + 0.5f * u5 * s2 + (1.0f / 6.0f) * u7 * s3;
  const float c1 = -(m * u3 + 0.5f * u7 * s2 + (1.0f / 6.0f) * u9 * s3);
  const float h7 = 0.5f * u7;
  f[1] += c1 * dx + u5 * px + h7 * wx;
  f[2] += c1 * dy + u5 * py + h7 * wy;
  f[3] += c1 * dz + u5 * pz + h7 * wz;
  const float mu5 = m * u5, mu7 = m * u7, mu9 = m * u9;
  const float c2 = mu5 + 0.5f * u9 * s2, e2 = m * u3 + h7 * s2;
  f[4] += c2 * xx - e2 - 2.0f * u7 * dx * px + u5 * qxx;
  f[5] += c2 * xy - u7 * (dx * py + dy * px) + u5 * qxy;
  f[6] += c2 * xz - u7 * (dx * pz + dz * px) + u5 * qxz;
  f[7] += c2 * yy - e2 - 2.0f * u7 * dy * py + u5 * qyy;
  f[8] += c2 * yz - u7 * (dy * pz + dz * py) + u5 * qyz;
  const float ax = mu5 - mu7 * xx, ay = mu5 - mu7 * yy;
  f[9] += dx * (ax + 2.0f * mu5);
  f[10] += dy * ax;
  f[11] += dz * ax;
  f[12] += dx * ay;
  f[13] -= mu7 * xy * dz;
  f[14] += dy * (ay + 2.0f * mu5);
  f[15] += dz * ay;
  const float bx = mu9 * xx - mu7, by = mu9 * yy - mu7;
  f[16] += xx * (bx - 5.0f * mu7) + 3.0f * mu5;
  f[17] += xy * (bx - 2.0f * mu7);
  f[18] += xz * (bx - 2.0f * mu7);
  f[19] += bx * yy - mu7 * xx + mu5;
  f[20] += yz * bx;
  f[21] += xy * (by - 2.0f * mu7);
  f[22] += xz * by;
  f[23] += yy * (by - 5.0f * mu7) + 3.0f * mu5;
  f[24] += yz * (by - 2.0f * mu7);
}

// The force and the potential at (x,y,z) from the centre of the leaf from the series of m2l4_add (expand4 of gravtree.f90)
__device__ __forceinline__ void expand4(const float (&f)[25], const float x, const float y, const float z, float &fxi, float &fyi, float &fzi, float &poti)
{
  // the fourth derivatives times the vector: a tensor of three indices without trace
  const float axxx = f[16] * x + f[17] * y + f[18] * z;
  const float axxy = f[17] * x + f[19] * y + f[20] * z;
  const float axxz = f[18] * x + f[20] * y - (f[16] + f[19]) * z;
  const float axyy = f[19] * x + f[21] * y + f[22] * z;
  const float axyz = f[20] * x + f[22] * y - (f[17] + f[21]) * z;
  const float ayyy = f[21] * x + f[23] * y + f[24] * z;
  const float ayyz = f[22] * x + f[24] * y - (f[19] + f[23]) * z;
  // times the vector again, and the third derivatives times it: two indices
  const float bxx = axxx * x + axxy * y + axxz * z, bxy = axxy * x + axyy * y + axyz * z, bxz = axxz * x + axyz * y - (axxx + axyy) * z;
  const float byy = axyy * x + ayyy * y + ayyz * z, byz = axyz * x + ayyz * y - (axxy + ayyy) * z;
  const float cxx = f[9] * x + f[10] * y + f[11] * z, cxy = f[10] * x + f[12] * y + f[13] * z, cxz = f[11] * x + f[13] * y - (f[9] + f[12]) * z;
  const float cyy = f[12] * x + f[14] * y + f[15] * z, cyz = f[13] * x + f[15] * y - (f[10] + f[14]) * z;
  // the terms of the acceleration of order 1, 2 and 3
  const float gx = f[4] * x + f[5] * y + f[6] * z, gy = f[5] * x + f[7] * y + f[8] * z, gz = f[6] * x + f[8] * y - (f[4] + f[7]) * z;
  const float hx = cxx * x + cxy * y + cxz * z, hy = cxy * x + cyy * y + cyz * z, hz = cxz * x + cyz * y - (cxx + cyy) * z;
  const float ix = bxx * x + bxy * y + bxz * z, iy = bxy * x + byy * y + byz * z, iz = bxz * x + byz * y - (bxx + byy) * z;
  fxi = f[1] + gx + 0.5f * hx + (1.0f / 6.0f) * ix;
  fyi = f[2] + gy + 0.5f * hy + (1.0f / 6.0f) * iy;
  fzi = f[3] + gz + 0.5f * hz + (1.0f / 6.0f) * iz;
  poti = -(f[0] + (x * (f[1] + 0.5f * gx + (1.0f / 6.0f) * hx + (1.0f / 24.0f) * ix) + y * (f[2] + 0.5f * gy + (1.0f / 6.0f) * hy + (1.0f / 24.0f) * iy) +
                   z * (f[3] + 0.5f * gz + (1.0f / 6.0f) * hz + (1.0f / 24.0f) * iz)));
}

// The far field of a leaf with the expansion of order 3 (as Phantom) or of order 4 (O4: ngravorder=4)
template<bool O4>
struct Far
{
  static const int N = 20;
  static __device__ __forceinline__ void add(float (&f)[N], const TreeArgs &a, const int s, const float dx, const float dy, const float dz, const float dr1)
  {
    const float4 q0 = __ldg(&a.nf[4 * s + 2]), q1 = __ldg(&a.nf[4 * s + 3]);
    m2l_add(f, dx, dy, dz, dr1, q0.x, q0.y, q0.z, q0.w, q1.x, q1.y, q1.z);
  }
  static __device__ __forceinline__ void eval(const float (&f)[N], const float dx, const float dy, const float dz, float &fx, float &fy, float &fz, float &pt)
  {
    expand_taylor(f, dx, dy, dz, fx, fy, fz, pt);
  }
};
template<>
struct Far<true>
{
  static const int N = 25;
  static __device__ __forceinline__ void add(float (&f)[N], const TreeArgs &a, const int s, const float dx, const float dy, const float dz, const float dr1)
  {
    m2l4_add(f, dx, dy, dz, dr1, __ldg(&a.nf[4 * s + 2]), __ldg(&a.nf[4 * s + 3]), __ldg(&a.no[2 * s]), __ldg(&a.no[2 * s + 1]));
  }
  static __device__ __forceinline__ void eval(const float (&f)[N], const float dx, const float dy, const float dz, float &fx, float &fy, float &fz, float &pt)
  {
    expand4(f, dx, dy, dz, fx, fy, fz, pt);
  }
};

// A chunk of a heavy leaf, or -1 if none is ready.  In the first pass the chunks are written while others are taken: hcount[2] is the number of chunks that are ready and not taken, and
// only a warp that has taken one off it gets the next number, so the numbers given are never more than the chunks written.  The chunk of that number can be one that is still being written
// (they are not finished in their order): its warp is at work and waits for nothing, so it comes.  A warp can leave with a chunk still there: the second pass (no leaves) does it.
__device__ inline int take_chunk(const TreeArgs &a)
{
  if (a.nwork == 0)
  {
    const int c = atomicAdd(a.counter2, 1);
    return c < min(__ldcg(&a.hcount[1]), a.poolcap) ? c : -1;
  }
  if (!a.early || *(volatile int *)&a.hcount[2] <= 0) return -1;
  if (atomicAdd(&a.hcount[2], -1) <= 0)
  {
    atomicAdd(&a.hcount[2], 1);
    return -1;
  }
  const int c = atomicAdd(a.counter2, 1);
  while (*(volatile int *)&a.pdesc[c].w != a.tag) { }
  __threadfence();
  return c;
}

// ngravorder=4: a group of particles of a leaf that is ready to be visited (see tree_loop), or -1 if there is none.  hcount[2] is the number of them that are ready and not taken; it is never
// below zero, so a warp that has written one and comes here after its own group finds it, unless another warp has taken it: none is left behind.
__device__ inline int take_group(const TreeArgs &a)
{
  if (a.nwork != 0 && !a.early) return -1;
  int v = *(volatile int *)&a.hcount[2];
  while (v > 0)
  {
    const int o = atomicCAS(&a.hcount[2], v, v - 1);
    if (o == v)
    {
      const int c = atomicAdd(a.counter2, 1);
      while (*(volatile int *)&a.pdesc[c].w != a.tag) { }
      __threadfence();
      return c;
    }
    v = o;
  }
  return -1;
}

// What the kernel does.  CHUNK = false: the leaves, one warp for each leaf of the list work.  A leaf whose list of near leaves is very long (more than a.hv entries at one of the times the
// list is done) is not done to the end by its warp: the near leaves that were already done (the first of the list, in the order of the visit) are its "head", added to the far field and
// written to out; the others go to the pool, in chunks of TREE_CHUNK consecutive entries of the list.  CHUNK = true: the chunks, until there is none; the entries of a chunk are summed and
// the sums go to part.  The warp that is the last to finish with a leaf (its visit or one of its chunks) adds the sums of its chunks, in their order, to the head, so the result does not
// depend on who did what, nor on the number of devices.
// CUT (ngravorder=4 and a.maxnear > 0): nothing is done in chunks.  A leaf with more than a.maxnear near leaves is one whose particles are far apart, or have a large softening length: its warp stops the
// visit, divides the particles in two groups at the middle of the longest side of their box, goes on with the first one, which has its own centre, size and softening length, and leaves the second
// one to any warp that has no more leaves (CHUNK = true: the groups).  A group is divided again by the same rule, down to one particle.  What is done depends on the positions and the smoothing lengths only.
template<int NK, bool CHUNK, int STK, bool O4, bool CUT>
__device__ __forceinline__ void tree_loop(const TreeArgs &a, const int lane, int *const stk, int *const farl, int *const nearl, float4 *const ta, float4 *const tb)
{
  const unsigned lt = (1u << lane) - 1u;
  const float th2 = a.theta2;
  const bool LIST = CHUNK && !CUT;      // the chunks of the lists of the heavy leaves
  const bool GROUP = CHUNK && CUT;      // the groups of the leaves that were divided

  for (;;)
  {
    int w = 0, leaf, hslot = 0, ncn = 0;
    if (lane == 0)
      w = GROUP ? take_group(a) : LIST ? take_chunk(a) : atomicAdd(a.counter, 1);
    w = __shfl_sync(FULLMASK, w, 0);
    if (CHUNK)
    {
      if (w < 0)
        break;
      __syncwarp();      // (lane 0 has seen that the chunk is written: a shuffle alone does not order what the other lanes read)
      const int4 pd = __ldcg(&a.pdesc[w]);
      hslot = pd.x;
      ncn = pd.y;
      leaf = pd.z;
    }
    else
    {
      if (w >= a.nwork)
        break;
      leaf = __ldg(&a.work[w]);
    }
    const int4 li = __ldg(&a.ni[leaf]);
    const int l0 = li.z, u0 = li.w;
    float4 La = __ldg(&a.nf[4 * leaf]), Lb = __ldg(&a.nf[4 * leaf + 1]);     // the centre, the size and the largest 2h of what is visited: the leaf, or a group of its particles (CUT)
    // a leaf of more than 32 particles (only points that coincide can make one) is done in passes of 32 and is never divided in chunks
    const bool onepass = (u0 - l0) < 32;

    // the particles of the leaf in passes of 32 (one pass but for points that coincide)
    for (int c0 = l0; c0 <= u0; c0 += 32)
    {
      const int pidx = c0 + lane;
      const bool has = pidx <= u0;
      const bool want = has && __ldg(&a.need[pidx]) != 0;
      const unsigned wantmask = __ballot_sync(FULLMASK, want);
      if (wantmask == 0)
        continue;
      float4 qa = make_float4(0.0f, 0.0f, 0.0f, 0.0f), qb = qa;
      if (has)
      {
        qa = __ldg(&a.pa[pidx]);
        qb = __ldg(&a.pb[pidx]);
      }
      const float hi = fabsf(qb.w);
      const float h2i = hi * hi;

      // CUT: the lanes of the group that is visited (all of them: the leaf), and if it has to be divided
      unsigned gm = GROUP ? (unsigned)ncn : FULLMASK;
      bool cut = false;
      for (;;)       // (more than once only if the group is divided)
      {
      if (CUT && (cut || gm != FULLMASK))
      {
        const float4 Na = __ldg(&a.nf[4 * leaf]), Nb = __ldg(&a.nf[4 * leaf + 1]);
        if (gm == FULLMASK)
          gm = __ballot_sync(FULLMASK, has);
        const float vx = (qa.x - Na.x) + (qb.x - Nb.x), vy = (qa.y - Na.y) + (qb.y - Nb.y), vz = (qa.z - Na.z) + (qb.z - Nb.z);
        float x0, y0, z0, x1, y1, z1;
        bool in;
        for (;;)
        {
          in = (gm >> lane) & 1u;
          x0 = in ? vx : FLT_MAX; y0 = in ? vy : FLT_MAX; z0 = in ? vz : FLT_MAX;
          x1 = in ? vx : -FLT_MAX; y1 = in ? vy : -FLT_MAX; z1 = in ? vz : -FLT_MAX;
          for (int o = 16; o > 0; o >>= 1)
          {
            x0 = fminf(x0, __shfl_xor_sync(FULLMASK, x0, o)); y0 = fminf(y0, __shfl_xor_sync(FULLMASK, y0, o)); z0 = fminf(z0, __shfl_xor_sync(FULLMASK, z0, o));
            x1 = fmaxf(x1, __shfl_xor_sync(FULLMASK, x1, o)); y1 = fmaxf(y1, __shfl_xor_sync(FULLMASK, y1, o)); z1 = fmaxf(z1, __shfl_xor_sync(FULLMASK, z1, o));
          }
          if (!cut)
            break;
          cut = false;
          const float ex = x1 - x0, ey = y1 - y0, ez = z1 - z0;
          const int ax = ez > fmaxf(ex, ey) ? 2 : ey > ex ? 1 : 0;
          const float v = ax == 0 ? vx : ax == 1 ? vy : vz;
          const float mid = 0.5f * (ax == 0 ? x0 + x1 : ax == 1 ? y0 + y1 : z0 + z1);
          unsigned m1 = __ballot_sync(FULLMASK, in && v <= mid);
          if (m1 == 0u || m1 == gm)       // (points that coincide: the first half of them)
          {
            const int half = __popc(gm) / 2;
            m1 = __ballot_sync(FULLMASK, in && __popc(gm & lt) < half);
          }
          const unsigned m2 = gm & ~m1;
          gm = (wantmask & m1) ? m1 : m2;
          if ((wantmask & m1) && (wantmask & m2) && lane == 0)
          {
            // the second one is for any warp
            const int b = atomicAdd(&a.hcount[1], 1);
            atomicAdd(&a.st->nchunks, 1ull);
            if (b < a.poolcap)
            {
              a.pdesc[b].y = (int)m2;
              a.pdesc[b].z = leaf;
              __threadfence();
              *(volatile int *)&a.pdesc[b].w = a.tag;
              __threadfence();
              atomicAdd(&a.hcount[2], 1);
            }
            else
              atomicOr(&a.st->err, 2);
          }
          __syncwarp();
        }
        const float cx = 0.5f * (x0 + x1), cy = 0.5f * (y0 + y1), cz = 0.5f * (z0 + z1);
        const float rx = vx - cx, ry = vy - cy, rz = vz - cz;
        float rr = in ? rx * rx + ry * ry + rz * rz : 0.0f, hm = in ? hi : 0.0f;
        for (int o = 16; o > 0; o >>= 1)
        {
          rr = fmaxf(rr, __shfl_xor_sync(FULLMASK, rr, o));
          hm = fmaxf(hm, __shfl_xor_sync(FULLMASK, hm, o));
        }
        La.w = sqrtf(rr) * 1.000001f;
        Lb = make_float4(Nb.x + cx, Nb.y + cy, Nb.z + cz, hm);
      }
      const unsigned needmask = CUT ? (wantmask & gm) : wantmask;
      const bool nd_i = (needmask >> lane) & 1u;

      // A leaf with at most 16 lanes at work (in the second pass too: the chunk of the list of a heavy leaf) does its list near two entries at a time (flush_near_grp): the lane 16*g + s of the warp, s < nt, takes the
      // target particle s of the leaf (the s-th lane that has its force wanted), whose data come here by shuffles, and the source leaf e + g of the list.  oslot: the number of the
      // target particle of this lane in that numbering, to fetch its sums from the half of the warp that did them.
      const int ntg = __popc(needmask);
      const bool grp = onepass && ntg <= 16;
      float4 gqa = qa, gqb = qb;
      int gpid = pidx;
      bool gsv = false;
      const int oslot = __popc(needmask & ((1u << lane) - 1u));
      if (grp)
      {
        const int slot = lane & 15;
        gsv = slot < ntg;
        unsigned m = needmask;
        for (int i = 0; i < slot && m != 0u; ++i)
          m &= m - 1u;
        const int gsrc = (m != 0u ? __ffs(m) : __ffs(needmask)) - 1;
        gqa.x = __shfl_sync(FULLMASK, qa.x, gsrc);
        gqa.y = __shfl_sync(FULLMASK, qa.y, gsrc);
        gqa.z = __shfl_sync(FULLMASK, qa.z, gsrc);
        gqb.x = __shfl_sync(FULLMASK, qb.x, gsrc);
        gqb.y = __shfl_sync(FULLMASK, qb.y, gsrc);
        gqb.z = __shfl_sync(FULLMASK, qb.z, gsrc);
        gqb.w = __shfl_sync(FULLMASK, qb.w, gsrc);
        gpid = c0 + gsrc;
      }

      float f[Far<O4>::N];
#pragma unroll
      for (int k = 0; k < Far<O4>::N; k++)
        f[k] = 0.0f;
      tds sax, say, saz, spt;
      int sp = 1;
      int nfar = 0, nnear = 0;
      int nflushed = 0;       // the entries of the list near that were done
      bool heavy = false;

      // the list far: 32 nodes at a time, a node for each lane.  fin: the last time (the lanes without node do nothing)
      auto flush_far = [&](const bool fin)
      {
        const int ng = fin ? ((nfar + 31) >> 5) : (nfar >> 5);
        for (int g = 0; g < ng; ++g)
        {
          const int idx = (g << 5) + lane;
          if (idx < nfar)
          {
            const int s = farl[idx];
            const float4 sa = __ldg(&a.nf[4 * s]), sb = __ldg(&a.nf[4 * s + 1]);
            const float dx = (La.x - sa.x) + (Lb.x - sb.x);
            const float dy = (La.y - sa.y) + (Lb.y - sb.y);
            const float dz = (La.z - sa.z) + (Lb.z - sb.z);
            const float dr1 = rsqrt_ftz(dx * dx + dy * dy + dz * dz);
            Far<O4>::add(f, a, s, dx, dy, dz, dr1);
          }
        }
        if (fin)
        {
          nfar = 0;
        }
        else
        {
          const int done = ng << 5;
          const int rem = nfar - done;
          int tmp = 0;
          if (lane < rem)
            tmp = farl[done + lane];
          __syncwarp();
          if (lane < rem)
            farl[lane] = tmp;
          __syncwarp();
          nfar = rem;
        }
      };

      // the list near: a leaf at a time, its particles to shared memory, every lane sums them for its particle (from the entry e0 on)
      auto flush_near_from = [&](const int e0)
      {
        for (int e = e0; e < nnear; ++e)
        {
          const int ent = nearl[e];
          const int s = ent & 0x3fffffff;
          const bool lean = (ent & 0x40000000) != 0;
          const int4 si = __ldg(&a.ni[s]);
          for (int t0 = si.z; t0 <= si.w; t0 += 32)
          {
            const int cn = min(32, si.w - t0 + 1);
            if (lane < cn)
            {
              ta[lane] = __ldg(&a.pa[t0 + lane]);
              tb[lane] = __ldg(&a.pb[t0 + lane]);
            }
            __syncwarp();
            if (nd_i)
            {
              float px = 0.0f, py = 0.0f, pz = 0.0f, pp = 0.0f;
#define TACC_X(v) px += (v)
#define TACC_Y(v) py += (v)
#define TACC_Z(v) pz += (v)
#define TACC_P(v) pp += (v)
              if (lean)
              {
// unrolled twice, not four times: with four the kernel that has the group is 40-80% slower on the H100 with CUDA 12.6, where it uses all the 128 registers that the launch bounds allow (118 with these factors)
#pragma unroll 2
                for (int k = 0; k < cn; ++k)
                {
                  const float4 ja = ta[k], jb = tb[k];
                  const float dx = (ja.x - qa.x) + (jb.x - qb.x);
                  const float dy = (ja.y - qa.y) + (jb.y - qb.y);
                  const float dz = (ja.z - qa.z) + (jb.z - qb.z);
                  const float r2 = dx * dx + dy * dy + dz * dz;
                  const float rinv = rsqrt_ftz(r2);
                  const float mr1 = rinv * ja.w;
                  const float mr3 = rinv * rinv * mr1;
                  TACC_X(mr3 * dx);
                  TACC_Y(mr3 * dy);
                  TACC_Z(mr3 * dz);
                  TACC_P(-mr1);
                }
              }
              else
              {
// not unrolled: the loop with the test of each pair holds the softened pair, and on the H100 the unrolled copies of it made the kernel slower (the factors were chosen on the three GPUs, see the commit)
#pragma unroll 1
              for (int k = 0; k < cn; ++k)
              {
                const float4 ja = ta[k], jb = tb[k];
                const float dx = (ja.x - qa.x) + (jb.x - qb.x);
                const float dy = (ja.y - qa.y) + (jb.y - qb.y);
                const float dz = (ja.z - qa.z) + (jb.z - qb.z);
                const float r2 = dx * dx + dy * dy + dz * dz;
                const float hj = fabsf(jb.w);
                const float h2j = hj * hj;
                if (r2 >= fmaxf(h2i, h2j))
                {
                  const float rinv = rsqrt_ftz(r2);
                  const float mr1 = rinv * ja.w;
                  const float mr3 = rinv * rinv * mr1;
                  TACC_X(mr3 * dx);
                  TACC_Y(mr3 * dy);
                  TACC_Z(mr3 * dz);
                  TACC_P(-mr1);
                }
                else
                {
                  float gacc, gpot;
                  soft_pair<NK>(r2, hi, hj, ja.w, t0 + k == pidx, jb.w >= 0.0f ? 1.0f : 0.0f, gacc, gpot);
                  TACC_X(gacc * dx);
                  TACC_Y(gacc * dy);
                  TACC_Z(gacc * dz);
                  TACC_P(gpot);
                }
              }
              }
              sax.add(px);
              say.add(py);
              saz.add(pz);
              spt.add(pp);
#undef TACC_X
#undef TACC_Y
#undef TACC_Z
#undef TACC_P
            }
            __syncwarp();
          }
        }
        nnear = 0;
      };

      // the list near, two entries at a time (grp): the entries e and e+1, in the two halves of the warp.  The sums of the two halves go to the lanes that own the particles and are
      // added there in the order of the entries, so each lane gets the sums of the list done an entry at a time, with the same terms in the same order.  A half that has no entry (the
      // end of the list) does nothing and an entry with more than 32 particles (points that coincide) sends the rest of the list to flush_near_from.
      auto flush_near_grp = [&]()
      {
        const int g = lane >> 4;
        const int j = lane & 15;
        const float hig = fabsf(gqb.w);
        const float h2ig = hig * hig;
        for (int e = 0; e < nnear; e += 2)
        {
          const int ge = e + g;
          const bool have = ge < nnear;
          int ent = 0x40000000;
          int4 si = make_int4(0, 0, 0, -1);
          if (have)
          {
            ent = nearl[ge];
            si = __ldg(&a.ni[ent & 0x3fffffff]);
          }
          const bool lean = (ent & 0x40000000) != 0;
          const int cne = si.w - si.z + 1;     // 0 for a half without entry
          if (__any_sync(FULLMASK, cne > 32))
          {
            flush_near_from(e);
            return;
          }
          const int t0 = si.z;
          if (j < cne)
          {
            ta[g * 32 + j] = __ldg(&a.pa[t0 + j]);
            tb[g * 32 + j] = __ldg(&a.pb[t0 + j]);
          }
          if (j + 16 < cne)
          {
            ta[g * 32 + 16 + j] = __ldg(&a.pa[t0 + 16 + j]);
            tb[g * 32 + 16 + j] = __ldg(&a.pb[t0 + 16 + j]);
          }
          __syncwarp();
          const int cn0 = __shfl_sync(FULLMASK, cne, 0), cn1 = __shfl_sync(FULLMASK, cne, 16);
          const int cmin = min(cn0, cn1), cmax = max(cn0, cn1);
          const bool alllean = __all_sync(FULLMASK, lean);
          float px = 0.0f, py = 0.0f, pz = 0.0f, pp = 0.0f;
          if (gsv)
          {
            const float4 *const tga = ta + g * 32;
            const float4 *const tgb = tb + g * 32;
#define TACC_X(v) px += (v)
#define TACC_Y(v) py += (v)
#define TACC_Z(v) pz += (v)
#define TACC_P(v) pp += (v)
#define GRP_LEAN_BODY                                                          \
  {                                                                            \
    const float4 ja = tga[k], jb = tgb[k];                                     \
    const float dx = (ja.x - gqa.x) + (jb.x - gqb.x);                          \
    const float dy = (ja.y - gqa.y) + (jb.y - gqb.y);                          \
    const float dz = (ja.z - gqa.z) + (jb.z - gqb.z);                          \
    const float r2 = dx * dx + dy * dy + dz * dz;                              \
    const float rinv = rsqrt_ftz(r2);                                             \
    const float mr1 = rinv * ja.w;                                             \
    const float mr3 = rinv * rinv * mr1;                                       \
    TACC_X(mr3 * dx);                                                          \
    TACC_Y(mr3 * dy);                                                          \
    TACC_Z(mr3 * dz);                                                          \
    TACC_P(-mr1);                                                              \
  }
#define GRP_TEST_BODY                                                          \
  {                                                                            \
    const float4 ja = tga[k], jb = tgb[k];                                     \
    const float dx = (ja.x - gqa.x) + (jb.x - gqb.x);                          \
    const float dy = (ja.y - gqa.y) + (jb.y - gqb.y);                          \
    const float dz = (ja.z - gqa.z) + (jb.z - gqb.z);                          \
    const float r2 = dx * dx + dy * dy + dz * dz;                              \
    const float hj = fabsf(jb.w);                                              \
    const float h2j = hj * hj;                                                 \
    if (r2 >= fmaxf(h2ig, h2j))                                                \
    {                                                                          \
      const float rinv = rsqrt_ftz(r2);                                           \
      const float mr1 = rinv * ja.w;                                           \
      const float mr3 = rinv * rinv * mr1;                                     \
      TACC_X(mr3 * dx);                                                        \
      TACC_Y(mr3 * dy);                                                        \
      TACC_Z(mr3 * dz);                                                        \
      TACC_P(-mr1);                                                            \
    }                                                                          \
    else                                                                       \
    {                                                                          \
      float gacc, gpot;                                                        \
      soft_pair<NK>(r2, hig, hj, ja.w, t0 + k == gpid, jb.w >= 0.0f ? 1.0f : 0.0f, gacc, gpot); \
      TACC_X(gacc * dx);                                                       \
      TACC_Y(gacc * dy);                                                       \
      TACC_Z(gacc * dz);                                                       \
      TACC_P(gpot);                                                            \
    }                                                                          \
  }
            if (alllean)
            {
// unrolled twice, as the loop above
#pragma unroll 2
              for (int k = 0; k < cmin; ++k)
                GRP_LEAN_BODY
              for (int k = cmin; k < cmax; ++k)
                if (k < cne)
                  GRP_LEAN_BODY
            }
            else
            {
// not unrolled, as the loop above with the test
#pragma unroll 1
              for (int k = 0; k < cmin; ++k)
                GRP_TEST_BODY
              for (int k = cmin; k < cmax; ++k)
                if (k < cne)
                  GRP_TEST_BODY
            }
#undef GRP_LEAN_BODY
#undef GRP_TEST_BODY
#undef TACC_X
#undef TACC_Y
#undef TACC_Z
#undef TACC_P
          }
          // the sums of the entries e and e+1 to the lane that owns the particle, in this order
#pragma unroll
          for (int gg = 0; gg < 2; ++gg)
          {
            const int sl = gg * 16 + oslot;
            const float vx = __shfl_sync(FULLMASK, px, sl);
            const float vy = __shfl_sync(FULLMASK, py, sl);
            const float vz = __shfl_sync(FULLMASK, pz, sl);
            const float vp = __shfl_sync(FULLMASK, pp, sl);
            if (nd_i && e + gg < nnear)
            {
              sax.add(vx);
              say.add(vy);
              saz.add(vz);
              spt.add(vp);
            }
          }
          __syncwarp();
        }
        nnear = 0;
      };

      auto flush_near = [&]()
      {
        if (grp)
          flush_near_grp();
        else
          flush_near_from(0);
      };

      // the first cn entries of the list near of a heavy leaf to the pool, as its next chunk; those after them move to the start of the list
      auto emit = [&](const int cn)
      {
        int b = 0;
        if (lane == 0)
          b = atomicAdd(&a.hcount[1], 1);
        b = __shfl_sync(FULLMASK, b, 0);
        const bool room = b < a.poolcap;
        if (room)
        {
          for (int i = lane; i < cn; i += 32)
            a.clist[(size_t)b * TREE_CHUNK + i] = nearl[i];
          __threadfence();
        }
        __syncwarp();
        if (lane == 0)
        {
          int4 hr = a.hrec[hslot];
          if (room)
          {
            if (hr.z == 0)     hr.y = b;
            else if (hr.w >= 0) a.cnext[hr.w] = b;
            a.pdesc[b].x = hslot;
            a.pdesc[b].y = cn;
            a.pdesc[b].z = leaf;
            __threadfence();
            *(volatile int *)&a.pdesc[b].w = a.tag;
            __threadfence();
            atomicAdd(&a.hcount[2], 1);
          }
          hr.w = room && (hr.z == 0 || hr.w >= 0) ? b : -1;
          ++hr.z;
          a.hrec[hslot] = hr;
        }
        nnear -= cn;
        for (int i = lane; i < nnear; i += 32)
          nearl[i] = nearl[cn + i];
        __syncwarp();
      };

      // the sums of the chunks of a heavy leaf added to its head, by the warp that is the last to finish with it
      auto finish_heavy = [&]()
      {
        __threadfence();
        __syncwarp();
        if (nd_i)
        {
          const int4 hr = __ldcg(&a.hrec[hslot]);
          double tx = 0.0, ty = 0.0, tz = 0.0, tp = 0.0;
          for (int c = 0, b = hr.y; c < hr.z; ++c)
          {
            const double *pp = reinterpret_cast<const double *>(a.part + ((size_t)b * 32 + lane));
            tx += __ldcg(pp);
            ty += __ldcg(pp + 1);
            tz += __ldcg(pp + 2);
            tp += __ldcg(pp + 3);
            if (c + 1 < hr.z) b = __ldcg(&a.cnext[b]);
          }
          const double *ph = reinterpret_cast<const double *>(a.out + pidx);
          D4 o;
          o.x = __ldcg(ph) + tx;
          o.y = __ldcg(ph + 1) + ty;
          o.z = __ldcg(ph + 2) + tz;
          o.w = __ldcg(ph + 3) + tp;
          a.out[pidx] = o;
        }
      };

      if (LIST)
      {
        // the list near is the one of the chunk, and there is no visit
        for (int i = lane; i < ncn; i += 32)
          nearl[i] = __ldcg(&a.clist[(size_t)w * TREE_CHUNK + i]);
        nnear = ncn;
        __syncwarp();
      }

      // the visit
      if (!LIST && lane == 0)
        stk[0] = 0;
      __syncwarp();
      while (!LIST && sp > 0)
      {
        const int np = min(sp, 32);
        const bool act = lane < np;
        int s = 0;
        if (act)
          s = stk[sp - 1 - lane];
        __syncwarp();
        sp -= np;
        bool isfar = false, isleaf = false, isopen = false, safe = false;
        int lcn = 0, rcn = 0;
        if (act)
        {
          const float4 sa = __ldg(&a.nf[4 * s]), sb = __ldg(&a.nf[4 * s + 1]);
          const int4 si = __ldg(&a.ni[s]);
          const float dx = (La.x - sa.x) + (Lb.x - sb.x);
          const float dy = (La.y - sa.y) + (Lb.y - sb.y);
          const float dz = (La.z - sa.z) + (Lb.z - sb.z);
          const float r2 = dx * dx + dy * dy + dz * dz;
          const float sz = La.w + sa.w;
          const float rc = sz + fmaxf(Lb.w, sb.w);
          const bool ok = (th2 * r2 > sz * sz) && (r2 > rc * rc);
          isfar = ok;
          isleaf = !ok && si.x < 0;
          isopen = !ok && si.x >= 0;
          // a leaf that fails the angle but is farther than every softening length: all its pairs with the particles of this leaf are Newtonian
          safe = r2 > rc * rc * 1.00002f;
          lcn = si.x;
          rcn = si.y;
        }
        const unsigned mf = __ballot_sync(FULLMASK, isfar);
        const unsigned mn = __ballot_sync(FULLMASK, isleaf);
        const unsigned mo = __ballot_sync(FULLMASK, isopen);
        const int nopen = __popc(mo);
        const bool ovf = (sp + 2 * nopen > STK);
        if (ovf && lane == 0)
          atomicOr(&a.st->err, 1);
        if (isfar)
          farl[nfar + __popc(mf & lt)] = s;
        if (isleaf)
          nearl[nnear + __popc(mn & lt)] = safe ? (s | 0x40000000) : s;
        nfar += __popc(mf);
        nnear += __popc(mn);
        if (isopen && !ovf)
        {
          // the right child below the left one: the left one is taken first
          const int p = sp + 2 * __popc(mo & lt);
          stk[p] = rcn;
          stk[p + 1] = lcn;
        }
        sp = ovf ? 0 : sp + 2 * nopen;
        __syncwarp();
        if (CUT && nnear > a.maxnear && onepass && (gm & (gm - 1u)) != 0u && l0 < u0)
        {
          cut = true;
          break;
        }
        if (nfar > TREE_FARCAP - 32)
          flush_far(false);
        if (nnear > TREE_NEARCAP - 32)
        {
          // a leaf with a very long list of near leaves is not done here: from the first time the list is that long on, the entries go to the pool
          if (!CUT && onepass && !heavy && nflushed + nnear > a.hv)
          {
            heavy = true;
            if (lane == 0)
            {
              hslot = atomicAdd(&a.hcount[0], 1);
              a.hrec[hslot] = make_int4(leaf, 0, 0, 0);
              a.hdone[hslot] = 0;
            }
            hslot = __shfl_sync(FULLMASK, hslot, 0);
          }
          if (heavy)
            emit(TREE_CHUNK);
          else
          {
            nflushed += nnear;
            flush_near();
          }
        }
      }
      if (CUT && cut)
        continue;
      if (!LIST)
        flush_far(true);
      if (!heavy)
        flush_near();
      if (LIST)
      {
        // the sums of this chunk
        if (nd_i)
        {
          D4 pr;
          pr.x = sax.d();
          pr.y = say.d();
          pr.z = saz.d();
          pr.w = spt.d();
          a.part[(size_t)w * 32 + lane] = pr;
        }
        __threadfence();
        __syncwarp();
        int last = 0;
        if (lane == 0)
          last = atomicAdd(&a.hdone[hslot], 1) == -1 ? 1 : 0;
        if (__shfl_sync(FULLMASK, last, 0))
          finish_heavy();
        break;
      }
      if (heavy)
      {
        if (nnear > TREE_CHUNK)
          emit(TREE_CHUNK);
        if (nnear > 0)
          emit(nnear);
      }

      // the coefficients of the Taylor series added over the lanes, in an order that is always the same
#pragma unroll
      for (int k = 0; k < Far<O4>::N; k++)
      {
        float v = f[k];
#pragma unroll
        for (int o = 16; o > 0; o >>= 1)
          v += __shfl_xor_sync(FULLMASK, v, o);
        f[k] = v;
      }
      if (nd_i)
      {
        const float dx = (qa.x - La.x) + (qb.x - Lb.x);
        const float dy = (qa.y - La.y) + (qb.y - Lb.y);
        const float dz = (qa.z - La.z) + (qb.z - Lb.z);
        float tx, ty, tz, tp;
        Far<O4>::eval(f, dx, dy, dz, tx, ty, tz, tp);
        D4 o;
        o.x = sax.d() + (double)tx;
        o.y = say.d() + (double)ty;
        o.z = saz.d() + (double)tz;
        o.w = spt.d() + (double)tp;
        a.out[pidx] = o;
      }
      if (heavy)
      {
        // the head is there: the visit of this leaf is over
        __threadfence();
        __syncwarp();
        int last = 0;
        if (lane == 0)
        {
          const int4 hr = a.hrec[hslot];
          atomicAdd(&a.st->nchunks, (unsigned long long)hr.z);
          if (hr.w < 0)
            atomicOr(&a.st->err, 2);
          else
            last = atomicAdd(&a.hdone[hslot], -hr.z) == hr.z ? 1 : 0;
        }
        if (__shfl_sync(FULLMASK, last, 0))
          finish_heavy();
      }
      break;
      }
    }
  }
}

// The kernel: the leaves, and then the chunks of the heavy ones that are ready (take_chunk).  The second pass is the same kernel with no leaves (nwork = 0): the chunks that the first one has
// left.  The two loops are apart, not one loop for both: what one needs does not take registers from the other.
template<int NK, int STK, bool O4, bool CUT>
__global__ void TREE_KERNEL_LIMITS tree_kernel(const TreeArgs a)
{
  __shared__ int s_stk[TREE_WARPS][STK];
  __shared__ int s_far[TREE_WARPS][TREE_FARCAP];
  __shared__ int s_near[TREE_WARPS][TREE_NEARCAP];
  __shared__ float4 s_ta[TREE_WARPS][64];     // the source particles of an entry of the list near, or of two (the leaf with at most 16 lanes at work): 32 for each half of the warp
  __shared__ float4 s_tb[TREE_WARPS][64];
  const int lane = threadIdx.x & 31;
  const int wid = threadIdx.x >> 5;
  if (a.nwork > 0)
    tree_loop<NK, false, STK, O4, CUT>(a, lane, s_stk[wid], s_far[wid], s_near[wid], s_ta[wid], s_tb[wid]);
  tree_loop<NK, true, STK, O4, CUT>(a, lane, s_stk[wid], s_far[wid], s_near[wid], s_ta[wid], s_tb[wid]);
}

// ---------------------------------------------------------------------------------------------------------------------------
// the order of the leaves of the first pass
//
// The warps take the leaves of the list work one after the other, and a leaf costs from half to five times the average (the cost goes with the size of its cell: a larger cell has
// fewer nodes that are well separated).  Taken in the order of the tree, the last leaves are as likely to be long as short ones, and the kernel waits for the longest of them at the end
// (30% of the time on the collisions of two stars of 100000 particles each).  The leaves are taken from the largest cell to the smallest, which is much closer to the best order
// (longest first).  The sort is a counting sort of the size of the cell, in classes of an eighth of an octave, made on the device before the first pass.  The result of a leaf does
// not depend on when it is done (nor on the order of the leaves that become heavy), so this changes the time only.
// ---------------------------------------------------------------------------------------------------------------------------
#define TREE_SORTB 2048
#ifndef TREE_SORTMAX
#define TREE_SORTMAX 32      // the first pass is sorted when it has no more leaves than this for each warp that can be resident
#endif

__device__ __forceinline__ int size_class(const float4 *nf, const int leaf)
{
  return min(max(__float_as_int(__ldg(&nf[4 * leaf].w)) >> 20, 0), TREE_SORTB - 1);
}

// the lanes of the warp (all 32 active) that hold the same c as this one, a bit for each.  The instruction for it needs compute capability 7.0:
// older cards (Pascal: 6.x) compare with the lanes one after the other
__device__ __forceinline__ unsigned same_as_mine(int c)
{
#if __CUDA_ARCH__ >= 700
  return __match_any_sync(0xffffffffu, c);
#else
  unsigned m = 0;
  for (int q = 0; q < 32; q++) m |= (unsigned)(__shfl_sync(0xffffffffu, c, q) == c) << q;
  return m;
#endif
}

// the number of leaves of each class (the lanes of a warp that have the same class add together: one atomic for them all)
__global__ void k_sort_count(const int *work, const float4 *nf, const int n, int *cnt)
{
  __shared__ int sh[TREE_SORTB];
  for (int i = threadIdx.x; i < TREE_SORTB; i += blockDim.x)
    sh[i] = 0;
  __syncthreads();
  const int lane = threadIdx.x & 31;
  for (int i0 = blockIdx.x * blockDim.x; i0 < n; i0 += gridDim.x * blockDim.x)
  {
    const int i = i0 + threadIdx.x;
    const bool v = i < n;
    const int c = v ? size_class(nf, __ldg(&work[i])) : -1;
    const unsigned m = same_as_mine(c);
    if (v && lane == __ffs(m) - 1)
      atomicAdd(&sh[c], __popc(m));
  }
  __syncthreads();
  for (int i = threadIdx.x; i < TREE_SORTB; i += blockDim.x)
    if (sh[i] != 0)
      atomicAdd(&cnt[i], sh[i]);
}

// 2h of the particles and the largest 2h of the nodes, which came after the rest (gpu_tree_send_), put in their places
__global__ void k_put_h(const int n, const int nnode, const float *ph, const float *nh, float4 *pb, float4 *nf)
{
  for (int i = blockIdx.x * blockDim.x + threadIdx.x; i < n || i < nnode; i += gridDim.x * blockDim.x)
  {
    if (i < n) pb[i].w = ph[i];
    if (i < nnode) nf[4 * i + 1].w = nh[i];
  }
}

// The largest 2h of the nodes, made on the device (gpu_tree_src_).  k_tree_up0: the parent of each node (-1 for the root), and nothing arrived yet (-1) at any node.  k_tree_up: a thread for each leaf takes
// the largest 2h of its particles and goes up the tree.  At a node the first of the two children to arrive leaves its value and ends, the second one finds it there and goes on with the larger of
// the two: the maximum does not depend on which comes first, and the value goes from a thread to the other in the atomic operation itself.
__global__ void k_tree_up0(const int nnode, const int4 *ni, int *up, int *half)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nnode) return;
  half[k] = -1;
  if (k == 0) up[0] = -1;
  const int4 c = ni[k];
  if (c.x >= 0) { up[c.x] = k; up[c.y] = k; }
}

__global__ void k_tree_up(const int nnode, const int4 *ni, const float4 *pb, const int *up, int *half, float4 *nf)
{
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nnode) return;
  const int4 c = ni[k];
  if (c.x >= 0) return;
  float h = 0.0f;
  for (int i = c.z; i <= c.w; i++) h = fmaxf(h, fabsf(pb[i].w));
  for (;;)
  {
    nf[4 * k + 1].w = h;
    k = up[k];
    if (k < 0) return;
    const int o = atomicExch(&half[k], __float_as_int(h));      // (2h is not negative: its bits are never -1)
    if (o == -1) return;
    h = fmaxf(h, __int_as_float(o));
  }
}

// for each class, the place of its first leaf in the new list: the classes with the larger cells come first (one block of 1024 threads, two classes each)
__global__ void k_sort_scan(int *cnt)
{
  __shared__ int tot[32];
  const int t = threadIdx.x;
  const int c0 = TREE_SORTB - 1 - 2 * t, c1 = c0 - 1;      // the two classes of this thread, from the last class down
  const int v0 = cnt[c0], v1 = cnt[c1];
  int x = v0 + v1;
  // inclusive scan of x over the 1024 threads: in each warp, then over the warps
  const int lane = t & 31, wid = t >> 5;
  for (int o = 1; o < 32; o <<= 1)
  {
    const int y = __shfl_up_sync(0xffffffffu, x, o);
    if (lane >= o)
      x += y;
  }
  if (lane == 31)
    tot[wid] = x;
  __syncthreads();
  if (wid == 0)
  {
    int w = tot[lane];
    for (int o = 1; o < 32; o <<= 1)
    {
      const int y = __shfl_up_sync(0xffffffffu, w, o);
      if (lane >= o)
        w += y;
    }
    tot[lane] = w;
  }
  __syncthreads();
  const int incl = x + (wid > 0 ? tot[wid - 1] : 0);
  const int excl = incl - (v0 + v1);
  cnt[c0] = excl;
  cnt[c1] = excl + v0;
}

// the leaves to their places (within a class the order is the one of the atomic counter: it does not matter); the lanes of a warp with the same class take their places with one atomic
__global__ void k_sort_put(const int *work, const float4 *nf, const int n, int *pos, int *out)
{
  const int lane = threadIdx.x & 31;
  for (int i0 = blockIdx.x * blockDim.x; i0 < n; i0 += gridDim.x * blockDim.x)
  {
    const int i = i0 + threadIdx.x;
    const bool v = i < n;
    int leaf = 0, c = -1;
    if (v)
    {
      leaf = __ldg(&work[i]);
      c = size_class(nf, leaf);
    }
    const unsigned m = same_as_mine(c);
    const int lead = __ffs(m) - 1;
    int base = 0;
    if (v && lane == lead)
      base = atomicAdd(&pos[c], __popc(m));
    base = __shfl_sync(0xffffffffu, base, lead);
    if (v)
      out[base + __popc(m & ((1u << lane) - 1u))] = leaf;
  }
}

// ---------------------------------------------------------------------------------------------------------------------------
// the host side
// ---------------------------------------------------------------------------------------------------------------------------

// host buffers (pinned, portable: every device of the process copies from and to them)
float4 *h_pa = NULL, *h_pb = NULL, *h_nf = NULL;
float4 *h_no = NULL;                // the third moments of the nodes (ngravorder=4)
size_t cap_no = 0;
bool t_o4 = false;                  // the tree of the next launch has them (gpu_tree_order4_)
int t_maxnear = 0;                  // and the number of near leaves above which a group is divided (0: none)
unsigned char *h_need = NULL;
int4 *h_ni = NULL;
int *h_work = NULL;
D4 *h_out = NULL;
bool t_leave = false;       // the next launch leaves the results on the device (gpu_tree_leave_)
bool t_here = true;         // the results of the last visit are, or will be when it has been waited for, in h_out
float *h_ph = NULL, *h_nh = NULL;   // 2h of the particles and of the nodes, when the rest was sent before them (gpu_tree_send_)
int *h_gind = NULL;                 // the particle at each place of the tree, from 1 (gpu_tree_order_buf_)
size_t cap_gind = 0;
size_t cap_n = 0, cap_node = 0;

// the softening kernels in double: force and potential factors for q = r/h in [0,1]  (the expressions of gravpair.f90)
__device__ __forceinline__ void kern_ap_d(const int nk, const double q, double &acc, double &pot)
{
  const double q2 = q * q;
  if (nk == 0)
  {
    if (q < 0.5)
    {
      acc = 10.666666666667 + q2 * (32.0 * q - 38.4);
      pot = -2.8 + q2 * (5.333333333333 + q2 * (6.4 * q - 9.6));
    }
    else
    {
      const double iq = 1.0 / q;
      const double q3 = q * q2;
      acc = 21.333333333333 - 48.0 * q + 38.4 * q2 - 10.666666666667 * q3 - 0.066666666667 * (iq * iq * iq);
      pot = -3.2 + 0.066666666667 * iq + q2 * (10.666666666667 + q * (-16.0 + q * (9.6 - 2.133333333333 * q)));
    }
  }
  else if (nk == 1)
  {
    acc = 28.4375 + q2 * (-187.6875 + q2 * (804.375 + q2 * (-4379.375 + q * (9009.0 + q * (-8957.8125 + q * (5005.0 + q * (-1515.9375 + 195.0 * q)))))));
    pot = -3.828125 + q2 * (14.21875 + q2 * (-46.921875 + q2 * (134.0625 + q2 * (-547.421875 + q * (1001.0 + q * (-895.78125 + q * (455.0 + q * (-126.328125 + 15.0 * q))))))));
  }
  else
  {
    acc = 20.625 + q2 * (-115.5 + q2 * (618.75 + q * (-1155.0 + q * (962.5 + q * (-396.0 + 65.625 * q)))));
    pot = -3.4375 + q2 * (10.3125 + q2 * (-28.875 + q2 * (103.125 + q * (-165.0 + q * (120.3125 + q * (-44.0 + 6.5625 * q))))));
  }
}

// The force on point particle ip[p] from the particles b*TREE_PTCH .. of the order of the tree: block (b, p), 256 threads, each one sums every 256th of them, and the sums of the threads
// are added two by two.  The pair formula of gravpair.f90 (grav_soft).
struct PointList
{
  int np, n, nk, nch;      // the points, the particles, the softening kernel, the blocks for each point
  int ip[TREE_MAXPT];
};

__global__ void k_point_sum(const float4 *pa, const float4 *pb, const PointList l, D4 *part)
{
  __shared__ D4 sh[256];
  const int b = blockIdx.x, t = threadIdx.x, i = l.ip[blockIdx.y];
  const double xi = (double)pa[i].x + (double)pb[i].x, yi = (double)pa[i].y + (double)pb[i].y, zi = (double)pa[i].z + (double)pb[i].z;
  const double hi = fabs((double)pb[i].w);
  const int e = min(l.n, (b + 1) * TREE_PTCH);
  double sx = 0.0, sy = 0.0, sz = 0.0, sp = 0.0;
  for (int j = b * TREE_PTCH + t; j < e; j += 256)
  {
    const float4 a = pa[j], c = pb[j];
    const double dx = ((double)a.x + (double)c.x) - xi, dy = ((double)a.y + (double)c.y) - yi, dz = ((double)a.z + (double)c.z) - zi;
    const double r2 = dx * dx + dy * dy + dz * dz, m = (double)a.w, hj = fabs((double)c.w);
    const bool inI = r2 <= hi * hi, inJ = r2 <= hj * hj;
    double g, p;
    if (r2 <= 0.0)
    {
      // no force; the potential of a gas particle at the same place (the point particle itself, and another one, have none)
      const double cself = l.nk == 0 ? 1.4 : (l.nk == 1 ? 1.9140625 : 1.71875);
      g = 0.0;
      p = c.w < 0.0f ? 0.0 : -cself * 0.5 * (m / hi + m / hj);
    }
    else
    {
      const double r = sqrt(r2), ri = 1.0 / r;
      const double m1 = m * ri, m3 = m1 * ri * ri;
      double gi = m3, gj = m3, pi = -m1, pj = -m1, ac, po;
      if (inI)
      {
        kern_ap_d(l.nk, r / hi, ac, po);
        gi = m / (hi * hi * hi) * ac;
        pi = m / hi * po;
      }
      if (inJ)
      {
        kern_ap_d(l.nk, r / hj, ac, po);
        gj = m / (hj * hj * hj) * ac;
        pj = m / hj * po;
      }
      g = 0.5 * (gi + gj);
      p = 0.5 * (pi + pj);
    }
    sx += g * dx;
    sy += g * dy;
    sz += g * dz;
    sp += p;
  }
  sh[t].x = sx;
  sh[t].y = sy;
  sh[t].z = sz;
  sh[t].w = sp;
  for (int s = 128; s > 0; s >>= 1)
  {
    __syncthreads();
    if (t < s)
    {
      sh[t].x += sh[t + s].x;
      sh[t].y += sh[t + s].y;
      sh[t].z += sh[t + s].z;
      sh[t].w += sh[t + s].w;
    }
  }
  if (t == 0) part[blockIdx.y * l.nch + b] = sh[0];
}

// The blocks of each point particle added in their order, one thread for each of them; the sum takes the place of what the visit found (if its force is wanted).
__global__ void k_point_add(const unsigned char *need, const PointList l, const D4 *part, D4 *out)
{
  const int p = blockIdx.x * 32 + threadIdx.x;
  if (p >= l.np || !need[l.ip[p]]) return;
  D4 s = part[p * l.nch];
  for (int b = 1; b < l.nch; b++)
  {
    const D4 q = part[p * l.nch + b];
    s.x += q.x;
    s.y += q.y;
    s.z += q.z;
    s.w += q.w;
  }
  out[l.ip[p]] = s;
}

// what a device holds
struct TreeDev
{
  int dev, nsm;
  float4 *pa, *pb, *nf;
  float4 *no;             // room for cno nodes
  size_t cno;
  float *ph, *nh;
  unsigned char *need;
  int4 *ni;
  int *work, *work2, *sortcnt;     // the leaves to do, as the host gave them, and in the order of the first pass; the classes of the counting sort
  D4 *out;
  int *counter;
  TreeStats *st;
  size_t cn, cnode, cwork;
  cudaEvent_t e1, e3, em, em2; // after the copies to the device, after the first pass, after the copy back, after the second pass
  bool events;
  // heavy leaves: the counter of the second pass, the counts, the records of the heavy leaves, the pool of the chunks
  int *counter2, *hcount, *hdone;
  int4 *hrec, *pdesc;
  int *cnext, *clist;
  D4 *part;
  size_t poolcap;
  int *gind;              // the particle at each place of the tree (gpu_tree_send_order_): room for cgind
  size_t cgind;
  int *up, *half;         // the parent of each node, and what the first child has left there (k_tree_up): room for cup nodes
  size_t cup;
  size_t needall;         // need is 1 for the first needall particles
  D4 *ptpart;             // the sums of the blocks of the point particles (k_point_sum): room for cpt of them
  size_t cpt;
  int tag;                // the number of the last call (see TreeArgs)
  TreeArgs a1, a2;        // the arguments of the two passes of the last call (to do it again with a larger pool)
  int nk;
  int off, cnt;      // the leaves of this call: work[off .. off+cnt)
  int plo, phi;      // the particles of those leaves: plo .. phi (0-based, in the order of the tree)
  int nlaunch;
  bool longstk;      // the stack of TREE_STK was not enough once: the kernels with TREE_STKLONG are used from then on
  TreeDev() : dev(0), nsm(0), pa(NULL), pb(NULL), nf(NULL), no(NULL), cno(0), ph(NULL), nh(NULL), need(NULL), ni(NULL), work(NULL), work2(NULL), sortcnt(NULL), out(NULL), counter(NULL), st(NULL),
              cn(0), cnode(0), cwork(0), events(false), counter2(NULL), hcount(NULL), hdone(NULL), hrec(NULL), pdesc(NULL), cnext(NULL), clist(NULL), part(NULL), poolcap(0),
              gind(NULL), cgind(0), up(NULL), half(NULL), cup(0), needall(0), ptpart(NULL), cpt(0), tag(0),
              nk(0), off(0), cnt(0), plo(0), phi(-1), nlaunch(0), longstk(false) { memset(&a1, 0, sizeof(a1)); memset(&a2, 0, sizeof(a2)); }
};

// heavy leaves: the threshold above which a leaf is divided in chunks.  The environment variable STARSMASHER_TREE_HEAVY replaces it, so
// that a test can make the ordinary models take the path of the heavy leaves
int t_hv = TREE_HEAVY;
// STARSMASHER_TREE_POOL=k (for a test): every call starts with a pool of k chunks, so that the calls that need more are done again
size_t t_pool = 0;
bool t_env_read = false;

void read_env()
{
  if (t_env_read)
    return;
  t_env_read = true;
  const char *e = getenv("STARSMASHER_TREE_HEAVY");
  if (e && atoi(e) > 0) t_hv = atoi(e);
  e = getenv("STARSMASHER_TREE_POOL");
  if (e && atoi(e) > 0) t_pool = (size_t)atoi(e);
}

std::vector<TreeDev> tdev;
std::vector<double> tspeed;      // leaves per ms of each device, relative to the fastest, smoothed over the calls
int t_first = 0, t_nd = 1;       // the devices of the call in flight
int t_pending = 0;
int t_sent = 0, t_sn = 0, t_snode = 0, t_swork = 0;   // gpu_tree_send_ has queued the copies of a tree of t_sn particles, t_snode nodes and t_swork leaves
int t_nwork = 0;
int t_order = 0;                 // the order of a tree of this many particles has been sent (gpu_tree_send_order_)
bool t_src = false;              // the particles of the next launch are made on the device (gpu_tree_src_), with their positions from t_org
double t_org[3] = {0.0, 0.0, 0.0};
PointList t_pt;                  // the point particles of the next launch (gpu_tree_points_; none: np = 0, as the static storage starts)
TreeStats *t_host_st = NULL;      // pinned: one for each device, where the counts come back (the copy is asynchronous)

void free_host()
{
  if (h_pa) cudaFreeHost(h_pa);
  if (h_pb) cudaFreeHost(h_pb);
  if (h_nf) cudaFreeHost(h_nf);
  if (h_need) cudaFreeHost(h_need);
  if (h_ni) cudaFreeHost(h_ni);
  if (h_work) cudaFreeHost(h_work);
  if (h_out) cudaFreeHost(h_out);
  if (h_ph) cudaFreeHost(h_ph);
  if (h_nh) cudaFreeHost(h_nh);
  h_ph = h_nh = NULL;
  h_pa = h_pb = h_nf = NULL;
  h_need = NULL;
  h_ni = NULL;
  h_work = NULL;
  h_out = NULL;
}

void *hostalloc(const size_t bytes)
{
  void *p = NULL;
  CUDA_SAFE_CALL(cudaHostAlloc(&p, std::max<size_t>(bytes, 64), cudaHostAllocPortable));
  assert(p);
  return p;
}

// the pool of the chunks of the heavy leaves of a device: room for cap chunks
void set_pool(TreeDev &d, const size_t cap)
{
  if (d.part) { cudaFree(d.part); cudaFree(d.pdesc); cudaFree(d.cnext); cudaFree(d.clist); }
  CUDA_SAFE_CALL(cudaMalloc((void **)&d.part, cap * 32 * sizeof(D4)));
  CUDA_SAFE_CALL(cudaMalloc((void **)&d.pdesc, cap * sizeof(int4)));
  CUDA_SAFE_CALL(cudaMemset(d.pdesc, 0, cap * sizeof(int4)));      // (no chunk is ready: the calls count from 1)
  CUDA_SAFE_CALL(cudaMalloc((void **)&d.cnext, cap * sizeof(int)));
  CUDA_SAFE_CALL(cudaMalloc((void **)&d.clist, cap * TREE_CHUNK * sizeof(int)));
  d.poolcap = cap;
}

void ensure_dev(TreeDev &d, const size_t n, const size_t nnode, const size_t nwork)
{
  CUDA_SAFE_CALL(cudaSetDevice(d.dev));
  if (!d.events)
  {
    CUDA_SAFE_CALL(cudaEventCreate(&d.e1));
    CUDA_SAFE_CALL(cudaEventCreate(&d.e3));
    CUDA_SAFE_CALL(cudaEventCreate(&d.em));
    CUDA_SAFE_CALL(cudaEventCreateWithFlags(&d.em2, cudaEventDisableTiming));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.counter, sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.counter2, sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.sortcnt, TREE_SORTB * sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.hcount, 3 * sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.st, sizeof(TreeStats)));
    int nsm = 0;
    CUDA_SAFE_CALL(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, d.dev));
    d.nsm = nsm;
    d.events = true;
  }
  if (n > d.cn)
  {
    if (d.pa) { cudaFree(d.pa); cudaFree(d.pb); cudaFree(d.need); cudaFree(d.out); cudaFree(d.ph); }
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.pa, n * sizeof(float4)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.pb, n * sizeof(float4)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.need, n));
    d.needall = 0;
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.ph, n * sizeof(float)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.out, n * sizeof(D4)));
    d.cn = n;
  }
  // (with room to grow, as the buffers of the host have: the leaves and the nodes of a tree are never as many as those of the last one, and to free a buffer the device has to end all the
  // kernels it has queued)
  if (nnode > d.cnode)
  {
    const size_t c = nnode + nnode / 4;
    if (d.nf) { cudaFree(d.nf); cudaFree(d.ni); cudaFree(d.nh); }
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.nf, c * 4 * sizeof(float4)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.ni, c * sizeof(int4)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.nh, c * sizeof(float)));
    d.cnode = c;
  }
  if (t_o4 && nnode > d.cno)
  {
    const size_t c = nnode + nnode / 4;
    if (d.no) cudaFree(d.no);
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.no, c * 2 * sizeof(float4)));
    d.cno = c;
  }
  if (nwork > d.cwork)
  {
    const size_t c = nwork + nwork / 4;
    if (d.work) { cudaFree(d.work); cudaFree(d.work2); cudaFree(d.hrec); cudaFree(d.hdone); }
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.work, c * sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.work2, c * sizeof(int)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.hrec, c * sizeof(int4)));
    CUDA_SAFE_CALL(cudaMalloc((void **)&d.hdone, c * sizeof(int)));
    d.cwork = c;
  }
  const size_t pool = t_pool ? t_pool : std::max((size_t)8192, n / 16);
  if (pool > d.poolcap || (t_pool && pool != d.poolcap))
    set_pool(d, pool);
}

template<int NK, int STK, bool O4, bool CUT>
void launch_variant(TreeDev &d, const TreeArgs &args)
{
  int occ = 0;
  CUDA_SAFE_CALL(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, tree_kernel<NK, STK, O4, CUT>, TREE_WARPS * 32, 0));
  occ = std::max(occ, 1);
  // the first pass has a block for four leaves of the call (not more than can be resident); the second pass does not know how many chunks there are, and the leaves of a device are few when it
  // holds heavy leaves (see the speed in gpu_tree_wait_), so it has as many blocks as can be resident
  const bool second = args.nwork == 0;
  const int blocks = second ? std::max(1, occ * d.nsm) : std::max(1, std::min(occ * d.nsm, (args.nwork + TREE_WARPS - 1) / TREE_WARPS));
  TreeArgs a = args;
  if (!second && args.nwork > blocks * TREE_WARPS && args.nwork <= TREE_SORTMAX * blocks * TREE_WARPS)
  {
    // more leaves than warps, and not more than TREE_SORTMAX for each warp: they are taken from the largest cell to the smallest (with fewer leaves than warps every leaf has a warp, and
    // with many for each warp the wait at the end is a small part of the time, so the sort would cost more than it gives: 2% of the call for a star of 2000000 particles on an H100)
    CUDA_SAFE_CALL(cudaMemsetAsync(d.sortcnt, 0, TREE_SORTB * sizeof(int), 0));
    const int sb = std::min(64, (args.nwork + 255) / 256);
    k_sort_count<<<sb, 256>>>(args.work, args.nf, args.nwork, d.sortcnt);
    k_sort_scan<<<1, 1024>>>(d.sortcnt);
    k_sort_put<<<sb, 256>>>(args.work, args.nf, args.nwork, d.sortcnt, d.work2);
    a.work = d.work2;
  }
  tree_kernel<NK, STK, O4, CUT><<<blocks, TREE_WARPS * 32>>>(a);
}

template<int STK, bool O4, bool CUT>
void launch_nk_stk(TreeDev &d, const TreeArgs &args, const int nk)
{
  if (nk == 0)      launch_variant<0, STK, O4, CUT>(d, args);
  else if (nk == 1) launch_variant<1, STK, O4, CUT>(d, args);
  else              launch_variant<2, STK, O4, CUT>(d, args);
}

template<int STK>
void launch_order(TreeDev &d, const TreeArgs &args, const int nk)
{
  if (args.no && args.maxnear > 0) launch_nk_stk<STK, true, true>(d, args, nk);
  else if (args.no)                launch_nk_stk<STK, true, false>(d, args, nk);
  else                             launch_nk_stk<STK, false, false>(d, args, nk);
}

void launch_nk(TreeDev &d, const TreeArgs &args, const int nk)
{
  if (d.longstk) launch_order<TREE_STKLONG>(d, args, nk);
  else           launch_order<TREE_STK>(d, args, nk);
}

// the two passes of a call on a device: the leaves, then the chunks of the heavy leaves that are left
void launch_two(TreeDev &d)
{
  CUDA_SAFE_CALL(cudaMemsetAsync(d.counter2, 0, sizeof(int), 0));
  d.a1.tag = d.a2.tag = ++d.tag;
  launch_nk(d, d.a1, d.nk);
  CUDA_SAFE_CALL(cudaGetLastError());
  CUDA_SAFE_CALL(cudaEventRecord(d.em, 0));
  launch_nk(d, d.a2, d.nk);
  CUDA_SAFE_CALL(cudaGetLastError());
  // the point particles: a direct sum takes the place of their results (those of the other devices are not read by the host)
  if (t_pt.np > 0)
  {
    k_point_sum<<<dim3(t_pt.nch, t_pt.np), 256>>>(d.pa, d.pb, t_pt, d.ptpart);
    k_point_add<<<(t_pt.np + 31) / 32, 32>>>(d.need, t_pt, d.ptpart, d.out);
    CUDA_SAFE_CALL(cudaGetLastError());
  }
  CUDA_SAFE_CALL(cudaEventRecord(d.em2, 0));
}

// the call of a device done again (a longer stack, or a larger pool, is set): the counts are cleared, the two passes are launched, the result and the counts come back
void redo_call(TreeDev &d, const int k)
{
  CUDA_SAFE_CALL(cudaMemsetAsync(d.counter, 0, sizeof(int), 0));
  CUDA_SAFE_CALL(cudaMemsetAsync(d.st, 0, sizeof(TreeStats), 0));
  CUDA_SAFE_CALL(cudaMemsetAsync(d.hcount, 0, 3 * sizeof(int), 0));
  launch_two(d);
  CUDA_SAFE_CALL(cudaMemcpyAsync(h_out + d.plo, d.out + d.plo, (size_t)(d.phi - d.plo + 1) * sizeof(D4), cudaMemcpyDeviceToHost, 0));
  CUDA_SAFE_CALL(cudaMemcpyAsync(&t_host_st[k], d.st, sizeof(TreeStats), cudaMemcpyDeviceToHost, 0));
  CUDA_SAFE_CALL(cudaDeviceSynchronize());
  if (t_nd == 1) t_here = true;
}

// the division of nw leaves among nd devices in proportion to their speed (largest remainder; one leaf at least for each when there are enough)
void divide_work(const int nw, const int nd, std::vector<int> &cnt)
{
  cnt.assign(nd, 0);
  double sw = 0.0;
  for (int k = 0; k < nd; k++)
    sw += tspeed[k] > 0.0 ? tspeed[k] : 1.0;
  std::vector<double> rem(nd);
  int given = 0;
  for (int k = 0; k < nd; k++)
  {
    const double q = nw * (tspeed[k] > 0.0 ? tspeed[k] : 1.0) / sw;
    cnt[k] = (int)q;
    rem[k] = q - cnt[k];
    given += cnt[k];
  }
  while (given < nw)
  {
    int kb = 0;
    for (int k = 1; k < nd; k++)
      if (rem[k] > rem[kb]) kb = k;
    cnt[kb]++;
    rem[kb] = -1.0;
    given++;
  }
  if (nw >= nd)
    for (int k = 0; k < nd; k++)
      if (cnt[k] == 0)
      {
        int kb = 0;
        for (int q = 1; q < nd; q++)
          if (cnt[q] > cnt[kb]) kb = q;
        cnt[kb]--;
        cnt[k]++;
      }
}

// the devices of the calls: their number, and the first one (cur: the current device)
int tree_devices(const int cur, int &first)
{
  const int nd = SPHgrav::ndev > 1 ? SPHgrav::ndev : 1;
  first = nd > 1 ? SPHgrav::dev0 : cur;
  if ((int)tdev.size() != nd || t_first != first)
  {
    tdev.assign(nd, TreeDev());
    tspeed.assign(nd, 1.0);
    for (int k = 0; k < nd; k++)
      tdev[k].dev = first + k;
  }
  t_first = first;
  return nd;
}

} // namespace

extern "C"
{
  // 1 if this library can do the gravity with a tree (the Metal one and the stubs of the cpu build say 0)
  void gpu_tree_available_(int *ok)
  {
    *ok = 1;
  }

  // pointers to the host buffers for n particles and nnode nodes, which Fortran fills:
  //   pa(4,n) real*4: x y z (hi parts), mass;  pb(4,n) real*4: x y z (lo parts), 2h (negative for a point particle)
  //   need(n) integer*1;  nf(16,nnode) real*4;  ni(4,nnode) integer*4;  work(n) integer*4;
  //   out(4,n) real*8: the result, in the order of the tree
  // They are made again only if they are too small.
  void gpu_tree_reserve_(int *n_, int *nnode_, void **pa, void **pb, void **pneed, void **pnf, void **pni, void **pwork, void **pout)
  {
    const size_t n = *n_, nnode = *nnode_;
    if (t_sent)
    {
      // (a tree that was sent and never visited: its copies must not find these buffers half written, or gone)
      CUDA_SAFE_CALL(cudaSetDevice(tdev[0].dev));
      CUDA_SAFE_CALL(cudaDeviceSynchronize());
      t_sent = 0;
    }
    if (n > cap_n || nnode > cap_node || h_pa == NULL)
    {
      free_host();
      const size_t nn = std::max(n + n / 8, (size_t)1024);
      const size_t nnd = std::max(nnode + nnode / 4, (size_t)1024);
      h_pa = (float4 *)hostalloc(nn * sizeof(float4));
      h_pb = (float4 *)hostalloc(nn * sizeof(float4));
      h_need = (unsigned char *)hostalloc(nn);
      h_nf = (float4 *)hostalloc(nnd * 4 * sizeof(float4));
      h_ni = (int4 *)hostalloc(nnd * sizeof(int4));
      h_work = (int *)hostalloc(nn * sizeof(int));
      h_out = (D4 *)hostalloc(nn * sizeof(D4));
      h_ph = (float *)hostalloc(nn * sizeof(float));
      h_nh = (float *)hostalloc(nnd * sizeof(float));
      cap_n = nn;
      cap_node = nnd;
    }
    *pa = h_pa;
    *pb = h_pb;
    *pneed = h_need;
    *pnf = h_nf;
    *pni = h_ni;
    *pwork = h_work;
    *pout = h_out;
  }

  // ngravorder=4: the buffer for the third moments of the nnode nodes of the tree that is being filled, no(8,nnode) real*4 (see TreeArgs); called after gpu_tree_reserve_.
  // maxnear: a group of particles with more near leaves than this is divided (see tree_loop); 0: none is
  void gpu_tree_order4_(int *nnode_, int *maxnear, void **pno)
  {
    t_maxnear = std::max(0, std::min(*maxnear, TREE_NEARCAP - 32));
    const size_t nnode = *nnode_;
    if (nnode > cap_no)
    {
      if (h_no) cudaFreeHost(h_no);
      cap_no = std::max(nnode + nnode / 4, (size_t)1024);
      h_no = (float4 *)hostalloc(cap_no * 2 * sizeof(float4));
    }
    t_o4 = true;
    *pno = h_no;
  }

  // The buffers that Fortran has filled are complete but for what comes from the smoothing lengths, pb(4,:) and nf(8,:): their copies are queued now, and gpu_tree_launch_ sends only
  // those two, which the caller puts in ph(n) and nh(nnode) and not in pb and nf.  The buffers must not change until then.  With several devices nothing is queued (what each one
  // does is known at the launch) and ph and nh come back NULL: the caller goes on with pb and nf.
  void gpu_tree_send_(int *n_, int *nnode_, int *nwork_, void **ph, void **nh)
  {
    const int n = *n_, nnode = *nnode_, nwork = *nwork_;
    *ph = *nh = NULL;
    if (nwork <= 0 || t_pending || SPHgrav::ndev > 1) return;
    int cur = 0, first = 0;
    CUDA_SAFE_CALL(cudaGetDevice(&cur));
    tree_devices(cur, first);
    TreeDev &d = tdev[0];
    ensure_dev(d, (size_t)n, (size_t)nnode, (size_t)nwork);
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.pa, h_pa, (size_t)n * sizeof(float4), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.pb, h_pb, (size_t)n * sizeof(float4), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.need, h_need, (size_t)n, cudaMemcpyHostToDevice, 0));
    d.needall = 0;
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.nf, h_nf, (size_t)nnode * 4 * sizeof(float4), cudaMemcpyHostToDevice, 0));
    if (t_o4) CUDA_SAFE_CALL(cudaMemcpyAsync(d.no, h_no, (size_t)nnode * 2 * sizeof(float4), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.ni, h_ni, (size_t)nnode * sizeof(int4), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.work, h_work, (size_t)nwork * sizeof(int), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaSetDevice(cur));
    t_sent = 1;
    t_sn = n;
    t_snode = nnode;
    t_swork = nwork;
    *ph = h_ph;
    *nh = h_nh;
  }

  // The buffer (n integers) for the order of the next tree, the particle from 1 at each place, and its copy to the device, which is queued as soon as it is known.
  void gpu_tree_order_buf_(int *n_, void **pg)
  {
    const size_t n = *n_;
    if (n > cap_gind)
    {
      if (h_gind) cudaFreeHost(h_gind);
      cap_gind = n + n / 8 + 1024;
      h_gind = (int *)hostalloc(cap_gind * sizeof(int));
    }
    *pg = h_gind;
  }

  void gpu_tree_send_order_(int *n_)
  {
    const size_t n = *n_;
    t_order = 0;
    if (t_pending || SPHgrav::ndev > 1) return;
    int cur = 0, first = 0;
    CUDA_SAFE_CALL(cudaGetDevice(&cur));
    tree_devices(cur, first);
    TreeDev &d = tdev[0];
    CUDA_SAFE_CALL(cudaSetDevice(d.dev));
    if (n > d.cgind)
    {
      if (d.gind) cudaFree(d.gind);
      d.cgind = n + n / 8 + 1024;
      CUDA_SAFE_CALL(cudaMalloc((void **)&d.gind, d.cgind * sizeof(int)));
    }
    CUDA_SAFE_CALL(cudaMemcpyAsync(d.gind, h_gind, n * sizeof(int), cudaMemcpyHostToDevice, 0));
    CUDA_SAFE_CALL(cudaSetDevice(cur));
    t_order = (int)n;
  }

  // The next launch is of a visit for all the particles, with one device, and the SPH library holds them there (gpu_sph_tree_src_): of the host buffers only the nodes, without their largest 2h, and the
  // leaves are filled.  The particles are made on the device from the order of the tree (gpu_tree_send_order_), their positions from org, and so are the largest 2h of the nodes.
  void gpu_tree_src_(const double *org)
  {
    t_src = true;
    for (int a = 0; a < 3; a++) t_org[a] = org[a];
  }

  // The point particles of the tree of the next launch: np places in the order of the tree, from 1 (np = 0: none, or too many)
  void gpu_tree_points_(const int *np, const int *ip)
  {
    t_pt.np = std::min(*np, TREE_MAXPT);
    for (int k = 0; k < t_pt.np; k++)
      t_pt.ip[k] = ip[k] - 1;
  }

  // Queue the copies, the kernel and the copy back of the result on the devices of the process, and return.
  void gpu_tree_launch_(int *n_, int *nnode_, int *nwork_, int *nkernel_, double *theta2_)
  {
    const int n = *n_, nnode = *nnode_, nwork = *nwork_, nk = *nkernel_;
    assert(!t_pending);
    read_env();
    int cur = 0, first = 0;
    CUDA_SAFE_CALL(cudaGetDevice(&cur));
    const int dev_sent = t_sent ? tdev[0].dev : -1;
    const int nd = tree_devices(cur, first);
    const bool sent = t_sent && nd == 1 && dev_sent == first && t_sn == n && t_snode == nnode && t_swork == nwork;
    if (t_sent && !sent)
    {
      // (the tree of this call is not the one that was sent: it does not happen, but 2h is in ph and nh)
      fprintf(stderr, "\nStarSmasher: the tree gravity on the gpus was launched for another tree than the one sent.\n\n");
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
    t_sent = 0;
    const bool src = t_src;
    t_src = false;
    t_here = !(t_leave && nd == 1);
    t_leave = false;
    if (src && (nd != 1 || t_order != n || nwork <= 0))
    {
      fprintf(stderr, "\nStarSmasher: the tree gravity on the gpu was launched without the order of its particles.\n\n");
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
    if (nd > 16)
    {
      fprintf(stderr, "\nStarSmasher: the tree gravity on the gpus is made for at most 16 devices per process, ngpuperrank gives %d.\n\n", nd);
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
    if (t_host_st == NULL)
      t_host_st = (TreeStats *)hostalloc(16 * sizeof(TreeStats));
    t_nd = nd;
    t_nwork = nwork;
    t_pt.n = n;
    t_pt.nk = nk;
    t_pt.nch = (n + TREE_PTCH - 1) / TREE_PTCH;
    std::vector<int> cnt;
    if (nd == 1)
      cnt.assign(1, nwork);
    else
      divide_work(nwork, nd, cnt);
    int off = 0;
    for (int k = 0; k < nd; k++)
    {
      TreeDev &d = tdev[k];
      d.off = off;
      d.cnt = cnt[k];
      off += cnt[k];
      d.nlaunch = 0;
      d.plo = 0;
      d.phi = -1;
      if (d.cnt > 0)
      {
        d.plo = h_ni[h_work[d.off]].z;
        d.phi = h_ni[h_work[d.off + d.cnt - 1]].w;
      }
    }
    for (int k = 0; k < nd; k++)
    {
      TreeDev &d = tdev[k];
      ensure_dev(d, (size_t)n, (size_t)nnode, (size_t)std::max(d.cnt, 1));
      if ((size_t)t_pt.np * t_pt.nch > d.cpt)
      {
        if (d.ptpart) cudaFree(d.ptpart);
        d.cpt = (size_t)t_pt.np * t_pt.nch + 1024;
        CUDA_SAFE_CALL(cudaMalloc((void **)&d.ptpart, d.cpt * sizeof(D4)));
      }
      if (d.cnt > 0 && src)
      {
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.ni, h_ni, (size_t)nnode * sizeof(int4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.nf, h_nf, (size_t)nnode * 4 * sizeof(float4), cudaMemcpyHostToDevice, 0));
        if (t_o4) CUDA_SAFE_CALL(cudaMemcpyAsync(d.no, h_no, (size_t)nnode * 2 * sizeof(float4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.work, h_work, (size_t)d.cnt * sizeof(int), cudaMemcpyHostToDevice, 0));
        if ((size_t)nnode > d.cup)
        {
          if (d.up) { cudaFree(d.up); cudaFree(d.half); }
          d.cup = (size_t)nnode + nnode / 4;
          CUDA_SAFE_CALL(cudaMalloc((void **)&d.up, d.cup * sizeof(int)));
          CUDA_SAFE_CALL(cudaMalloc((void **)&d.half, d.cup * sizeof(int)));
        }
        if (d.needall < (size_t)n)
        {
          CUDA_SAFE_CALL(cudaMemsetAsync(d.need, 1, n, 0));
          d.needall = n;
        }
        gpu_sph_tree_fill_(n, d.gind, t_org, d.pa, d.pb);
        k_tree_up0<<<(nnode + 127) / 128, 128>>>(nnode, d.ni, d.up, d.half);
        k_tree_up<<<(nnode + 127) / 128, 128>>>(nnode, d.ni, d.pb, d.up, d.half, d.nf);
        CUDA_SAFE_CALL(cudaGetLastError());
      }
      else if (d.cnt > 0 && sent)
      {
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.ph, h_ph, (size_t)n * sizeof(float), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.nh, h_nh, (size_t)nnode * sizeof(float), cudaMemcpyHostToDevice, 0));
        k_put_h<<<std::min(256, (std::max(n, nnode) + 255) / 256), 256>>>(n, nnode, d.ph, d.nh, d.pb, d.nf);
      }
      else if (d.cnt > 0)
      {
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.pa, h_pa, (size_t)n * sizeof(float4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.pb, h_pb, (size_t)n * sizeof(float4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.need, h_need, (size_t)n, cudaMemcpyHostToDevice, 0));
        d.needall = 0;
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.nf, h_nf, (size_t)nnode * 4 * sizeof(float4), cudaMemcpyHostToDevice, 0));
        if (t_o4) CUDA_SAFE_CALL(cudaMemcpyAsync(d.no, h_no, (size_t)nnode * 2 * sizeof(float4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.ni, h_ni, (size_t)nnode * sizeof(int4), cudaMemcpyHostToDevice, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(d.work, h_work + d.off, (size_t)d.cnt * sizeof(int), cudaMemcpyHostToDevice, 0));
      }
      if (d.cnt > 0)
      {
        CUDA_SAFE_CALL(cudaMemsetAsync(d.counter, 0, sizeof(int), 0));
        CUDA_SAFE_CALL(cudaMemsetAsync(d.st, 0, sizeof(TreeStats), 0));
        CUDA_SAFE_CALL(cudaMemsetAsync(d.hcount, 0, 3 * sizeof(int), 0));
      }
      CUDA_SAFE_CALL(cudaEventRecord(d.e1, 0));
      if (d.cnt > 0)
      {
        TreeArgs args;
        args.pa = d.pa;
        args.pb = d.pb;
        args.need = d.need;
        args.nf = d.nf;
        args.no = t_o4 ? d.no : NULL;
        args.maxnear = t_o4 ? t_maxnear : 0;
        args.ni = d.ni;
        args.work = d.work;
        args.nwork = d.cnt;
        args.counter = d.counter;
        args.theta2 = (float)(*theta2_);
        args.out = d.out;
        args.st = d.st;
        args.hv = t_hv;
        args.poolcap = (int)std::min(d.poolcap, (size_t)0x3fffffff);
        args.hcount = d.hcount;
        args.hrec = d.hrec;
        args.pdesc = d.pdesc;
        args.cnext = d.cnext;
        args.clist = d.clist;
        args.counter2 = d.counter2;
        args.tag = 0;
        args.early = t_nd == 1;
        args.hdone = d.hdone;
        args.part = d.part;
        d.a1 = args;
        d.a2 = args;
        d.a2.nwork = 0;
        d.nk = nk;
        launch_two(d);
        d.nlaunch = 1;
      }
      else
        CUDA_SAFE_CALL(cudaEventRecord(d.em, 0));
      if (d.cnt > 0)
      {
        if (t_here) CUDA_SAFE_CALL(cudaMemcpyAsync(h_out + d.plo, d.out + d.plo, (size_t)(d.phi - d.plo + 1) * sizeof(D4), cudaMemcpyDeviceToHost, 0));
        CUDA_SAFE_CALL(cudaMemcpyAsync(&t_host_st[k], d.st, sizeof(TreeStats), cudaMemcpyDeviceToHost, 0));
      }
      CUDA_SAFE_CALL(cudaEventRecord(d.e3, 0));
    }
    CUDA_SAFE_CALL(cudaSetDevice(cur));
    t_pending = 1;
  }

  // The results of the last visit on the device, for the integration that the SPH library makes there (sph_gpu.cu): the gravity of the n particles in the order of the tree, 4
  // doubles for each (x y z of the acceleration, then the potential), as the copy to the host takes them.  1 and the pointer if one device made the whole visit (n particles) and the call
  // has been waited for (gpu_tree_wait_: the results are final, a visit that had to be done again included), else 0.
  // early=1: the visit may still be in flight (the caller makes its stream wait for *ev, the event after the second pass of the kernels, before it reads the results); a visit
  // that had to be done again (see gpu_tree_wait_) is not seen by a caller that did not wait for it: what it computes from the results is then not the CPU's, which the caller's
  // check finds out.
  int gpu_tree_dev_(void **out, int *n_, int *early, void **ev)
  {
    *out = NULL;
    *ev = NULL;
    if ((t_pending && !*early) || tdev.size() != 1 || t_nd != 1) return 0;
    const TreeDev &d = tdev[0];
    if (d.cnt <= 0 || d.out == NULL || d.plo != 0 || (long long)d.phi + 1 != (long long)*n_ || !d.events) return 0;
    *out = (void *)d.out;
    *ev = (void *)d.em2;
    return 1;
  }

  // on=1: the results of the next visit stay on the device (one device): the SPH library, which reads them there (gpu_tree_dev_), gives them to the CPU itself
  void gpu_tree_leave_(int on)
  {
    t_leave = on != 0;
  }

  // The results of the last visit are wanted in the memory of the host after all: the copy is queued if the launch did not (gpu_tree_wait_, called next, waits for it too)
  void gpu_tree_bring_()
  {
    if (t_here) return;
    t_here = true;
    int cur = 0;
    CUDA_SAFE_CALL(cudaGetDevice(&cur));
    TreeDev &d = tdev[0];
    CUDA_SAFE_CALL(cudaSetDevice(d.dev));
    if (d.cnt > 0)
    {
      CUDA_SAFE_CALL(cudaMemcpyAsync(h_out + d.plo, d.out + d.plo, (size_t)(d.phi - d.plo + 1) * sizeof(D4), cudaMemcpyDeviceToHost, 0));
      if (d.events)
      {
        CUDA_SAFE_CALL(cudaEventRecord(d.e3, 0));
      }
      if (!t_pending)
      {
        CUDA_SAFE_CALL(cudaDeviceSynchronize());
      }
    }
    CUDA_SAFE_CALL(cudaSetDevice(cur));
  }

  // Wait for the call in flight.  ierr: 0, 1 if the stack had no room, 2 if the pool of the chunks had none, -1 if the results are right but the call had to be done again (who has
  // read them on the device before, with early=1 above, had others).
  void gpu_tree_wait_(int *ierr)
  {
    int cur = 0;
    CUDA_SAFE_CALL(cudaGetDevice(&cur));
    *ierr = 0;
    if (!t_pending)
      return;
    std::vector<double> k1ms(t_nd, 0.0);
    bool redone = false;
    for (int k = 0; k < t_nd; k++)
    {
      TreeDev &d = tdev[k];
      CUDA_SAFE_CALL(cudaSetDevice(d.dev));
      CUDA_SAFE_CALL(cudaEventSynchronize(d.e3));
      float b1 = 0.0f;
      CUDA_SAFE_CALL(cudaEventElapsedTime(&b1, d.e1, d.em));
      // a visit did not fit in the stack of TREE_STK entries: the call is done again with the stack of TREE_STKLONG, which is kept for the next calls (the result is the same)
      if (d.cnt > 0 && (t_host_st[k].err & 1) && !d.longstk)
      {
        fprintf(stderr, "gpu_tree: a visit needed more than %d entries of the stack: the call is done again on device %d with %d, and so are the next ones\n", TREE_STK, d.dev,
                TREE_STKLONG);
        d.longstk = true;
        redo_call(d, k);
        redone = true;
      }
      // the pool of the chunks was full: the call is done again on this device with a pool that has room for all (the result is the same)
      int tries = 0;
      while (d.cnt > 0 && (t_host_st[k].err & 2) && tries < 3)
      {
        const size_t need = (size_t)t_host_st[k].nchunks;
        fprintf(stderr, "gpu_tree: the pool of %lu chunks of the heavy leaves was full (%lu needed): the call is done again on device %d\n", (unsigned long)d.poolcap,
                (unsigned long)need, d.dev);
        set_pool(d, need + (d.a1.maxnear > 0 ? need : need / 4) + 64);
        d.a1.poolcap = (int)std::min(d.poolcap, (size_t)0x3fffffff);
        d.a1.part = d.part;
        d.a1.pdesc = d.pdesc;
        d.a1.cnext = d.cnext;
        d.a1.clist = d.clist;
        d.a2.poolcap = d.a1.poolcap;
        d.a2.part = d.part;
        d.a2.pdesc = d.pdesc;
        d.a2.cnext = d.cnext;
        d.a2.clist = d.clist;
        redo_call(d, k);
        redone = true;
        tries++;
      }
      k1ms[k] = b1;
      if (d.cnt > 0 && t_host_st[k].err)
        *ierr = (t_host_st[k].err & 1) ? 1 : 2;
    }
    if (redone && *ierr == 0) *ierr = -1;
    // the speed of the next call: leaves per ms of the first pass, relative to the fastest, half old and half new.  The second pass (the chunks of the heavy leaves) is not counted: its work is
    // not proportional to the leaves, and a device that held heavy leaves looked slow, was given fewer leaves, and its second pass ran on fewer warps (the step of the collision of two stars of
    // 500k particles with eight GPUs was 16% longer)
    if (t_nd > 1)
    {
      double smax = 0.0;
      std::vector<double> v(t_nd, 0.0);
      for (int k = 0; k < t_nd; k++)
      {
        v[k] = (tdev[k].cnt > 0 && k1ms[k] > 0.0) ? tdev[k].cnt / k1ms[k] : 0.0;
        smax = std::max(smax, v[k]);
      }
      for (int k = 0; k < t_nd; k++)
        if (v[k] > 0.0 && smax > 0.0)
          tspeed[k] = 0.5 * tspeed[k] + 0.5 * v[k] / smax;
    }
    CUDA_SAFE_CALL(cudaSetDevice(cur));
    t_pending = 0;
  }
}
