// The SPH of StarSmasher on the GPUs (input option ngpusph, see init.f).
//
// This file is compiled with --fmad=false (SPHgrav_lib2/Makefile): every floating-point operation that decides what the CPU
// code of rho_and_h (advance.f90) decides is made here as one multiplication or addition at a time, in the same order, so that
// the results are the bits the CPU produces.  The gravity files are not compiled that way.
//
// The neighbour lists.  The squared distance of two particles is the sum (dx*dx+dy*dy)+dz*dz in double precision, as in the
// kd tree of the CPU (kdtree2.f90) and in the sums over the neighbours.  A particle's list is every particle at a squared
// distance below r2 = 4*h*h, in the order of the particle index: whatever finds the candidates, that set in that order is
// what the CPU makes, so the search only has to be complete.  The search is made on a tree of boxes built here for each call
// (it is not the tree of the CPU, which is not built when the GPU does the work):
//   1. the particles are sorted along a Hilbert curve (a radix sort of 63-bit keys: exact and the same on every run),
//   2. the leaves hold LEAF consecutive particles of that order, a node holds the boxes of BR nodes of the level below,
//   3. a thread takes a particle of the rank, and the 32 threads of a warp, whose particles are neighbours, walk the tree together
//      with a test of the boxes and of the points in single precision with a margin (it can only let too many through, never drop
//      one).  The places that pass are put in the order of the index (a merge sort in the thread) and then tested, in that order,
//      with the exact double precision arithmetic.  A search that has to be made again is of the thread alone.
// A particle with more than CAP candidates is left to a kernel of its own (k_many), which makes the same bits, and to the CPU (flag) if it has too many for that one too or if
// there is no room for its list.
//
// The particles are done in chunks (SPHGPU_CHUNK, 262144 by default): while the kernel of a chunk runs, the results of the chunk before
// are copied to the CPU, the lists one after the other into list(), and spread over the arrays of the CPU.  With one device that keeps the lists
// (ngpusph=7) the copies are queued behind the kernels instead, in the order of the particles and only what the CPU reads
// (drain_fast), and the CPU does its own work (the tree of the gravity, the velocities for the forces) while they run.
//
// The smoothing length.  The thread then solves the smoothing length of its particle with the candidates in its hands: the same
// sequence of trial values, bracketing, Newton and bisection steps, limits, tolerance and sums as solve_particle, bfun,
// bonetsum_d2 and bonetsumwithphi of advance.f90, in the same order of the arithmetic (the sums run over the candidates in the
// order of the index).  The candidates are searched again, further out, when a trial radius goes past what was searched.  The
// tables of the kernel are those of the CPU (kernels.f), read with the same linear interpolation.
// The tests of non-negative squared distances are made on the integer bits of the doubles (dlt, dle): the same answers, and the double precision unit, which is slow on most GPUs, does less.
// The solve makes one evaluation of the function at a time (SolveSt); when only a few threads of a warp are not done after their first evaluations, the 32 threads of the warp make the
// evaluations of each of them together (coop_run), adding the terms of the sums in the order of the index.
//
// Nothing here changes the values of any array of the CPU but the ones the caller names; a call that does not return 0 has
// changed nothing, and the caller does the work on the CPU.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <vector>
#include <utility>
#include <chrono>
#include <stdexcept>
#include <cuda_runtime.h>
#include <cub/cub.cuh>
#ifdef _OPENMP
#include <omp.h>
#endif

// grav_tree_gpu.cu: the device and the results of the last visit of the tree of the gravity (for the integration on the device, see IntState)
extern "C" void *gpu_tree_gind_();
extern "C" int gpu_tree_dev_(void **out, int *n, int *early, void **ev);
extern "C" void gpu_tree_leave_(int on);
extern "C" void gpu_tree_bring_();
extern "C" void gpu_tree_ahead_(const long long id);
extern "C" void gpu_tree_forget_();
extern "C" void gpu_tree_ahead_stats_(long long *s);

namespace
{

// (double4 is deprecated in CUDA 13: a vector type of our own)
struct __align__(16) D4
{
  double x, y, z, w;
};
__host__ __device__ inline D4 make_d4(double x, double y, double z, double w)
{
  D4 r;
  r.x = x; r.y = y; r.z = z; r.w = w;
  return r;
}

// -DSPH_CLOCKS: the cycles spent in the parts of the kernels (lane 0 of each warp), counted in g_clk, printed with SPHGPU_PROF=2
#ifdef SPH_CLOCKS
__device__ unsigned long long g_clk[16];
#define CLK(v) const long long v = clock64()
#define CLKADD(i, a, b) do { if ((threadIdx.x & 31) == 0) atomicAdd(&g_clk[i], (unsigned long long)((b) - (a))); } while (0)
#else
#define CLK(v)
#define CLKADD(i, a, b) do { } while (0)
#endif

// most candidates of one particle on the GPU: a setting of the build (make gpu SPHCAP=512), see docs/source/using/gpu_sph.rst
#ifndef SPHCAP
#define SPHCAP 416
#endif
constexpr int CAP = SPHCAP;
static_assert(CAP >= 32 && CAP % 32 == 0, "SPHCAP must be a multiple of 32");
constexpr int VMINLIFE = 12;  // calls a set of Verlet lists has to serve (the build included) for them to be worth building
#ifndef SPH_LEAF
#define SPH_LEAF 8
#endif
constexpr int LEAF = SPH_LEAF;   // particles of a leaf
constexpr int BR = 4;         // nodes of a level under a node
constexpr int RB = 4;         // entries of a list of candidates that a thread reads together (the waits for the memory overlap)
constexpr int FB = 2;         // the same in the last sums of a particle, which read more for each entry
constexpr int MAXLEV = 24;
constexpr int NTHR = 128;     // threads of a block of the solve kernel
constexpr int NBLK = 4;
static double g_hnr = 1.0, g_hdrift = 2.0e-5;   // (gpu_sph_hnewton)
static double g_steep[3] = {0.0, 0.0, 0.0};      // the numbers of steepfac (gpu_sph_steep)
constexpr double GROW = 1.04;      // the first search reaches this factor past the radius asked for (the next ones too)
#ifndef SPH_RESCUEK
#define SPH_RESCUEK 3
#endif
#ifndef SPH_RESCUEMAX
#define SPH_RESCUEMAX 3
#endif
constexpr int RESCUEK = SPH_RESCUEK;      // evaluations of the solve a thread makes by itself before the warp looks at who is not done
constexpr int RESCUEMAX = SPH_RESCUEMAX;  // the most threads of a warp that the warp solves by working together
constexpr int MAXEVAL = 4000;      // evaluations of the function of the solve after which the particle is left to the CPU
constexpr int LSH = 26;       // a stack entry is level << LSH | index
constexpr int LMASK = (1 << LSH) - 1;

// SPHGPU_PROF=1 in the environment: the time of the phases of every call, on stderr (it synchronizes the device between them)
int prof_level()
{
  static const int p = getenv("SPHGPU_PROF") ? atoi(getenv("SPHGPU_PROF")) : 0;
  return p;
}

// SPHGPU_PROF=2: events between the kernels of the first device, printed at the end of the call
struct Mark
{
  const char *name;
  cudaEvent_t ev;
};
std::vector<Mark> g_marks;
void mark(const char *name, cudaStream_t st)
{
  if (prof_level() < 2) return;
  Mark m;
  m.name = name;
  cudaEventCreate(&m.ev);
  cudaEventRecord(m.ev, st);
  g_marks.push_back(m);
}
void print_marks(const char *title)
{
  if (g_marks.empty()) return;
  cudaEventSynchronize(g_marks.back().ev);
  fprintf(stderr, "SPHGPU %s:", title);
  for (size_t k = 1; k < g_marks.size(); k++)
  {
    float ms = 0;
    cudaEventElapsedTime(&ms, g_marks[k - 1].ev, g_marks[k].ev);
    fprintf(stderr, " %s %.3f", g_marks[k].name, ms);
  }
  fprintf(stderr, "\n");
  for (size_t k = 0; k < g_marks.size(); k++) cudaEventDestroy(g_marks[k].ev);
  g_marks.clear();
}
double now_ms()
{
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct SphError : public std::runtime_error
{
  int code;
  SphError(int c, const std::string &m) : std::runtime_error(m), code(c) {}
};

// SPHGPU_ERROR=K (a test of the code): an error in the K-th call of the forces, or of the smoothing lengths if K is negative, like the one of a device without memory.  The CPUs go on with the run
void error_asked(int what)
{
  static const int k = getenv("SPHGPU_ERROR") ? atoi(getenv("SPHGPU_ERROR")) : 0;
  static int calls = 0;
  if (k * what > 0 && ++calls == abs(k)) throw SphError(4, "an error asked for with SPHGPU_ERROR");
}

#define CK(call)                                                                                    \
  do {                                                                                              \
    cudaError_t e_ = (call);                                                                        \
    if (e_ != cudaSuccess) {                                                                        \
      char b_[512];                                                                                 \
      snprintf(b_, sizeof b_, "CUDA error %s at %s:%d: %s", #call, __FILE__, __LINE__, cudaGetErrorString(e_)); \
      throw SphError(e_ == cudaErrorMemoryAllocation ? 4 : 3, b_);                                  \
    }                                                                                               \
  } while (0)

// what a thread writes for each of its particles
struct SphOut
{
  double hp, rho, omega, om0, psi, wn;   // the smoothing length and the sums (om0 is bonet_0mega)
  int idx;    // the particle, from 0
  int nn;     // length of its list
  int first;  // where the list starts in the list of the device
  int flag;   // 1: the GPU did not do it (the CPU must)
};
constexpr double PATCHED = -1.0;      // in wn: the CPU solved this particle and its record was put back with flag=0 for the forces (k_patch); no kernel reads wn

// what the kernels read (by value)
struct View
{
  int n, nlow, nup;               // particles; the particles of the rank are nlow..nup-1 (from 0)
  const D4 *rec;             // x y z mass of the particles in the order of the curve
  const float4 *frec;             // x y z (single precision, from the corner of the box) and, as bits, 2*index of the particle, plus 1 for gas
  const int *perm;                // the particle at each place of the curve
  const float4 *box;              // two float4 per node: lower and upper corner
  int nlev;
  int loff[MAXLEV], lcnt[MAXLEV];
  const double *bb;               // corner of the box of the particles (0..2), its largest side (6)
  const double *hp;               // smoothing lengths of the particles of the rank (index i-nlow)
  const double *divv;             // div v of the particles of the rank (index i-nlow)
  const double *am;               // masses (index of the particle)
  // the tables of the kernel, each number with the next one less it, so that an interpolation reads one place and makes no difference (the difference is the one it would make: the same bits)
  const D4 *gd;                   // g, its difference, dg/dh, its difference
  const D4 *wd;                   // the same of w and dw/dh
  const double2 *pd;              // the same of dphi/dh
  double ctab, c4, dt, dxfrac, hnr, hfloor, nnopt;   // c4 is 4*ctab
  const double *dtp;                            // if not 0, where dt is on the device (it was not known when the kernel was queued, see int_early_launch)
  int nselfg;
  int tbase, cn;                  // the chunk: its first particle (of the slice of this device), how many
  int flagmod;                    // test only (SPHGPU_FLAGMOD): leave to the CPU every particle whose index is a multiple of this (0: none)
  const int *tgt;                 // the places of the curve of the particles of the rank
  const int *ntgt;
  int dev, ndev;                  // this device is number dev of ndev that share the particles of the rank
  // Verlet lists (bit 4 of ngpusph): vmode 0 off; 1 the candidates of the first search of a particle are read from the list of the call that built it when the
  // radius it covers, less twice the largest displacement since then, reaches the radius asked for; 2 this call builds the lists (a margin of vskin of the radius)
  int vmode;
  const double *px, *py, *pz, *pu;   // positions and u in the order of the index
  int *vl_len;                       // for each particle of the rank (index - nlow): its entries (-1: none)
  int *vl_idx;                       // CAP indices of the particle of each (in the order of the index)
  double *vl_R;                      // the radius they cover, from the position at the build
  const double *dmaxp;               // the largest displacement of a particle since the build
  double vskin;
  int *nfall;                        // particles with a list that did not reach: their first search went to the tree
  SphOut *out;
  int *list;                      // where the lists of the chunk go (the places are relative to it)
  int *ltot;                      // the entries written
  // the particles with more than CAP candidates: k_solve puts their places in the chunk in manyq (0: they are left to the CPU) and k_many takes them from there; nmany[0]: how many, nmany[256]: how many
  // have been taken; lroom: the entries that the lists of the chunk have room for
  int *manyq, *nmany;
  int lroom;
};

// ---------------------------------------------------------------------------------------------------- the box of the particles
__global__ void k_bbox(int n, const double *x, const double *y, const double *z, double *part)
{
  __shared__ double s[6][256];
  const int t = threadIdx.x;
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (int i = blockIdx.x * blockDim.x + t; i < n; i += gridDim.x * blockDim.x)
  {
    const double p[3] = {x[i], y[i], z[i]};
    for (int k = 0; k < 3; k++)
    {
      lo[k] = p[k] < lo[k] ? p[k] : lo[k];
      hi[k] = p[k] > hi[k] ? p[k] : hi[k];
    }
  }
  for (int k = 0; k < 3; k++) { s[k][t] = lo[k]; s[3 + k][t] = hi[k]; }
  __syncthreads();
  for (int h = 128; h > 0; h >>= 1)
  {
    if (t < h)
      for (int k = 0; k < 3; k++)
      {
        s[k][t] = s[k][t + h] < s[k][t] ? s[k][t + h] : s[k][t];
        s[3 + k][t] = s[3 + k][t + h] > s[3 + k][t] ? s[3 + k][t + h] : s[3 + k][t];
      }
    __syncthreads();
  }
  if (t == 0)
    for (int k = 0; k < 6; k++) part[blockIdx.x * 6 + k] = s[k][0];
}

// bb[0..2] lower corner, bb[3..5] upper corner, bb[6] the largest side, bb[7] the scale of the cells of the curve, bb[8..10] how far the first cell begins before the lower corner.
// move (ngravdevtree=1: the nodes of the tree of the gravity are cells of the curve): the grid of the cells is another one at each step, moved by up to a side of the box along each axis and with
// cells two to four times as large.  The error of the force of a tree depends on where its cells are.  With cells that stand still it has the same sign step after step, and the angular momentum of two
// stars that fall on each other drifts; with cells that move, the errors of the steps cancel.  The numbers come from the bits of the box, so they depend on the positions only: the same in a run
// that goes on and in one started from its file.
__global__ void k_bbox_final(int nb, const double *part, double *bb, const bool move)
{
  __shared__ double s[6][256];
  const int t = threadIdx.x;
  double v[6];
  for (int k = 0; k < 3; k++) { v[k] = 1e300; v[3 + k] = -1e300; }
  for (int b = t; b < nb; b += blockDim.x)
    for (int k = 0; k < 3; k++)
    {
      v[k] = part[b * 6 + k] < v[k] ? part[b * 6 + k] : v[k];
      v[3 + k] = part[b * 6 + 3 + k] > v[3 + k] ? part[b * 6 + 3 + k] : v[3 + k];
    }
  for (int k = 0; k < 6; k++) s[k][t] = v[k];
  __syncthreads();
  for (int h = 128; h > 0; h >>= 1)
  {
    if (t < h)
      for (int k = 0; k < 3; k++)
      {
        s[k][t] = s[k][t + h] < s[k][t] ? s[k][t + h] : s[k][t];
        s[3 + k][t] = s[3 + k][t + h] > s[3 + k][t] ? s[3 + k][t + h] : s[3 + k][t];
      }
    __syncthreads();
  }
  if (t == 0)
  {
    for (int k = 0; k < 6; k++) bb[k] = s[k][0];
    double e = bb[3] - bb[0];
    e = (bb[4] - bb[1]) > e ? (bb[4] - bb[1]) : e;
    e = (bb[5] - bb[2]) > e ? (bb[5] - bb[2]) : e;
    bb[6] = e;
    bb[8] = bb[9] = bb[10] = 0.0;
    if (move)
    {
      unsigned long long h = 0x9e3779b97f4a7c15ULL;
      for (int k = 0; k < 6; k++)
      {
        h = (h ^ (unsigned long long)__double_as_longlong(bb[k])) * 0xff51afd7ed558ccdULL;
        h ^= h >> 32;
      }
      double r[4];      // from 0 to 1
      for (int k = 0; k < 4; k++)
      {
        h = h * 0x5851f42d4c957f2dULL + 0x14057b7ef767814fULL;
        r[k] = (double)((h ^ (h >> 31)) >> 11) * (1.0 / 9007199254740992.0);
      }
      for (int k = 0; k < 3; k++) bb[8 + k] = e * r[k];
      e *= 2.0 * (1.0 + r[3]);
    }
    bb[7] = e > 0.0 ? 2097151.0 / e : 0.0;
  }
}

// ---------------------------------------------------------------------------------------------------- the order of the particles along the Hilbert curve
__device__ __forceinline__ unsigned long long spread21(unsigned long long v)
{
  v &= 0x1fffffULL;
  v = (v | (v << 32)) & 0x1f00000000ffffULL;
  v = (v | (v << 16)) & 0x1f0000ff0000ffULL;
  v = (v | (v << 8)) & 0x100f00f00f00f00fULL;
  v = (v | (v << 4)) & 0x10c30c30c30c30c3ULL;
  v = (v | (v << 2)) & 0x1249249249249249ULL;
  return v;
}

// The place of the cell (x, y, z), 21 bits each, along the Hilbert curve (J. Skilling, "Programming the Hilbert curve", AIP Conf. Proc. 707, 381, 2004).  Two consecutive cells of this curve
// always have a face in common (a Morton curve jumps), so the particles of a leaf, and those of a warp, are nearer to each other.
__device__ __forceinline__ unsigned long long hilbert63(unsigned x, unsigned y, unsigned z)
{
  unsigned a[3] = {x, y, z};
  for (unsigned q = 1u << 20; q > 1; q >>= 1)
  {
    const unsigned p = q - 1;
#pragma unroll
    for (int k = 0; k < 3; k++)
    {
      const unsigned t = (a[k] & q) ? 0u : ((a[0] ^ a[k]) & p);
      a[0] ^= (a[k] & q) ? p : t;
      a[k] ^= t;
    }
  }
  a[1] ^= a[0];
  a[2] ^= a[1];
  unsigned t = 0;
  for (unsigned q = 1u << 20; q > 1; q >>= 1)
    if (a[2] & q) t ^= q - 1;
  return (spread21(a[0] ^ t) << 2) | (spread21(a[1] ^ t) << 1) | spread21(a[2] ^ t);
}

__global__ void k_hilbert(int n, const double *x, const double *y, const double *z, const double *bb, unsigned long long *key, int *idx)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const double s = bb[7];
  unsigned c[3];
  const double p[3] = {(x[i] - bb[0]) + bb[8], (y[i] - bb[1]) + bb[9], (z[i] - bb[2]) + bb[10]};
  for (int k = 0; k < 3; k++)
  {
    double v = p[k] * s;
    v = v < 0.0 ? 0.0 : (v > 2097151.0 ? 2097151.0 : v);
    c[k] = (unsigned)v;
  }
  key[i] = hilbert63(c[0], c[1], c[2]);
  idx[i] = i;
}

// the particles in the order of the curve: exact positions, and the single precision copy for the first tests
__global__ void k_gather(int n, const int *perm, const double *x, const double *y, const double *z, const double *am, const double *u,
                         const double *bb, D4 *rec, float4 *frec)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  const int j = perm[k];
  rec[k] = make_d4(x[j], y[j], z[j], am[j]);
  frec[k] = make_float4((float)(x[j] - bb[0]), (float)(y[j] - bb[1]), (float)(z[j] - bb[2]), __uint_as_float(((unsigned)j << 1) | (u[j] != 0.0 ? 1u : 0u)));
}

// ---------------------------------------------------------------------------------------------------- the boxes
__global__ void k_leafbox(int n, int nleaf, const float4 *frec, float4 *box)
{
  const int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b >= nleaf) return;
  const int p0 = b * LEAF, p1 = min(p0 + LEAF, n);
  float4 lo = frec[p0], hi = frec[p0];
  for (int p = p0 + 1; p < p1; p++)
  {
    const float4 f = frec[p];
    lo.x = fminf(lo.x, f.x); lo.y = fminf(lo.y, f.y); lo.z = fminf(lo.z, f.z);
    hi.x = fmaxf(hi.x, f.x); hi.y = fmaxf(hi.y, f.y); hi.z = fmaxf(hi.z, f.z);
  }
  box[2 * b] = lo;
  box[2 * b + 1] = hi;
}

// the nodes cnt of the level l from the nodes of the level l-1 (cntbelow of them, from offbelow)
__global__ void k_upbox(int cnt, int cntbelow, int offbelow, int off, float4 *box)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= cnt) return;
  const int c0 = BR * i, c1 = min(c0 + BR, cntbelow);
  float4 lo = box[2 * (offbelow + c0)], hi = box[2 * (offbelow + c0) + 1];
  for (int c = c0 + 1; c < c1; c++)
  {
    const float4 l = box[2 * (offbelow + c)], h = box[2 * (offbelow + c) + 1];
    lo.x = fminf(lo.x, l.x); lo.y = fminf(lo.y, l.y); lo.z = fminf(lo.z, l.z);
    hi.x = fmaxf(hi.x, h.x); hi.y = fmaxf(hi.y, h.y); hi.z = fmaxf(hi.z, h.z);
  }
  box[2 * (off + i)] = lo;
  box[2 * (off + i) + 1] = hi;
}

__global__ void k_ownflag(int n, int nlow, int nup, const int *perm, int *flag)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  const int j = perm[k];
  flag[k] = (j >= nlow && j < nup) ? 1 : 0;
}

// the places of the curve of the particles of the rank, in the order of the curve, and their number (scan: the exclusive sum of flag)
__global__ void k_ownlist(int n, const int *flag, const int *scan, int *tgt, int *cnt)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  if (flag[k]) tgt[scan[k]] = k;
  if (k == n - 1) cnt[0] = scan[k] + flag[k];
}

// ---------------------------------------------------------------------------------------------------- the displacement since the Verlet lists were built
// (the largest of them: an exact maximum, whatever the order in which the threads meet)
__global__ void k_vdmax(int n, const double *x, const double *y, const double *z, const double *xr, const double *yr, const double *zr, double *part)
{
  __shared__ double s[256];
  const int t = threadIdx.x;
  double m = 0.0;
  for (int i = blockIdx.x * blockDim.x + t; i < n; i += gridDim.x * blockDim.x)
  {
    const double dx = x[i] - xr[i], dy = y[i] - yr[i], dz = z[i] - zr[i];
    const double d2 = (dx * dx + dy * dy) + dz * dz;
    m = d2 > m ? d2 : m;
  }
  s[t] = m;
  __syncthreads();
  for (int h = 128; h > 0; h >>= 1)
  {
    if (t < h) s[t] = s[t + h] > s[t] ? s[t + h] : s[t];
    __syncthreads();
  }
  if (t == 0) part[blockIdx.x] = s[0];
}

__global__ void k_vdmax_final(int nb, const double *part, double *dmax)
{
  __shared__ double s[256];
  const int t = threadIdx.x;
  double m = 0.0;
  for (int b = t; b < nb; b += blockDim.x) m = part[b] > m ? part[b] : m;
  s[t] = m;
  __syncthreads();
  for (int h = 128; h > 0; h >>= 1)
  {
    if (t < h) s[t] = s[t + h] > s[t] ? s[t + h] : s[t];
    __syncthreads();
  }
  if (t == 0) dmax[0] = sqrt(s[0]);
}

// ---------------------------------------------------------------------------------------------------- the search of one particle
// The candidates of the particle at (xi,yi,zi) found from the root of the tree: every particle at a squared distance not above Rc2,
// with the squared distance of the CPU.  They go to ck (the index of the particle times 2, plus 1 for a gas particle) and cd, element
// k at [k*st], in the order of the index.  Returns their number, or -1 if there are more than CAP.
//
// The visit of the tree makes the tests in single precision only and queues one 64-bit entry for each place that passes, (key << 32) | place in the
// tree, where key is what goes to ck (2*index + gas).  The keys are all different, so any sort of the entries as numbers gives the order of the
// index.  The entries are sorted, and then one loop in that order makes the test in double precision, from the place of the entry, and keeps the
// candidates where they are: the same set, in the same order, with the same squared distance as the test inside the visit gave.
//
// Why: the lanes of a warp are in different leaves, so the test in double precision inside the visit was run by the warp for almost every place
// of a leaf (about 5 times the number of candidates), while in a loop of its own all the lanes run it together, and the double precision of these
// GPUs is 1/64 of the single.  The sort by insertion of two vectors (the keys and the squared distances) had a loop whose length depends on the
// data, and a warp waits for its lane that moves most.  Measured on an RTX PRO 6000 Blackwell (one device, ngpusph = 7, time of k_solve on the wall
// for a call without Verlet lists): 8.9 -> 5.9 ms at 500k particles, 64.7 -> 56.8 ms at 2M, and in the collision of two stars 5.7 -> 4.5 (start),
// 6.7 -> 5.3 (t = 8), 7.2 -> 6.3 (periastron), 8.3 -> 7.2 ms (late); the call that builds the Verlet lists, where the sort is half of the time,
// 17.9 -> 9.7 ms at 500k.  The dense test alone, with an insertion sort of the vector of entries, gives 6.5 ms at 500k; Batcher's sorting network
// instead of the merge sort 6.2 ms; leaves of 16 places and 8 nodes under a node did not help.  Tried before and not kept: the rank of each key by
// comparison with all the others, and a walk of the tree by the 32 threads of a warp together for a group of particles, the places sorted once.
typedef unsigned long long u64;
static_assert(CAP <= 512, "the merge sort of collect has six passes (runs of 8 to 512)");

// the entries are held in cd, as the bits of a double (no floating-point operation touches them)
__device__ __forceinline__ u64 ent_ld(const double *v, int a) { return (u64)__double_as_longlong(v[a]); }
__device__ __forceinline__ void ent_st(double *v, int a, u64 e) { v[a] = __longlong_as_double((long long)e); }

// compare-exchange of two entries (a minimum and a maximum, no branch)
__device__ __forceinline__ void cex(u64 &a, u64 &b)
{
  const u64 lo = a < b ? a : b, hi = a < b ? b : a;
  a = lo;
  b = hi;
}

// the sort of 8 entries by a network of 19 compare-exchanges
__device__ __forceinline__ void sort8(u64 *v)
{
  cex(v[0], v[2]); cex(v[1], v[3]); cex(v[4], v[6]); cex(v[5], v[7]);
  cex(v[0], v[4]); cex(v[1], v[5]); cex(v[2], v[6]); cex(v[3], v[7]);
  cex(v[0], v[1]); cex(v[2], v[3]); cex(v[4], v[5]); cex(v[6], v[7]);
  cex(v[2], v[4]); cex(v[3], v[5]);
  cex(v[1], v[4]); cex(v[3], v[6]);
  cex(v[1], v[2]); cex(v[3], v[4]); cex(v[5], v[6]);
}

// one pass of the merge sort: the runs of w entries of src (element k at [k*sst]), two by two, merged into dst (element k at [k*dst_st]).  The loop is over the
// index of the output and the choice of the run it is taken from is made without a branch (an entry past the end of a run reads as the largest value), so the
// lanes of a warp go together
__device__ __forceinline__ void merge_pass(const double *src, int sst, double *dst, int dst_st, int n, int w)
{
  for (int lo = 0; lo < n; lo += 2 * w)
  {
    const int mid = min(lo + w, n), hi = min(lo + 2 * w, n);
    int i = lo, j = mid;
    u64 a = ent_ld(src, i * sst);
    u64 b = j < hi ? ent_ld(src, j * sst) : ~0ull;
    for (int k = lo; k < hi; k++)
    {
      const bool ta = a <= b;
      ent_st(dst, k * dst_st, ta ? a : b);
      i += ta ? 1 : 0;
      j += ta ? 0 : 1;
      const int idx = ta ? i : j, lim = ta ? mid : hi;
      const u64 v = ent_ld(src, min(idx, n - 1) * sst);
      const u64 nv = idx < lim ? v : ~0ull;
      a = ta ? nv : a;
      b = ta ? b : nv;
    }
  }
}

// The np entries in cd (element k at [k*st]) sorted: runs of 8 (the last one filled with the largest value) by the network, from cd to tmp, then merge passes that
// double the runs, from tmp to cd and back.  tmp is a vector of its own, element k at [k]: the stride st is that of cd and ck, the vectors of the caller.
// Returns the number of passes: the sorted entries are in cd if it is odd, in tmp if it is even.
__device__ __forceinline__ int sort_entries(double *cd, double *tmp, int np, int st)
{
  const int n = (np + 7) & ~7;
  for (int r = 0; r < n; r += 8)
  {
    u64 v[8];
#pragma unroll
    for (int q = 0; q < 8; q++) v[q] = (r + q < np) ? ent_ld(cd, (r + q) * st) : ~0ull;
    sort8(v);
#pragma unroll
    for (int q = 0; q < 8; q++) ent_st(tmp, r + q, v[q]);
  }
  int passes = 0;
  if (8 < n) { merge_pass(tmp, 1, cd, st, n, 8); passes = 1; }
  if (16 < n) { merge_pass(cd, st, tmp, 1, n, 16); passes = 2; }
  if (32 < n) { merge_pass(tmp, 1, cd, st, n, 32); passes = 3; }
  if (64 < n) { merge_pass(cd, st, tmp, 1, n, 64); passes = 4; }
  if (128 < n) { merge_pass(tmp, 1, cd, st, n, 128); passes = 5; }
  if (256 < n) { merge_pass(cd, st, tmp, 1, n, 256); passes = 6; }
  return passes;
}

// a < b and a <= b for two doubles that are not negative and not NaN, on the integer bits (the order of the bits is the order of the numbers): the same answer as the double
// comparison, made by the integer unit (the double precision unit of most GPUs does a fraction of an operation of the others a cycle)
__device__ __forceinline__ bool dlt(double a, double b) { return __double_as_longlong(a) < __double_as_longlong(b); }
__device__ __forceinline__ bool dle(double a, double b) { return __double_as_longlong(a) <= __double_as_longlong(b); }
// (the same for a != 0, and for a < 0: a is any number but a NaN)
__device__ __forceinline__ bool dnonzero(double a) { return (__double_as_longlong(a) << 1) != 0; }
__device__ __forceinline__ bool dnegative(double a) { return __double_as_longlong(a) < 0 && dnonzero(a); }
// a number that is in the order of a, with the zero of either sign (a negative number has the bits of its size in the other order)
__device__ __forceinline__ long long dorder(double a) { const long long b = __double_as_longlong(a); return b ^ ((b >> 63) & 0x7fffffffffffffffLL); }
// The integer part of a table position x, 0 <= x < TABMAX, and x less its integer part: (int)x and x - (double)(int)x.  The two conversions are made on the bits, because the unit of the
// double precision makes them: the integer part of such a number is in the high word.
constexpr int TABMAX = 1 << 20;
__device__ __forceinline__ int tab_place(double x, double &fq)
{
  const int hi = __double2hiint(x), e = (hi >> 20) - 1023;       // 2^e <= x < 2^(e+1), or e < 0
  const int it = e < 0 ? 0 : ((hi & 0xfffff) | 0x100000) >> (20 - e);
  fq = x - (e < 0 ? 0.0 : __hiloint2double(hi & ~(0xfffff >> e), 0));
  return it;
}

// the test in double precision of the entries in src (element k at [k*sst]), in order: the place read from each, the squared distance of the CPU, the candidates
// kept in the order they are in, in ck and cd (element k at [k*st]).  The index written never passes the index read, so src may be cd itself (with sst = st).
// Returns the number of candidates.
__device__ __forceinline__ int dense_exact(const View &V, double xi, double yi, double zi, double Rc2, const double *src, int sst, unsigned *ck, double *cd, int np, int st)
{
  int m = 0;
  for (int a = 0; a < np; a += RB)
  {
    u64 e[RB];
    D4 r[RB];
#pragma unroll
    for (int q = 0; q < RB; q++) e[q] = ent_ld(src, min(a + q, np - 1) * sst);
#pragma unroll
    for (int q = 0; q < RB; q++) r[q] = V.rec[(unsigned)(e[q] & 0xffffffffull)];
#pragma unroll
    for (int q = 0; q < RB; q++)
    {
      const double ex = xi - r[q].x, ey = yi - r[q].y, ez = zi - r[q].z;
      const double d2 = (ex * ex + ey * ey) + ez * ez;
      if (a + q < np && dle(d2, Rc2))
      {
        ck[m * st] = (unsigned)(e[q] >> 32);
        cd[m * st] = d2;
        m++;
      }
    }
  }
  return m;
}

// The exact test of the places found so far, when there is no room for another one: those that are not candidates make room.  Gives the number that stays.
__device__ int make_room(const View &V, double xi, double yi, double zi, double Rc2, double *cd, int st)
{
  int m = 0;
  for (int a = 0; a < CAP; a++)
  {
    const u64 e = ent_ld(cd, a * st);
    const D4 r = V.rec[(unsigned)(e & 0xffffffffull)];
    const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
    if ((ex * ex + ey * ey) + ez * ez <= Rc2) ent_st(cd, (m++) * st, e);
  }
  return m;
}

// the np entries that the visit left in cd, sorted and tested: the candidates in ck and cd; returns their number
__device__ __forceinline__ int sort_and_test(const View &V, double xi, double yi, double zi, double Rc2, unsigned *ck, double *cd, int np, int st)
{
  double tmp[CAP];
  const int passes = sort_entries(cd, tmp, np, st);
  // (the exact test is written twice so that each call reads a vector the compiler knows)
  if (passes & 1) return dense_exact(V, xi, yi, zi, Rc2, cd, st, ck, cd, np, st);
  return dense_exact(V, xi, yi, zi, Rc2, tmp, 1, ck, cd, np, st);
}

// the candidates of one particle, found by its thread alone (the searches after the first): every particle at a squared distance up to Rc2, in ck and cd (element k at [k*st]) in the order of the
// index; returns their number, or -1 if they are more than CAP
__device__ int collect(const View &V, double xi, double yi, double zi, double Rc2, unsigned *ck, double *cd, int st)
{
  if (!(Rc2 < 1e300)) return -1;
  const double R = sqrt(Rc2);
  // the single precision tests can only let too many through: the radius has a margin for the rounding of the positions
  // (relative to the largest side of the box) and of the arithmetic
  const float Rf = (float)(R * (1.0 + 2.0e-4) + 1.0e-6 * V.bb[6]);
  const float Rf2 = Rf * Rf;
  const float qx = (float)(xi - V.bb[0]), qy = (float)(yi - V.bb[1]), qz = (float)(zi - V.bb[2]);
  int stk[(BR - 1) * MAXLEV + 4];
  int sp = 0, np = 0;
  stk[sp++] = (V.nlev - 1) << LSH;
  while (sp > 0)
  {
    const int e = stk[--sp];
    const int l = e >> LSH, i = e & LMASK;
    if (l == 0)
    {
      const int p0 = i * LEAF, p1 = min(p0 + LEAF, V.n);
      for (int p = p0; p < p1; p++)
      {
        const float4 f = V.frec[p];
        const float dx = f.x - qx, dy = f.y - qy, dz = f.z - qz;
        if ((dx * dx + dy * dy) + dz * dz <= Rf2)
        {
          if (np == CAP)
          {
            if (V.manyq) return -1;      // (k_many solves it)
            // a place that passes is not always a candidate; this one has to be, or it could be taken for one too many
            const D4 r = V.rec[p];
            const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
            if (!((ex * ex + ey * ey) + ez * ez <= Rc2)) continue;
            if ((np = make_room(V, xi, yi, zi, Rc2, cd, st)) == CAP) return -1;
          }
          ent_st(cd, np * st, ((u64)__float_as_uint(f.w) << 32) | (unsigned)p);
          np++;
        }
      }
    }
    else
    {
      const int c0 = BR * i, c1 = min(c0 + BR, V.lcnt[l - 1]);
      for (int c = c0; c < c1; c++)
      {
        const int nd = V.loff[l - 1] + c;
        const float4 lo = V.box[2 * nd], hi = V.box[2 * nd + 1];
        const float gx = fmaxf(fmaxf(lo.x - qx, qx - hi.x), 0.0f);
        const float gy = fmaxf(fmaxf(lo.y - qy, qy - hi.y), 0.0f);
        const float gz = fmaxf(fmaxf(lo.z - qz, qz - hi.z), 0.0f);
        if ((gx * gx + gy * gy) + gz * gz <= Rf2) stk[sp++] = ((l - 1) << LSH) | c;
      }
    }
  }
  return sort_and_test(V, xi, yi, zi, Rc2, ck, cd, np, st);
}

// The first search of the 32 threads of a warp, each for a particle of its own (want: this one has one to search for; Rc2 and the result as in collect).  The threads visit the tree together:
// a node is opened if the sphere of any of them reaches its box, and every thread tests the points of every leaf the warp comes to.  The particles of a warp are neighbours on the curve, so
// most of what one of them needs the others need too, and the warp reads one line of memory for each node or leaf where threads that go each their own way read one each.  The points
// that pass the test of a thread are those that pass it in collect, in another order, and the sort makes the order.  Every thread of the warp calls it.
__device__ __forceinline__ int collect_warp(const View &V, bool want, double xi, double yi, double zi, double Rc2, unsigned *ck, double *cd)
{
  const unsigned full = 0xffffffffu;
  const bool on = want && Rc2 < 1e300;
  float qx = 0.0f, qy = 0.0f, qz = 0.0f, Rf2 = -1.0f;      // (a thread with nothing to search for: no point passes)
  if (on)
  {
    const float Rf = (float)(sqrt(Rc2) * (1.0 + 2.0e-4) + 1.0e-6 * V.bb[6]);
    Rf2 = Rf * Rf;
    qx = (float)(xi - V.bb[0]); qy = (float)(yi - V.bb[1]); qz = (float)(zi - V.bb[2]);
  }
  int np = 0;
  if (__ballot_sync(full, on))
  {
    int stk[(BR - 1) * MAXLEV + 4];
    int sp = 0;
    stk[sp++] = (V.nlev - 1) << LSH;
    while (sp > 0)
    {
      const int e = stk[--sp];
      const int l = e >> LSH, i = e & LMASK;
      if (l == 0)
      {
        const int p0 = i * LEAF;
        float4 f[LEAF];
#pragma unroll
        for (int q = 0; q < LEAF; q++) f[q] = V.frec[min(p0 + q, V.n - 1)];
#pragma unroll
        for (int q = 0; q < LEAF; q++)
        {
          const float dx = f[q].x - qx, dy = f[q].y - qy, dz = f[q].z - qz;
          if ((dx * dx + dy * dy) + dz * dz <= Rf2 && p0 + q < V.n)
          {
            if (np < CAP) ent_st(cd, np, ((u64)__float_as_uint(f[q].w) << 32) | (unsigned)(p0 + q));
            np++;
          }
        }
      }
      else
      {
        const int c0 = BR * i, nc = V.lcnt[l - 1], off = V.loff[l - 1];
        float4 lo[BR], hi[BR];
#pragma unroll
        for (int q = 0; q < BR; q++) { const int nd = off + min(c0 + q, nc - 1); lo[q] = V.box[2 * nd]; hi[q] = V.box[2 * nd + 1]; }
        unsigned hit = 0;
#pragma unroll
        for (int q = 0; q < BR; q++)
        {
          const float gx = fmaxf(fmaxf(lo[q].x - qx, qx - hi[q].x), 0.0f);
          const float gy = fmaxf(fmaxf(lo[q].y - qy, qy - hi[q].y), 0.0f);
          const float gz = fmaxf(fmaxf(lo[q].z - qz, qz - hi[q].z), 0.0f);
          if (__ballot_sync(full, (gx * gx + gy * gy) + gz * gz <= Rf2) && c0 + q < nc) hit |= 1u << q;
        }
        while (hit)
        {
          const int q = __ffs(hit) - 1;
          hit &= hit - 1;
          stk[sp++] = ((l - 1) << LSH) | (c0 + q);
        }
      }
    }
  }
  if (!want) return 0;
  if (!on) return -1;
  if (np > CAP) return V.manyq ? -1 : collect(V, xi, yi, zi, Rc2, ck, cd, 1);      // (more places than the buffer holds: k_many, or the search that makes room for them)
  return sort_and_test(V, xi, yi, zi, Rc2, ck, cd, np, 1);
}

// ---------------------------------------------------------------------------------------------------- the smoothing length
struct Cand
{
  unsigned *ck;    // the candidates in the order of the index: 2*index + 1 if the particle is gas
  double *cd;      // their squared distances; element k at [k*st]
  int st;
  int m;
  double Rc2;      // the candidates are every particle at a squared distance up to this
  int nrec, nev;   // searches again from the root, evaluations of the function (for the counters of -DSPH_CLOCKS)
  int vslot;       // Verlet lists: the place of the particle in them (-1: not in use)
  bool vhas;       // it has a list
  double vRc2;     // the squared radius to which that list is complete now (negative: none)
};

// The candidates of the particle from its Verlet list: every entry at a squared distance up to Rc2 (the list is complete out to that radius), in the order of the
// index, with the squared distance of the CPU: the same candidates, in the same order, as collect() finds from the root
__device__ int collect_vl(const View &V, int slot, double xi, double yi, double zi, double Rc2, unsigned *ck, double *cd, int st)
{
  const int len = V.vl_len[slot];
  const int *li = V.vl_idx + (size_t)slot * CAP;
  int m = 0;
  for (int a = 0; a < len; a++)
  {
    const int j = li[a];
    const double ex = xi - V.px[j], ey = yi - V.py[j], ez = zi - V.pz[j];
    const double d2 = (ex * ex + ey * ey) + ez * ez;
    if (d2 <= Rc2)
    {
      if (m == CAP) return -1;
      ck[m * st] = ((unsigned)j << 1) | (V.pu[j] != 0.0 ? 1u : 0u);
      cd[m * st] = d2;
      m++;
    }
  }
  return m;
}

// the candidates again, out to a squared radius r2 (with the margin): from the Verlet list if it reaches that far, else from the root of the tree; false if there are too many
__device__ bool recollect(const View &V, double xi, double yi, double zi, double r2, Cand &C)
{
  const double Rn = r2 * (GROW * GROW);
  int m;
  if (C.vslot >= 0 && Rn <= C.vRc2)
    m = collect_vl(V, C.vslot, xi, yi, zi, Rn, C.ck, C.cd, C.st);
  else
  {
    if (C.vslot >= 0 && C.vhas && C.nrec == 0) atomicAdd(V.nfall, 1);   // its list does not reach: the first search goes to the tree
    m = collect(V, xi, yi, zi, Rn, C.ck, C.cd, C.st);
  }
  C.nrec++;
  if (m < 0) return false;
  C.m = m;
  C.Rc2 = Rn;
  return true;
}

// The first search of the particles of a warp (want: this thread has one to search for).  In the call that builds the Verlet lists it reaches vskin further and its candidates are kept (unless
// they are too many); a thread whose Verlet list reaches far enough takes the candidates from there by itself, the others visit the tree together.  Every thread of the warp calls it.
__device__ __forceinline__ bool first_search(const View &V, int slot, bool want, double xi, double yi, double zi, double r2, Cand &C)
{
  double Rn = r2 * (GROW * GROW);
  if (V.vmode == 2) { const double f = 1.0 + V.vskin; Rn = Rn * (f * f); }
  const bool list = want && V.vmode != 2 && C.vslot >= 0 && Rn <= C.vRc2;
  int m = 0;
  if (list) m = collect_vl(V, C.vslot, xi, yi, zi, Rn, C.ck, C.cd, C.st);
  if (want && !list && C.vslot >= 0 && C.vhas) atomicAdd(V.nfall, 1);   // its list does not reach: the search goes to the tree
  const int mt = collect_warp(V, want && !list, xi, yi, zi, Rn, C.ck, C.cd);
  if (!want) return false;
  if (!list) m = mt;
  if (V.vmode == 2)
  {
    if (m < 0) { V.vl_len[slot] = -1; return recollect(V, xi, yi, zi, r2, C); }
    int *li = V.vl_idx + (size_t)slot * CAP;
    for (int a = 0; a < m; a++) li[a] = (int)(C.ck[a * C.st] >> 1);
    V.vl_len[slot] = m;
    V.vl_R[slot] = sqrt(Rn);
  }
  C.nrec++;
  if (m < 0) return false;
  C.m = m;
  C.Rc2 = Rn;
  return true;
}

// bfun of advance.f90 (bonetsum_d2 on the candidates): the function of the solve, wn-nnopt, and its derivative, 0mega, for the
// smoothing length h with 4h^2=r2.  False if the candidates could not be made.
__device__ bool bfun(const View &V, double xi, double yi, double zi, Cand &C, double r2, double h, double &f, double &df)
{
  if (r2 > C.Rc2 && !recollect(V, xi, yi, zi, r2, C)) return false;
  C.nev++;
  const double h2 = h * h;
  const double ctoh2 = V.ctab / h2;
  double wn = 0.0, om0 = 0.0;
  // the candidates that count first, and then their terms: every thread of a warp makes as many turns as it has terms
  unsigned short at[CAP];
  int c = 0;
  for (int k = 0; k < C.m; k++)
    if (dlt(C.cd[k * C.st], r2) && (C.ck[k * C.st] & 1u)) at[c++] = (unsigned short)k;
  for (int k = 0; k < c; k += RB)
  {
    double fq[RB];
    int it[RB];
    D4 g[RB];
#pragma unroll
    for (int q = 0; q < RB; q++)
    {
      double xq = ctoh2 * C.cd[at[min(k + q, c - 1)] * C.st];
      xq = dlt(xq, V.c4) ? xq : V.c4;
      it[q] = tab_place(xq, fq[q]);
    }
#pragma unroll
    for (int q = 0; q < RB; q++) g[q] = V.gd[it[q]];
#pragma unroll
    for (int q = 0; q < RB; q++)
      if (k + q < c)
      {
        wn = wn + (g[q].x + fq[q] * g[q].y);
        om0 = om0 - (g[q].z + fq[q] * g[q].w);
      }
  }
  om0 = om0 / h;
  f = wn - V.nnopt;
  df = om0;
  return true;
}

// The root of the function of the solve, starting from the guess of the CPU code, with the steps of solve_particle: the bracketing
// by drifting (label 10), then Newton steps kept inside the bracket by bisection (label 12).  It is written as a machine that makes one
// evaluation of the function at a time (SolveSt: where it stands between two evaluations), with the same operations in the same order
// as the loops of solve_particle, so that it can be stopped after any evaluation and go on elsewhere with the same results (the warp that makes it together, below).
// bfun is called from one place only, so the threads of a warp that are at different stages of their solves evaluate together: with a call in each of the three
// loops a warp paid the first evaluation, the most trips of the loop of label 10 and the most trips of the loop of label 12 one after the other.
struct SolveSt
{
  double xl, xh, fl, dx, ezr, xacc, dxmax, h, hsol;
  int neval, j;
  int phase;     // 0: the next evaluation is the first one; 1: the loop of label 10; 2: the loop of label 12; 3: done (hsol is the smoothing length without the floor); 4: failed
};

// the guess without the floor.  (A guess that is not above the floor was not made with it, as in a start file written without one: it is taken as it is)
__device__ __forceinline__ double no_floor(double h, double hfloor) { return h > hfloor ? h - hfloor : h; }

__device__ __forceinline__ double step_dt(const View &V) { return V.dtp ? *V.dtp : V.dt; }

__device__ __forceinline__ void solve_init(const View &V, double hin, double divvi, SolveSt &S)
{
  const double h0 = no_floor(hin, V.hfloor), dt = step_dt(V);
  S.xacc = 2.0e-6 * h0;
  const double a1 = h0 * (1.0 + (divvi * dt) / 3.0);
  const double hpguess = a1 > S.xacc ? a1 : S.xacc;
  const double b1 = V.dxfrac * h0, b2 = fabs((h0 * divvi) * dt);
  const double b3 = b1 > b2 ? b1 : b2, b4 = 0.5 * hpguess;
  const double dxm = b3 < b4 ? b3 : b4;
  S.xl = hpguess;
  S.dxmax = fabs(dxm);
  S.h = S.xl;
  S.xh = 0.0; S.fl = 0.0; S.dx = 0.0; S.ezr = 0.0; S.hsol = 0.0;
  S.neval = 0; S.j = 0; S.phase = 0;
}

// the start of an iteration of label 12 (the bisection when the Newton step leaves the bracket, the end of the solve when the step is small)
__device__ __forceinline__ void solve_l12(SolveSt &S, double hnr)
{
  double xtol = hnr * S.xacc;
  if ((S.ezr - S.xh) * (S.ezr - S.xl) >= 0.0)
  {
    S.dx = 0.5 * (S.xh - S.xl);
    S.ezr = S.xl + S.dx;
    xtol = S.xacc;
  }
  if (fabs(S.dx) < xtol) { S.hsol = S.ezr; S.phase = 3; return; }
  S.h = S.ezr;
  S.phase = 2;
}

// what is done with the value f of the function and its derivative df at S.h; sets S.h to the next point, or the phase to 3 or 4
__device__ __forceinline__ void solve_post(SolveSt &S, double f, double df, double hnr)
{
  if (S.phase == 0)
  {
    S.neval++;
    S.fl = f;
    S.dx = f / df;
    if (fabs(S.dx) < hnr * S.xacc) { S.hsol = S.xl - S.dx; S.phase = 3; return; }
    if (S.fl == 0.0) { S.hsol = S.xl; S.phase = 3; return; }
    {
      const double c1 = fabs(S.dx) < S.dxmax ? fabs(S.dx) : S.dxmax;
      const double c2 = fabs(0.5 * S.xl);
      S.dx = copysign(c1 < c2 ? c1 : c2, S.dx);
    }
    // label 10: the root is not yet bracketed, drift a little more
    S.xh = S.xl - S.dx;
    if (S.xh < 5.0e4 * S.xacc) { S.phase = 4; return; }      // (less than a tenth of the guess, whose tolerance is then too wide: the CPU takes the particle)
    S.h = S.xh;
    S.phase = 1;
    return;
  }
  if (S.phase == 1)
  {
    if (++S.neval > MAXEVAL) { S.phase = 4; return; }
    S.dx = f / df;
    if (fabs(S.dx) < hnr * S.xacc) { S.hsol = S.xh - S.dx; S.phase = 3; return; }
    if (f == 0.0) { S.hsol = S.xh; S.phase = 3; return; }
    S.dx = copysign(fabs(S.dx) < S.dxmax ? fabs(S.dx) : S.dxmax, S.dx);
    S.ezr = S.xh - S.dx;
    if (S.fl * f > 0.0)
    {
      S.dx = copysign(S.dx, f);
      if (S.dx >= S.xh) S.dx = 0.5 * S.xh;      // (dxmax is made from the guess: a step down from a smaller h must not arrive at 0)
      S.xl = S.xh;
      S.xh = S.xl - S.dx;
      if (S.xh < 5.0e4 * S.xacc) { S.phase = 4; return; }      // (as above)
      S.h = S.xh;
      return;
    }
    // the root is bracketed: xl must give a negative value
    if (S.fl > 0.0) { const double xtmp = S.xh; S.xh = S.xl; S.xl = xtmp; }
    S.j = 1;
    solve_l12(S, hnr);
    return;
  }
  // label 12
  if (++S.neval > MAXEVAL) { S.phase = 4; return; }
  if (f < 0.0) S.xl = S.ezr; else S.xh = S.ezr;
  S.dx = f / df;
  S.ezr = S.ezr - S.dx;
  if (++S.j > 50)
  {
    // the maximum number of iterations: the CPU code writes a warning and starts again from the middle of the bracket
    S.dx = 0.5 * (S.xh - S.xl);
    S.ezr = S.xl + S.dx;
    S.j = 1;
  }
  solve_l12(S, hnr);
}

// one evaluation and what follows it; false if the candidates could not be made
__device__ __forceinline__ bool solve_step(const View &V, double xi, double yi, double zi, Cand &C, SolveSt &S)
{
  double f, df;
  const double r2 = 4.0 * (S.h * S.h);
  if (!bfun(V, xi, yi, zi, C, r2, S.h, f, df)) { S.phase = 4; return false; }
  solve_post(S, f, df, V.hnr);
  return true;
}

// the candidates of the Verlet lists of the thread (the part of the start of k_solve that does not search)
__device__ __forceinline__ void vl_setup(const View &V, int slot, Cand &C)
{
  if (V.vmode == 1)
  {
    C.vslot = slot;
    C.vhas = V.vl_len[slot] >= 0;
    if (C.vhas)
    {
      const double Rc = V.vl_R[slot] - 2.0 * (*V.dmaxp);
      if (Rc > 0.0)
      {
        const double Rs = Rc * (1.0 - 1.0e-9);
        C.vRc2 = Rs * Rs;
      }
    }
  }
}

// what a thread makes of a particle once its smoothing length is solved
struct Fin
{
  double hfin, r2f, rho, omg, om0, psi, wn;
  int nn, flag;
};

// The smoothing length and the sums over the candidates (bonetsumwithphi) of a particle whose solve ended (ok: the search and the solve went well; hs the solution
// without the floor).  A point particle (u=0, dynhco=0) keeps its smoothing length (hin) and gets the density.
__device__ __forceinline__ void finish_particle(const View &V, Cand &C, bool ok, bool gas, double hin, double hs, const D4 &r, Fin &F)
{
  unsigned *ck = C.ck;
  double *cd = C.cd;
  F.nn = 0; F.flag = 0; F.rho = 0.0; F.omg = 0.0; F.om0 = 0.0; F.psi = 0.0; F.wn = 0.0;
  if (gas)
  {
    if (ok)
    {
      F.hfin = hs + V.hfloor;
      F.r2f = 4.0 * (F.hfin * F.hfin);
      if (F.r2f > C.Rc2) ok = recollect(V, r.x, r.y, r.z, F.r2f, C);
    }
  }
  else
  {
    F.hfin = hin;
    F.r2f = 4.0 * (F.hfin * F.hfin);
  }
  if (!ok)
  {
    F.flag = 1;
    F.hfin = hin;
    return;
  }
  const double r2f = F.r2f;
  int nn = 0;
  unsigned short at[CAP];     // the neighbours among the candidates
  for (int a = 0; a < C.m; a++)
    if (dlt(cd[(a)], r2f)) at[nn++] = (unsigned short)a;
  F.nn = nn;
  const double hpi = F.hfin;
  const double h2 = hpi * hpi;
  const double ctoh2 = V.ctab / h2;
  double rho = 0.0, omg = 0.0, om0 = 0.0, psi = 0.0, wn = 0.0;
  if (!gas)
  {
    // bonetsumwithphi without the sums of the smoothing length (point particle, dynhco=0)
    for (int k = 0; k < nn; k++)
    {
      const int a = at[k];
      if (ck[(a)] & 1u)
      {
        double xq = ctoh2 * cd[(a)];
        xq = dlt(xq, V.c4) ? xq : V.c4;
        double fq;
        const int it = tab_place(xq, fq);
        const D4 w = V.wd[it];
        rho = rho + V.am[ck[(a)] >> 1] * (w.x + fq * w.y);
      }
    }
    rho = rho / ((hpi * hpi) * hpi);
    omg = 0.0;
    psi = 0.0;
    om0 = 1.0e30;
  }
  else
  {
    // (every neighbour is at a squared distance less than 4*h2, which is r2f)
    const double hpt = hpi - V.hfloor;
    const double h2t = hpt * hpt;
    const double ctoh2t = V.ctab / h2t;
    const bool samet = V.hfloor == 0.0;
    const double h3 = hpi * h2, h4 = h2 * h2, h2t4 = 4.0 * h2t;
    for (int k = 0; k < nn; k += FB)
    {
      double amj[FB], fq[FB], fqt[FB];
      int it[FB], itt[FB];
      bool in[FB], gj[FB], int4[FB];      // it is a neighbour (and not a repetition of the last one), gas, inside the kernel of the smoothing length without the floor
      D4 w[FB], g[FB];
      double2 p[FB];
#pragma unroll
      for (int q = 0; q < FB; q++)
      {
        const int a = at[min(k + q, nn - 1)];
        const unsigned j = ck[(a)];
        const double r2p = cd[(a)];
        in[q] = k + q < nn;
        gj[q] = (j & 1u) != 0u;
        int4[q] = in[q] && gj[q] && dlt(r2p, h2t4);
        amj[q] = V.am[j >> 1];
        const double xqr = ctoh2 * r2p;
        const double xq = dlt(xqr, V.c4) ? xqr : V.c4;
        it[q] = tab_place(xq, fq[q]);
        // without a floor h2t is h2, the index and the fraction of the smoothing length without the floor are the same ones, unless the
        // table was clamped
        itt[q] = it[q];
        fqt[q] = fq[q];
        if (int4[q] && !(samet && dle(xqr, V.c4)))
        {
          const double xqt = ctoh2t * r2p;
          itt[q] = tab_place(xqt, fqt[q]);
        }
      }
#pragma unroll
      for (int q = 0; q < FB; q++) { w[q] = V.wd[it[q]]; g[q] = V.gd[itt[q]]; p[q] = V.pd[it[q]]; }
#pragma unroll
      for (int q = 0; q < FB; q++)
      {
        if (in[q] && (V.nselfg == 1 || !gj[q])) psi = psi + amj[q] * (p[q].x + fq[q] * p[q].y);
        if (int4[q])
        {
          wn = wn + (g[q].x + fqt[q] * g[q].y);
          om0 = om0 - (g[q].z + fqt[q] * g[q].w);
        }
        if (in[q] && gj[q])
        {
          rho = rho + amj[q] * (w[q].x + fq[q] * w[q].y);
          omg = omg + amj[q] * (w[q].z + fq[q] * w[q].w);
        }
      }
    }
    rho = rho / h3;
    omg = omg / h4;
    psi = psi / h2;
    om0 = om0 / hpt;
    if (om0 == 0.0)
    {
      om0 = 1.0e-4;
      omg = 0.0;
      psi = 0.0;
    }
  }
  F.rho = rho; F.omg = omg; F.om0 = om0; F.psi = psi; F.wn = wn;
}

// The places of the lists are found by the warp, not by the block: a warp then waits only for its own threads (the iterations of the solve differ a lot from one
// particle to the next).  Every thread of the warp calls it (valid: it has a particle to give).  The list of the particle is written at its place, and its record.
typedef cub::WarpScan<int> WarpScanI;
__device__ __forceinline__ void emit_particle(const View &V, typename WarpScanI::TempStorage &wsm, bool valid, const Fin &F, const Cand &C, int i, int outidx)
{
  const unsigned *ck = C.ck;
  const double *cd = C.cd;
  int off, total;
  const int mine = (valid && !F.flag) ? F.nn : 0;
  WarpScanI(wsm).ExclusiveSum(mine, off, total);
  int wbase = 0;
  if ((threadIdx.x & 31) == 0 && total > 0) wbase = atomicAdd(V.ltot, total);
  wbase = __shfl_sync(0xffffffffu, wbase, 0);
  if (valid)
  {
    const int base = wbase + off;
    if (!F.flag)
    {
      int c = 0;
      const double r2f = F.r2f;
      for (int a = 0; a < C.m; a++)
        if (dlt(cd[(a)], r2f)) V.list[base + c++] = (int)(ck[(a)] >> 1) + 1;   // (the lists of the CPU hold the index from 1, as Fortran numbers the particles)
    }
    SphOut o;
    o.hp = F.hfin; o.rho = F.rho; o.omega = F.omg; o.om0 = F.om0; o.psi = F.psi; o.wn = F.wn;
    o.idx = i; o.nn = F.flag ? 0 : F.nn; o.first = base; o.flag = F.flag;
    V.out[outidx] = o;
  }
}

// The evaluations of the function of the solve of one thread (lane s) made by the 32 lanes of the warp together.  Lane j has the candidates j, j+32, ... in cka and cda (their places and
// squared distances).  The terms of the sums are made by the lanes at once and then added in the order of the index through the shuffles (every lane adds the terms of the candidates 0, 1, 2, ...
// in turn), so the sums are added term by term in the order bfun adds them, and the terms are the same numbers: the same bits.  A thread alone makes an evaluation with some hundreds of
// double precision instructions (on the GPUs of the RTX line and on the L40S a warp does one of them in 64 cycles of its scheduler), the warp together with some tens, and the slowest solves
// of a call take hundreds of evaluations one after the other: they are the longest chain of the kernel.  Every lane of the warp calls it with the same T (the state of the solve, copied from lane s)
// and it ends with the solve done.  When a trial radius goes past the candidates they are searched again from the root by lane s alone (in its own arrays and Cand C), and the lanes take them from there.
// False if that failed.
__device__ __forceinline__ bool coop_run(const View &V, int lane, int s, const D4 &r, Cand &C, SolveSt &T, unsigned (&cka)[CAP / 32], double (&cda)[CAP / 32], int &m, double &Rc2)
{
  const unsigned full = 0xffffffffu;
  while (T.phase < 3)
  {
    const double h = T.h;
    const double r2 = 4.0 * (h * h);
    if (r2 > Rc2)
    {
      bool okc = true;
      if (lane == s) okc = recollect(V, r.x, r.y, r.z, r2, C);
      okc = __shfl_sync(full, (int)okc, s) != 0;
      if (!okc) { T.phase = 4; return false; }
      m = __shfl_sync(full, C.m, s);
      Rc2 = __shfl_sync(full, C.Rc2, s);
#pragma unroll
      for (int q = 0; q < CAP / 32; q++) { cka[q] = 0u; cda[q] = 0.0; }
      for (int k = 0; k < m; k++)
      {
        const unsigned w = __shfl_sync(full, C.ck[k], s);
        const double v = __shfl_sync(full, C.cd[k], s);
        if ((k & 31) == lane)
        {
#pragma unroll
          for (int q = 0; q < CAP / 32; q++) if ((k >> 5) == q) { cka[q] = w; cda[q] = v; }
        }
      }
    }
    const double h2 = h * h;
    const double ctoh2 = V.ctab / h2;
    double tw[CAP / 32], to[CAP / 32];
    unsigned pm[CAP / 32];
#pragma unroll
    for (int q = 0; q < CAP / 32; q++)
    {
      const int k = lane + 32 * q;
      const double d2 = cda[q];
      const bool pass = (k < m) && dlt(d2, r2) && (cka[q] & 1u);
      double a = 0.0, b = 0.0;
      if (pass)
      {
        double xq = ctoh2 * d2;
        xq = dlt(xq, V.c4) ? xq : V.c4;
        double fq;
        const int it = tab_place(xq, fq);
        const D4 g = V.gd[it];
        a = g.x + fq * g.y;
        b = g.z + fq * g.w;
      }
      tw[q] = a; to[q] = b;
      pm[q] = __ballot_sync(full, pass);
    }
    double wn = 0.0, om0 = 0.0;
#pragma unroll
    for (int q = 0; q < CAP / 32; q++)
    {
      if (32 * q < m)
      {
        const int nk = min(32, m - 32 * q);
#pragma unroll 1   // (not unrolled: with the 32 shuffles of doubles written out four times ptxas of CUDA 13.1 refuses the kernel for sm_120)
        for (int kk = 0; kk < nk; kk++)
        {
          const double ta = __shfl_sync(full, tw[q], kk), tb = __shfl_sync(full, to[q], kk);
          if ((pm[q] >> kk) & 1u) { wn = wn + ta; om0 = om0 - tb; }
        }
      }
    }
    om0 = om0 / h;
    solve_post(T, wn - V.nnopt, om0, V.hnr);
  }
  return T.phase == 3;
}

// The threads of a warp that are not done after their first RESCUEK evaluations: when there are at most RESCUEMAX of them the warp solves them one after the other, all its lanes working on one
// (coop_run); with more, each goes on by itself, one evaluation at a time, until there are few.  Every lane of the warp calls it (want: this lane has a solve that is not done).
// Measured on dumps of the code (the kernel alone, bits equal to the version before): with the rescue the time of k_solve falls by 2 to 52% on an L40S and by 3 to 48% on an H100.
// Tried and not kept: the threads not done after RESCUEK evaluations handed over to a second kernel after k_solve, with their state and candidates in a buffer: one thread each was
// slower than without it at the collision (the longest solves then run after the main kernel instead of during it), one warp each took 47% off the kernel instead of 58%.
__device__ __forceinline__ void rescue_solve(const View &V, int lane, bool want, const D4 &r, Cand &C, SolveSt &S, bool &ok)
{
  const unsigned full = 0xffffffffu;
  for (;;)
  {
    const unsigned um = __ballot_sync(full, want && S.phase < 3);
    if (!um) break;
    if (__popc(um) > RESCUEMAX)
    {
      if (want && S.phase < 3) { solve_step(V, r.x, r.y, r.z, C, S); if (S.phase == 4) ok = false; }
      continue;
    }
    const int s = __ffs(um) - 1;
    SolveSt T;
    T.xl = __shfl_sync(full, S.xl, s); T.xh = __shfl_sync(full, S.xh, s); T.fl = __shfl_sync(full, S.fl, s); T.dx = __shfl_sync(full, S.dx, s);
    T.ezr = __shfl_sync(full, S.ezr, s); T.xacc = __shfl_sync(full, S.xacc, s); T.dxmax = __shfl_sync(full, S.dxmax, s); T.h = __shfl_sync(full, S.h, s);
    T.hsol = 0.0;
    T.neval = __shfl_sync(full, S.neval, s); T.j = __shfl_sync(full, S.j, s); T.phase = __shfl_sync(full, S.phase, s);
    int m = __shfl_sync(full, C.m, s);
    double Rc2 = __shfl_sync(full, C.Rc2, s);
    unsigned cka[CAP / 32];
    double cda[CAP / 32];
#pragma unroll
    for (int q = 0; q < CAP / 32; q++) { cka[q] = 0u; cda[q] = 0.0; }
    for (int k = 0; k < m; k++)
    {
      const unsigned w = __shfl_sync(full, C.ck[k], s);
      const double v = __shfl_sync(full, C.cd[k], s);
      if ((k & 31) == lane)
      {
#pragma unroll
        for (int q = 0; q < CAP / 32; q++) if ((k >> 5) == q) { cka[q] = w; cda[q] = v; }
      }
    }
    const bool good = coop_run(V, lane, s, r, C, T, cka, cda, m, Rc2);
    if (lane == s)
    {
      S = T;
      C.m = m; C.Rc2 = Rc2;
      if (!good) ok = false;
    }
  }
}

// what the solve of the particle at place tl of the chunk starts from: the particle, whether it is gas, its smoothing length and div v, and the squared radius of the first search
__device__ __forceinline__ void load_start(const View &V, int tl, int &i, D4 &r, bool &gas, double &hin, double &divvi, double &r2s)
{
  const int t0 = (int)(((long long)(*V.ntgt) * V.dev) / V.ndev);
  const int k = V.tgt[t0 + V.tbase + tl];
  i = V.perm[k];
  r = V.rec[k];
  gas = (__float_as_uint(V.frec[k].w) & 1u) != 0u;
  hin = V.hp[i - V.nlow];
  if (!gas)
    r2s = 4.0 * (hin * hin);       // the list at the smoothing length it has
  else
  {
    // the first search reaches past the guess by the margin, the later ones past the radius asked for
    divvi = V.divv[i - V.nlow];
    const double hg = no_floor(hin, V.hfloor);
    const double hguess0 = hg * (1.0 + (divvi * step_dt(V)) / 3.0);
    const double hstart = hguess0 > 2.0e-6 * hg ? hguess0 : 2.0e-6 * hg;
    r2s = 4.0 * (hstart * hstart);
  }
}

// The smoothing length of every particle of the rank, its density and the other sums over the neighbours (bonetsumwithphi), and its
// neighbour list, as solve_particle makes them.  A point particle (u=0, dynhco=0) keeps its smoothing
// length and gets the list and the density.
__global__ void __launch_bounds__(NTHR, NBLK) k_solve(View V)
{
  __shared__ typename WarpScanI::TempStorage ws[NTHR / 32];
  const int tl = blockIdx.x * NTHR + threadIdx.x;      // the particle in the chunk
  const bool valid = tl < V.cn;
  const int lane = threadIdx.x & 31;
  int i = -1;
  // the candidates of the thread (local memory: the compiler lays it out so that the threads of a warp read neighbouring words)
  unsigned ck[CAP];
  double cd[CAP];
  Cand C;
  C.ck = ck; C.cd = cd; C.st = 1; C.m = 0; C.Rc2 = -1.0; C.nrec = 0; C.nev = 0; C.vslot = -1; C.vhas = false; C.vRc2 = -1.0;
  SolveSt S;
  S.phase = 3; S.hsol = 0.0;
  D4 r = make_d4(0.0, 0.0, 0.0, 0.0);
  bool gas = false, ok = true, left = false;      // (left: SPHGPU_FLAGMOD leaves it to the CPU)
  double hin = 0.0;
  double r2s = 0.0, divvi = 0.0;     // the squared radius of the first search, and div v
  if (valid)
  {
    load_start(V, tl, i, r, gas, hin, divvi, r2s);
    vl_setup(V, i - V.nlow, C);
    left = V.flagmod > 0 && (i + 1) % V.flagmod == 0;
    ok = !left;
  }
  {
    const bool got = first_search(V, i - V.nlow, valid && ok, r.x, r.y, r.z, r2s, C);
    if (valid && ok) ok = got;
  }
  if (valid && gas && ok)
  {
    solve_init(V, hin, divvi, S);
    for (int t = 0; t < RESCUEK && S.phase < 3; t++) solve_step(V, r.x, r.y, r.z, C, S);
  }
  // the threads that are not done: when there are few of them in the warp the whole warp solves them, one after the other (every thread of the warp is here)
  rescue_solve(V, lane, valid && gas && ok, r, C, S, ok);
  if (valid && gas && ok) ok = S.phase == 3;
  Fin F;
  F.hfin = hin; F.r2f = 0.0; F.rho = 0.0; F.omg = 0.0; F.om0 = 0.0; F.psi = 0.0; F.wn = 0.0; F.nn = 0; F.flag = 0;
  if (valid) finish_particle(V, C, ok, gas, hin, S.hsol, r, F);
  emit_particle(V, ws[threadIdx.x >> 5], valid, F, C, i, V.tbase + tl);
  if (valid && F.flag && !left && V.manyq) V.manyq[atomicAdd(V.nmany, 1)] = tl;      // (k_many makes its record again)
}

// ---------------------------------------------------------------------------------------------------- the particles with many candidates
// A particle with more than CAP candidates (a heated one with a large smoothing length beside a dense region: some tens of them in a step while two stars collide) was left to the CPU, and the whole
// step waited for it.  Here a block of 32 threads solves it, with the operations of k_solve in the same order: the threads make the terms of the sums at once, each for one candidate out of 32, and then
// one thread for each sum adds its terms in the order of the index.  So the results are the bits that the CPU gives.  The blocks take the particles that k_solve put in manyq until there are no more.
// What a block cannot do (more than MCAP candidates, no room left for the list, a solve that does not end) stays as k_solve left it, with flag=1 for the CPU.
constexpr int MCAP = 2048;      // the most candidates of a particle, and the most nodes of a level of the tree that its search opens
constexpr int MTERM = 256;      // the terms of this many candidates are made, and then added
constexpr int MBLK = 256;       // the blocks for each chunk of particles
struct ManySh
{
  double cd[MCAP];              // the squared distances of the candidates, in the order of the index
  unsigned ck[MCAP];            // 2*index+1 if the candidate is gas, 2*index if not
  double w[8 * MTERM];          // the terms of the sums (the k-th sum from k*MTERM); in a search the points that it finds (ck and the place of the record in a word), to put them in order
};
static_assert(2 * MCAP * sizeof(int) <= MCAP * sizeof(double) && MCAP * sizeof(unsigned long long) <= 8 * MTERM * sizeof(double) && (MCAP & (MCAP - 1)) == 0, "the room for a search");

// every particle at a squared distance up to Rc2, in S.cd and S.ck; returns their number, or -1 if there is no room for them
__device__ int many_search(const View &V, ManySh &S, int lane, double xi, double yi, double zi, double Rc2)
{
  const unsigned full = 0xffffffffu, below = (1u << lane) - 1u;
  if (!(Rc2 < 1e300)) return -1;
  // (the margin of the tests in single precision: see collect)
  const float Rf = (float)(sqrt(Rc2) * (1.0 + 2.0e-4) + 1.0e-6 * V.bb[6]);
  const float Rf2 = Rf * Rf;
  const float qx = (float)(xi - V.bb[0]), qy = (float)(yi - V.bb[1]), qz = (float)(zi - V.bb[2]);
  // the nodes that the sphere touches, a level after the other, from the lowest level with few nodes, which are all tested
  __syncthreads();
  int *at = (int *)S.cd, *next = at + MCAP;
  int l = V.nlev - 1;
  while (l > 0 && V.lcnt[l - 1] <= MCAP / 4) l--;
  int nt = V.lcnt[l], na = 0;
  for (bool all = true;; all = false)
  {
    na = 0;
    for (int q = lane; q < (nt + 31) / 32 * 32; q += 32)
    {
      int node = 0;
      bool hit = false;
      if (q < nt)
      {
        node = all ? q : BR * at[q / BR] + q % BR;
        if (node < V.lcnt[l])
        {
          const int nd = V.loff[l] + node;
          const float4 lo = V.box[2 * nd], hi = V.box[2 * nd + 1];
          const float gx = fmaxf(fmaxf(lo.x - qx, qx - hi.x), 0.0f);
          const float gy = fmaxf(fmaxf(lo.y - qy, qy - hi.y), 0.0f);
          const float gz = fmaxf(fmaxf(lo.z - qz, qz - hi.z), 0.0f);
          hit = (gx * gx + gy * gy) + gz * gz <= Rf2;
        }
      }
      const unsigned hm = __ballot_sync(full, hit);
      if (na + __popc(hm) > MCAP) return -1;
      if (hit) next[na + __popc(hm & below)] = node;
      na += __popc(hm);
    }
    __syncthreads();
    int *t = at; at = next; next = t;
    if (l == 0) break;
    l--;
    nt = BR * na;
  }
  // the points of the leaves
  unsigned long long *pq = (unsigned long long *)S.w;
  int m = 0;
  nt = LEAF * na;
  for (int q = lane; q < (nt + 31) / 32 * 32; q += 32)
  {
    unsigned k = 0;
    bool hit = false;
    const int p = q < nt ? LEAF * at[q / LEAF] + q % LEAF : V.n;
    if (p < V.n)
    {
      const float4 f = V.frec[p];
      const float dx = f.x - qx, dy = f.y - qy, dz = f.z - qz;
      if ((dx * dx + dy * dy) + dz * dz <= Rf2)
      {
        const D4 r = V.rec[p];
        const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
        k = __float_as_uint(f.w);
        hit = dle((ex * ex + ey * ey) + ez * ez, Rc2);
      }
    }
    const unsigned hm = __ballot_sync(full, hit);
    if (m + __popc(hm) > MCAP) return -1;
    if (hit) pq[m + __popc(hm & below)] = ((unsigned long long)k << 32) | (unsigned)p;
    m += __popc(hm);
  }
  // in the order of the index: a bitonic sort, the places up to the power of two filled with words larger than any
  int np = 32;
  while (np < m) np *= 2;
  for (int a = lane; a < np; a += 32)
    if (a >= m) pq[a] = ~0ULL;
  for (int s = 2; s <= np; s *= 2)
    for (int j = s / 2; j > 0; j /= 2)
    {
      __syncthreads();
      for (int t = lane; t < np / 2; t += 32)
      {
        const int a = 2 * (t & ~(j - 1)) + (t & (j - 1)), b = j == s / 2 ? a ^ (s - 1) : a + j;
        const unsigned long long u = pq[a], v = pq[b];
        if (v < u) { pq[a] = v; pq[b] = u; }
      }
    }
  __syncthreads();
  for (int a = lane; a < m; a += 32)
  {
    const D4 r = V.rec[(int)(pq[a] & 0xffffffffULL)];
    const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
    S.ck[a] = (unsigned)(pq[a] >> 32);
    S.cd[a] = (ex * ex + ey * ey) + ez * ez;
  }
  __syncthreads();
  return m;
}

// bfun, by the block (m candidates in S, which are every particle at a squared distance up to Rc2)
__device__ bool many_fun(const View &V, ManySh &S, int lane, double xi, double yi, double zi, int &m, double &Rc2, double h, double &f, double &df)
{
  const double h2 = h * h, r2 = 4.0 * h2;
  if (r2 > Rc2)
  {
    Rc2 = r2 * (GROW * GROW);
    m = many_search(V, S, lane, xi, yi, zi, Rc2);
    if (m < 0) return false;
  }
  const double ctoh2 = V.ctab / h2;
  const unsigned full = 0xffffffffu, below = (1u << lane) - 1u;
  double su = 0.0;      // (thread 0: wn; thread 1: 0mega)
  int c = 0;            // the terms that wait to be added, in the order of the index
  __syncthreads();
  for (int q = lane, q1 = (m + 31) / 32 * 32; q < q1; q += 32)
  {
    double a = 0.0, b = 0.0;
    const double d2 = q < m ? S.cd[q] : r2;
    const bool in = dlt(d2, r2) && (S.ck[q] & 1u);
    if (in)
    {
      double xq = ctoh2 * d2;
      xq = dlt(xq, V.c4) ? xq : V.c4;
      double fq;
      const int it = tab_place(xq, fq);
      const D4 g = V.gd[it];
      a = g.x + fq * g.y;
      b = g.z + fq * g.w;
    }
    const unsigned im = __ballot_sync(full, in);
    if (in) { const int k = c + __popc(im & below); S.w[k] = a; S.w[MTERM + k] = -b; }
    c += __popc(im);
    if (c > MTERM - 32 || q + 32 >= q1)
    {
      __syncthreads();
      if (lane < 2) for (int k = 0; k < c; k++) su = su + S.w[lane * MTERM + k];
      __syncthreads();
      c = 0;
    }
  }
  const double wn = __shfl_sync(0xffffffffu, su, 0), om0 = __shfl_sync(0xffffffffu, su, 1) / h;
  f = wn - V.nnopt;
  df = om0;
  return true;
}

// the particle at place tl of the chunk: its record and its list, as k_solve makes them, if it can be done
__device__ __forceinline__ void many_particle(const View &V, ManySh &S, int lane, int tl)
{
  const unsigned full = 0xffffffffu, below = (1u << lane) - 1u;
  int i;
  D4 r;
  bool gas;
  double hin, divvi = 0.0, Rc2;
  load_start(V, tl, i, r, gas, hin, divvi, Rc2);
  Rc2 = Rc2 * (GROW * GROW);
  int m = many_search(V, S, lane, r.x, r.y, r.z, Rc2);
  if (m < 0) return;
  double hpi = hin;
  if (gas)
  {
    SolveSt T;
    solve_init(V, hin, divvi, T);
    while (T.phase < 3)
    {
      double f, df;
      if (!many_fun(V, S, lane, r.x, r.y, r.z, m, Rc2, T.h, f, df)) return;
      solve_post(T, f, df, V.hnr);
    }
    if (T.phase != 3) return;
    hpi = T.hsol + V.hfloor;
  }
  const double r2f = 4.0 * (hpi * hpi);
  if (r2f > Rc2)
  {
    Rc2 = r2f * (GROW * GROW);
    m = many_search(V, S, lane, r.x, r.y, r.z, Rc2);
    if (m < 0) return;
  }
  // the sums of finish_particle: rho, omega, psi, wn and 0mega, a thread for each
  const double h2 = hpi * hpi, ctoh2 = V.ctab / h2;
  const double hpt = hpi - V.hfloor, h2t = hpt * hpt, ctoh2t = V.ctab / h2t;
  const bool samet = V.hfloor == 0.0;
  double su = 0.0;
  int nn = 0, nt = 0;
  __syncthreads();
  for (int q = lane, q1 = (m + 31) / 32 * 32; q < q1; q += 32)
  {
    double tr = 0.0, tg = 0.0, tp = 0.0, tw = 0.0, to = 0.0;
    const double r2p = q < m ? S.cd[q] : r2f;
    const unsigned w = q < m ? S.ck[q] : 0u;
    const bool gj = (w & 1u) != 0u, in = dlt(r2p, r2f) && (gas || gj);
    if (dlt(r2p, r2f))
    {
      nn++;
      if (in)
      {
        const double amj = V.am[w >> 1];
        const double xqr = ctoh2 * r2p;
        const double xq = dlt(xqr, V.c4) ? xqr : V.c4;
        double fq;
        const int it = tab_place(xq, fq);
        if (gj)
        {
          const D4 v = V.wd[it];
          tr = amj * (v.x + fq * v.y);
          tg = amj * (v.z + fq * v.w);
        }
        if (gas && (V.nselfg == 1 || !gj))
        {
          const double2 p = V.pd[it];
          tp = amj * (p.x + fq * p.y);
        }
        if (gas && gj && dlt(r2p, 4.0 * h2t))
        {
          int itt = it;
          double fqt = fq;
          if (!(samet && dle(xqr, V.c4)))
          {
            const double xqt = ctoh2t * r2p;
            itt = tab_place(xqt, fqt);
          }
          const D4 g = V.gd[itt];
          tw = g.x + fqt * g.y;
          to = g.z + fqt * g.w;
        }
      }
    }
    const unsigned im = __ballot_sync(full, in);
    if (in)
    {
      const int k = nt + __popc(im & below);
      S.w[k] = tr;
      S.w[MTERM + k] = tg;
      S.w[2 * MTERM + k] = tp;
      S.w[3 * MTERM + k] = tw;
      S.w[4 * MTERM + k] = -to;
    }
    nt += __popc(im);
    if (nt > MTERM - 32 || q + 32 >= q1)
    {
      __syncthreads();
      if (lane < 5) for (int k = 0; k < nt; k++) su = su + S.w[lane * MTERM + k];
      __syncthreads();
      nt = 0;
    }
  }
  double rho = __shfl_sync(full, su, 0), omg = __shfl_sync(full, su, 1), psi = __shfl_sync(full, su, 2), om0 = __shfl_sync(full, su, 4);
  const double wn = __shfl_sync(full, su, 3);
  if (gas)
  {
    const double h3 = hpi * h2, h4 = h2 * h2;
    rho = rho / h3;
    omg = omg / h4;
    psi = psi / h2;
    om0 = om0 / hpt;
    if (om0 == 0.0) { om0 = 1.0e-4; omg = 0.0; psi = 0.0; }
  }
  else
  {
    rho = rho / ((hpi * hpi) * hpi);
    omg = 0.0;
    psi = 0.0;
    om0 = 1.0e30;
  }
  for (int o = 16; o > 0; o >>= 1) nn += __shfl_xor_sync(full, nn, o);
  int base = lane == 0 ? atomicAdd(V.ltot, nn) : 0;
  base = __shfl_sync(full, base, 0);
  if (base + nn > V.lroom) return;
  int c = 0;
  for (int q = lane; q < (m + 31) / 32 * 32; q += 32)
  {
    const bool in = q < m && dlt(S.cd[q], r2f);
    const unsigned im = __ballot_sync(full, in);
    if (in) V.list[base + c + __popc(im & below)] = (int)(S.ck[q] >> 1) + 1;
    c += __popc(im);
  }
  if (lane == 0)
  {
    SphOut o;
    o.hp = hpi; o.rho = rho; o.omega = omg; o.om0 = om0; o.psi = psi; o.wn = wn;
    o.idx = i; o.nn = nn; o.first = base; o.flag = 0;
    V.out[V.tbase + tl] = o;
  }
}

__global__ void k_many(View V)
{
  __shared__ ManySh S;
  const int lane = threadIdx.x;
  for (;;)
  {
    int q = lane == 0 ? atomicAdd(V.nmany + 256, 1) : 0;
    q = __shfl_sync(0xffffffffu, q, 0);
    if (q >= V.nmany[0]) return;
    many_particle(V, S, lane, V.manyq[q]);
  }
}


// ---------------------------------------------------------------------------------------------------- one device
// What the CPU needs of the results of a call of the kernel, for the particles in the order of the particles (not in the order of the curve): hp, rho, nn and whether the GPU left
// the particle to the CPU.  The rest of the records (omega, 0mega, psi, wn, the places of the lists) is read only by the pair sums of the CPU, which are not made in a run that keeps
// the lists on the device; fetch_records brings it when the CPU needs it.
struct HRec
{
  double hp, rho;
  int nn, flag;
};
constexpr int FLCAP = 4096;   // the records left to the CPU that are listed on the device (the rest are found by a scan of the records)

// the records of the call in the order of the particles; the records left to the CPU are listed (their place in out and their particle)
__global__ void dev_unperm(int nown, int nlow, const SphOut *out, HRec *hrec, int *fcnt, int2 *flo)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nown) return;
  const SphOut s = out[o];
  HRec r;
  r.hp = s.hp; r.rho = s.rho; r.nn = s.nn; r.flag = s.flag;
  hrec[s.idx - nlow] = r;
  if (s.flag)
  {
    const int q = atomicAdd(fcnt, 1);
    if (q < FLCAP) flo[q] = make_int2(o, s.idx);
  }
}

// the same as three arrays one after the other, for the copies that go straight to those of the CPU (see Direct).  A particle left to the CPU has the guess of h it came with (hp0), which
// is what the CPU starts from
__global__ void dev_unperm3(int nown, int nlow, const SphOut *out, const double *hp0, double *hp, double *rho, int *nn, int *fcnt, int2 *flo)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nown) return;
  const SphOut s = out[o];
  const int i = s.idx - nlow;
  hp[i] = s.flag ? hp0[i] : s.hp;
  rho[i] = s.flag ? 0.0 : s.rho;
  nn[i] = s.flag ? 0 : s.nn;
  if (s.flag)
  {
    const int q = atomicAdd(fcnt, 1);
    if (q < FLCAP) flo[q] = make_int2(o, s.idx);
  }
}

struct Dev
{
  int id = -1;
  cudaStream_t st = 0, st2 = 0;   // st: the build of the tree of boxes; st2: the copies of the results
  cudaStream_t sh = 0;            // the copies of the masses, u, h and div v (they do not wait for the build of the tree of boxes)
  cudaStream_t sc[4] = {0, 0, 0, 0};   // the kernels of the chunks, on different streams so that the tail of one is filled by the next
  cudaEvent_t evB = 0;            // the tree of boxes is built
  cudaEvent_t evH = 0;            // the masses, u, h and div v are on the device (the second stream of the copies)
  int ncap = 0, nowncap = 0, chcap = 0;
  double *x = 0, *y = 0, *z = 0, *am = 0, *u = 0, *hp = 0, *divv = 0, *bbpart = 0, *bb = 0;
  D4 *gd = 0, *wd = 0;         // the tables of the kernel (see View)
  double2 *pd = 0;
  double ctab = 0;
  int ntab = 0;
  unsigned long long *keya = 0, *keyb = 0;
  int *ida = 0, *idb = 0;
  D4 *rec = 0;
  float4 *frec = 0, *box = 0;
  int *oflag = 0, *oscan = 0;
  int *tgt = 0, *cnt = 0;      // cnt[0]: number of particles of the rank
  SphOut *out = 0;
  int *list = 0, *ccnt = 0;    // the lists of chunk c start at c*chunk*CAP, ccnt[c] entries; ccnt[256+c]: the particles of chunk c in manyq, ccnt[512+c]: those taken (see View)
  int *manyq = 0;              // the places of the particles of chunk c with many candidates start at c*chunk
  void *tmp = 0;
  size_t tmpbytes = 0;
  int nlev = 0, loff[MAXLEV], lcnt[MAXLEV], nbox = 0;
  SphOut *hout = 0;            // pinned
  int *hcc = 0;                // pinned: the entries of the lists of each chunk; from 256 on, its particles with many candidates
  int houtcap = 0;
  HRec *hrecd = 0, *hrech = 0; // the results the CPU needs, in the order of the particles: on the device, and pinned
  int *fcntd = 0, *fcnth = 0;  // how many records the kernel left to the CPU: on the device, and pinned
  int2 *flod = 0, *floh = 0;   // the first FLCAP of them (place in out, particle): on the device, and pinned
  // Verlet lists (see View): the lists of the particles of the rank, where the positions were when they were built, the displacement since
  int *vl_len = 0, *vl_idx = 0, *vnfall = 0;
  double *vl_R = 0, *vxr = 0, *vyr = 0, *vzr = 0, *vdmax = 0, *vpart = 0;
  size_t vnown = 0, vn = 0;      // room for this many particles of the rank and in all
  bool vvalid = false;           // lists have been built, for the particles vbn of which vbnown are the rank's from vbnlow
  int vbn = 0, vbnlow = 0, vbnown = 0;
  bool vforce = false;           // the next call builds them again (too many lists did not reach)
  int vused = 0;                 // calls that have used the lists since they were built
  int voff = 0;                  // calls left in which the lists are not used (they were built again too soon)
  int vofflen = 24;              // how many the next time
  std::vector<cudaEvent_t> evS, evC;   // the kernels of chunk c done / the copies of chunk c done
};

std::vector<Dev> g_dev;
bool g_ready = false;
bool g_move = false;      // the grid of the curve is another one at each step (k_bbox_final)
// ngravrebuild>1 with the tree of the gravity made on the device (gpu_sph_order_): the order of the particles along the curve, which is the structure of that tree too, is made in some of the steps and
// held in the others.  Only the order is that of an earlier step: the boxes and the nodes are made of the positions of now, so nothing is less accurate, but the particles of a leaf get a little farther
// apart.  step, next: what the CPU said of this step (-1: the calls are not those of a step) and of the one after it, which the device begins by itself: 0 the order is made, 1 it may be held.  n: of how
// many particles is the order that can be held (0: there is none; the calls outside the steps leave none); id: its number; last: the last build held it; made, held: how many steps did it
struct Order { int step, next, n; long long id; bool last; long long made, held; } g_order = {-1, 0, 0, 0, false, 0, 0};

// what the last call of the smoothing-length kernel left on the devices (the forces can use it if it is for the same particles): valid after a call
// that made every particle on the GPU
struct BState
{
  bool valid;
  int n, nlow, nown, ch;
  // the particles that the kernel left to the CPU (more than CAP candidates): for each device the numbers of their
  // records; the forces put what the CPU made of them into those records and into the lists of the device
  int nflag;
  std::vector<std::vector<int> > frec;
};
BState g_bs = {false, 0, 0, 0, 0, 0, std::vector<std::vector<int> >()};

// the particles with more than CAP candidates that k_many was given in the calls whose results were used, and the particles left to the CPU (for log0.sph)
long long g_nmany = 0, g_nleft = 0;

// where the lists made by the last call are on the devices and where they go in list() of the caller, for gpu_sph_getlists_
struct LState
{
  bool valid;
  int ch;
  std::vector<std::vector<long long> > base, tot;   // for each device and chunk: where in list() it goes (from 0) and how many entries
};
LState g_ls = {false, 0, std::vector<std::vector<long long> >(), std::vector<std::vector<long long> >()};

template <class T> void dfree(T *&p) { if (p) { cudaFree(p); p = 0; } }

void freedev(Dev &d)
{
  g_order.n = 0;
  cudaSetDevice(d.id);
  dfree(d.x); dfree(d.y); dfree(d.z); dfree(d.am); dfree(d.u); dfree(d.hp); dfree(d.divv); dfree(d.bbpart); dfree(d.bb);
  dfree(d.keya); dfree(d.keyb); dfree(d.ida); dfree(d.idb); dfree(d.rec); dfree(d.frec); dfree(d.box);
  dfree(d.oflag); dfree(d.oscan); dfree(d.tgt); dfree(d.cnt); dfree(d.out); dfree(d.list); dfree(d.ccnt); dfree(d.manyq); dfree(d.tmp);
  if (d.hout) { cudaFreeHost(d.hout); d.hout = 0; }
  if (d.hcc) { cudaFreeHost(d.hcc); d.hcc = 0; }
  dfree(d.hrecd); dfree(d.fcntd); dfree(d.flod);
  if (d.hrech) { cudaFreeHost(d.hrech); d.hrech = 0; }
  if (d.fcnth) { cudaFreeHost(d.fcnth); d.fcnth = 0; }
  if (d.floh) { cudaFreeHost(d.floh); d.floh = 0; }
  d.ncap = d.nowncap = d.chcap = 0; d.tmpbytes = 0; d.houtcap = 0;
}

template <class T> void dmalloc(T *&p, size_t count)
{
  CK(cudaMalloc((void **)&p, std::max<size_t>(count, 1) * sizeof(T)));
}

// A copy to the device from ordinary memory that is over when this returns.  (cudaMemcpy returns when the data have left the memory of the host, not when they have arrived, and it is in the default
// stream, which the streams of this file do not wait for: a kernel queued next could still find what was in that place before)
void copy_in(void *to, const void *from, size_t bytes)
{
  CK(cudaMemcpy(to, from, bytes, cudaMemcpyHostToDevice));
  CK(cudaStreamSynchronize(0));
}

// the particles of a chunk (SPHGPU_CHUNK in the environment changes it)
int chunk_size()
{
  static const int c = getenv("SPHGPU_CHUNK") ? std::max(1024, atoi(getenv("SPHGPU_CHUNK"))) : 262144;
  return c;
}

// room for n particles of which nown are the rank's, in chunks of ch
void reserve(Dev &d, int n, int nown, int ch)
{
  // the places in the lists of a device are held in an int
  if (((size_t)nown + ch) * CAP > 2147483647ULL) throw SphError(4, "too many particles for the lists of one GPU: a smaller SPHCAP, more ranks or more GPUs");
  CK(cudaSetDevice(d.id));
  if (n > d.ncap || nown > d.nowncap || ch > d.chcap)
  {
    cudaStreamSynchronize(d.st);
    cudaStreamSynchronize(d.st2);
    if (d.sh) cudaStreamSynchronize(d.sh);
    for (int q = 0; q < 4; q++) if (d.sc[q]) cudaStreamSynchronize(d.sc[q]);
    const int ncap = std::max(n, d.ncap) + std::max(n, d.ncap) / 16 + 1024;
    const int ocap = std::max(nown, d.nowncap) + std::max(nown, d.nowncap) / 16 + 1024;
    const int chcap = std::max(ch, d.chcap);
    freedev(d);
    CK(cudaSetDevice(d.id));
    dmalloc(d.x, ncap); dmalloc(d.y, ncap); dmalloc(d.z, ncap); dmalloc(d.am, ncap); dmalloc(d.u, ncap);
    dmalloc(d.hp, ocap); dmalloc(d.divv, ocap);
    dmalloc(d.bbpart, 6 * 256); dmalloc(d.bb, 11);
    dmalloc(d.keya, ncap); dmalloc(d.keyb, ncap); dmalloc(d.ida, ncap); dmalloc(d.idb, ncap);
    dmalloc(d.rec, ncap); dmalloc(d.frec, ncap);
    // the boxes: the levels sum to less than n/LEAF*(1+1/BR+...) + a few nodes per level
    dmalloc(d.box, 2 * ((size_t)ncap / LEAF * 4 / 3 + 4 * MAXLEV));
    dmalloc(d.oflag, ncap); dmalloc(d.oscan, ncap); dmalloc(d.tgt, ncap); dmalloc(d.cnt, 4);
    dmalloc(d.out, ocap);
    dmalloc(d.hrecd, ocap); dmalloc(d.fcntd, 4); dmalloc(d.flod, FLCAP);
    dmalloc(d.list, ((size_t)ocap + chcap) * CAP);
    dmalloc(d.ccnt, 3 * 256);
    dmalloc(d.manyq, ocap);
    size_t b1 = 0, b2 = 0;
    CK(cub::DeviceRadixSort::SortPairs(NULL, b1, (unsigned long long *)0, (unsigned long long *)0, (int *)0, (int *)0, ncap, 0, 63));
    CK(cub::DeviceScan::ExclusiveSum(NULL, b2, (int *)0, (int *)0, ncap));
    d.tmpbytes = std::max(b1, b2) + 256;
    CK(cudaMalloc(&d.tmp, d.tmpbytes));
    CK(cudaMallocHost((void **)&d.hout, (size_t)ocap * sizeof(SphOut)));
    CK(cudaMallocHost((void **)&d.hcc, 2 * 256 * sizeof(int)));
    CK(cudaMallocHost((void **)&d.hrech, (size_t)ocap * sizeof(HRec)));
    CK(cudaMallocHost((void **)&d.fcnth, 4 * sizeof(int)));
    CK(cudaMallocHost((void **)&d.floh, FLCAP * sizeof(int2)));
    d.houtcap = ocap;
    d.ncap = ncap; d.nowncap = ocap; d.chcap = chcap;
  }
  if (!d.evB) CK(cudaEventCreateWithFlags(&d.evB, cudaEventDisableTiming));
  if (!d.evH) CK(cudaEventCreateWithFlags(&d.evH, cudaEventDisableTiming));
  if (!d.sh) CK(cudaStreamCreateWithFlags(&d.sh, cudaStreamNonBlocking));
  for (int k = 0; k < 4; k++)
    if (!d.sc[k]) CK(cudaStreamCreateWithFlags(&d.sc[k], cudaStreamNonBlocking));
  while (d.evS.size() < 256)
  {
    cudaEvent_t a, b;
    CK(cudaEventCreateWithFlags(&a, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&b, cudaEventDisableTiming));
    d.evS.push_back(a);
    d.evC.push_back(b);
  }
}

// room for the Verlet lists of nown particles of the rank, n in all; false (and no lists) if the memory is not there
bool vl_reserve(Dev &d, int n, int nown)
{
  CK(cudaSetDevice(d.id));
  if ((size_t)nown > d.vnown || (size_t)n > d.vn || !d.vl_len)
  {
    cudaStreamSynchronize(d.st);
    dfree(d.vl_len); dfree(d.vl_idx); dfree(d.vnfall); dfree(d.vl_R); dfree(d.vxr); dfree(d.vyr); dfree(d.vzr); dfree(d.vdmax); dfree(d.vpart);
    d.vvalid = false;
    const size_t ocap = (size_t)nown + nown / 16 + 1024, ncap = (size_t)n + n / 16 + 1024;
    try
    {
      dmalloc(d.vl_len, ocap); dmalloc(d.vl_idx, ocap * CAP); dmalloc(d.vl_R, ocap);
      dmalloc(d.vxr, ncap); dmalloc(d.vyr, ncap); dmalloc(d.vzr, ncap);
      dmalloc(d.vdmax, 4); dmalloc(d.vpart, 256); dmalloc(d.vnfall, 4);
    }
    catch (const SphError &)
    {
      dfree(d.vl_len); dfree(d.vl_idx); dfree(d.vnfall); dfree(d.vl_R); dfree(d.vxr); dfree(d.vyr); dfree(d.vzr); dfree(d.vdmax); dfree(d.vpart);
      cudaGetLastError();
      return false;
    }
    d.vnown = ocap;
    d.vn = ncap;
  }
  return true;
}

// Pin the arrays of the caller so that the copies are fast; harmless if it cannot be done.  The arrays lie one after the other in
// common blocks, so two of them can share a page, and a page can be registered once: the ranges are made of whole pages, merged
// where they touch, and each merged range is registered the first time it is asked for.
std::vector<std::pair<uintptr_t, uintptr_t> > g_pinned;
std::vector<char> g_pinok;      // for each of them: the driver took it

void pin_all(const std::vector<std::pair<const void *, size_t> > &arrays)
{
  const uintptr_t page = 4096;
  std::vector<std::pair<uintptr_t, uintptr_t> > r;
  for (size_t k = 0; k < arrays.size(); k++)
  {
    const uintptr_t a = (uintptr_t)arrays[k].first, b = a + arrays[k].second;
    r.push_back(std::make_pair(a / page * page, (b + page - 1) / page * page));
  }
  std::sort(r.begin(), r.end());
  std::vector<std::pair<uintptr_t, uintptr_t> > m;
  for (size_t k = 0; k < r.size(); k++)
  {
    if (!m.empty() && r[k].first <= m.back().second) m.back().second = std::max(m.back().second, r[k].second);
    else m.push_back(r[k]);
  }
  for (size_t k = 0; k < m.size(); k++)
  {
    bool known = false;
    for (size_t j = 0; j < g_pinned.size(); j++)
      if (m[k].first < g_pinned[j].second && g_pinned[j].first < m[k].second) known = true;  // done (or overlapping: leave it)
    if (known) continue;
    g_pinned.push_back(m[k]);
    const cudaError_t e = cudaHostRegister((void *)m[k].first, m[k].second - m[k].first, cudaHostRegisterPortable);
    g_pinok.push_back(e == cudaSuccess);
    if (e != cudaSuccess) cudaGetLastError();
  }
}

// whether the memory at p lies in one registered range (a copy from one range to another, or out of one, is refused)
bool is_pinned(const void *p, size_t bytes)
{
  const uintptr_t a = (uintptr_t)p, b = a + bytes;
  for (size_t j = 0; j < g_pinned.size(); j++)
    if (g_pinok[j] && g_pinned[j].first <= a && b <= g_pinned[j].second) return true;
  return false;
}

inline int nblocks(int n, int t) { return (n + t - 1) / t; }

// SPHGPU_NOMANY=1 leaves the particles with more than CAP candidates to the CPU (the same bits)
bool many_enabled()
{
  static const bool e = getenv("SPHGPU_NOMANY") == NULL;
  return e;
}
// the entries that the lists of a chunk of cn particles have room for: CAP for each, and most need less than half of it, so the long lists of k_many have room too.  What does not fit goes to the CPU
// (SPHGPU_MANYROOM, a test: k_many finds this much for each particle)
inline int list_room(int cn) { return cn * CAP; }
int many_room(int cn)
{
  static const int r = getenv("SPHGPU_MANYROOM") ? std::min(CAP, std::max(0, atoi(getenv("SPHGPU_MANYROOM")))) : CAP;
  return cn * r;
}

// The number of the data that the tree of the gravity is made from (the particles on the device in the order of the curve, and their records): another one whenever something writes them
long long g_tid = 0;

// Copies the particles to the device and builds the tree of boxes there, up to the places of the rank's particles in the
// order of the curve (d.tgt, d.cnt[0]): asynchronous.  hp: the smoothing lengths of the rank's particles (nown of them).
// hold: as Order::step
void upload_and_build(Dev &d, int n, int nlow, int nup, const double *x, const double *y, const double *z, const double *am,
                      const double *u, const double *hp, const double *divv, int hold, bool resident = false)
{
  CK(cudaSetDevice(d.id));
  const int nown = nup - nlow;
  const bool mk = (&d == &g_dev[0]);
  if (mk) mark("start", d.st);
  g_tid++;
  CK(cudaMemsetAsync(d.cnt, 0, 4 * sizeof(int), d.st));
  if (!resident)
  {
    // the positions first: the box, the keys and the sort need nothing else, and the rest (masses, u, h, div v) is on its way on another stream meanwhile; the gather waits for it
    CK(cudaMemcpyAsync(d.x, x, (size_t)n * 8, cudaMemcpyHostToDevice, d.st));
    CK(cudaMemcpyAsync(d.y, y, (size_t)n * 8, cudaMemcpyHostToDevice, d.st));
    CK(cudaMemcpyAsync(d.z, z, (size_t)n * 8, cudaMemcpyHostToDevice, d.st));
    CK(cudaMemcpyAsync(d.am, am, (size_t)n * 8, cudaMemcpyHostToDevice, d.sh));
    CK(cudaMemcpyAsync(d.u, u, (size_t)n * 8, cudaMemcpyHostToDevice, d.sh));
    CK(cudaMemcpyAsync(d.hp, hp, (size_t)nown * 8, cudaMemcpyHostToDevice, d.sh));
    CK(cudaMemcpyAsync(d.divv, divv, (size_t)nown * 8, cudaMemcpyHostToDevice, d.sh));
    CK(cudaEventRecord(d.evH, d.sh));
  }
  else
  {
    // (the integration on the device has just made the positions, u, h and div v on this stream: there is nothing to wait for)
    CK(cudaEventRecord(d.evH, d.st));
  }
  if (mk) mark("h2d", d.st);
  // the box of the particles and the curve
  const int nbb = std::min(256, nblocks(n, 256));
  k_bbox<<<nbb, 256, 0, d.st>>>(n, d.x, d.y, d.z, d.bbpart);
  k_bbox_final<<<1, 256, 0, d.st>>>(nbb, d.bbpart, d.bb, g_move && g_dev.size() == 1);
  if (mk) mark("bbox", d.st);
  size_t bytes = d.tmpbytes;
  const bool one = g_dev.size() == 1;
  g_order.last = hold > 0 && one && g_order.n == n;
  if (!g_order.last)
  {
    g_order.n = 0;
    g_order.id++;
    k_hilbert<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.x, d.y, d.z, d.bb, d.keya, d.ida);
    if (mk) mark("curve", d.st);
    CK(cub::DeviceRadixSort::SortPairs(d.tmp, bytes, d.keya, d.keyb, d.ida, d.idb, n, 0, 63, d.st));
  }
  g_order.n = hold >= 0 && one ? n : 0;
  if (mk) mark("sort", d.st);
  CK(cudaStreamWaitEvent(d.st, d.evH, 0));
  k_gather<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.idb, d.x, d.y, d.z, d.am, d.u, d.bb, d.rec, d.frec);
  if (mk) mark("gather", d.st);
  // the boxes
  const int nl = (n + LEAF - 1) / LEAF;
  int lev = 0, off = 0;
  d.lcnt[0] = nl;
  d.loff[0] = 0;
  while (d.lcnt[lev] > 1)
  {
    off += d.lcnt[lev];
    lev++;
    if (lev >= MAXLEV) throw SphError(3, "too many levels in the tree of boxes");
    d.lcnt[lev] = (d.lcnt[lev - 1] + BR - 1) / BR;
    d.loff[lev] = off;
  }
  d.nlev = lev + 1;
  d.nbox = off + 1;
  k_leafbox<<<nblocks(nl, 128), 128, 0, d.st>>>(n, nl, d.frec, d.box);
  for (int l = 1; l < d.nlev; l++)
    k_upbox<<<nblocks(d.lcnt[l], 128), 128, 0, d.st>>>(d.lcnt[l], d.lcnt[l - 1], d.loff[l - 1], d.loff[l], d.box);
  if (mk) mark("boxes", d.st);
  // the particles of the rank, in the order of the curve
  k_ownflag<<<nblocks(n, 256), 256, 0, d.st>>>(n, nlow, nup, d.idb, d.oflag);
  bytes = d.tmpbytes;
  CK(cub::DeviceScan::ExclusiveSum(d.tmp, bytes, d.oflag, d.oscan, n, d.st));
  k_ownlist<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.oflag, d.oscan, d.tgt, d.cnt);
  if (mk) mark("own", d.st);
  CK(cudaGetLastError());
}

struct Phys { double dt, hfloor, nnopt; int nselfg; const double *dtp = 0; };     // (dtp: see View)

View makeview(const Dev &d, int ndev, int idev, int n, int nlow, int nup, const Phys &ph)
{
  View V;
  memset(&V, 0, sizeof V);
  V.n = n; V.nlow = nlow; V.nup = nup;
  V.rec = d.rec; V.frec = d.frec; V.perm = d.idb; V.box = d.box;
  V.nlev = d.nlev;
  for (int l = 0; l < d.nlev; l++) { V.loff[l] = d.loff[l]; V.lcnt[l] = d.lcnt[l]; }
  V.hp = d.hp; V.divv = d.divv; V.am = d.am; V.gd = d.gd; V.wd = d.wd; V.pd = d.pd;
  V.ctab = d.ctab; V.c4 = 4.0 * d.ctab; V.dt = ph.dt; V.dtp = ph.dtp; V.dxfrac = ph.dt > 0.0 ? g_hdrift : 0.5; V.hnr = g_hnr; V.hfloor = ph.hfloor; V.nnopt = ph.nnopt; V.nselfg = ph.nselfg;
  V.tgt = d.tgt; V.ntgt = d.cnt; V.bb = d.bb;
  V.flagmod = getenv("SPHGPU_FLAGMOD") ? atoi(getenv("SPHGPU_FLAGMOD")) : 0;
  V.dev = idev; V.ndev = ndev;
  V.out = d.out;
  return V;
}

// the particles of the rank that device k of ndev takes (all the rank's particles are targets)
inline int slice_of(int nown, int ndev, int k) { return (int)(((long long)nown * (k + 1)) / ndev - ((long long)nown * k) / ndev); }

// The arrays of the caller that the results go to (Fortran arrays, index from 0 here).
struct Host
{
  double *hp, *rho, *omega, *om0, *psi, *wn, *zeta;
  const double *u;
  int *nn, *first, *sflag;   // nn and first indexed by the particle; sflag by the particle of the rank
  int *list;
  size_t listcap;
  bool skiplist;             // the lists stay on the device (they are copied by gpu_sph_getlists_ if the CPU needs them)
};

// Launches the work of one device: for each chunk of its particles the kernel (on one of four streams, so that the tail of one chunk is
// filled by the next), then an event.  Asynchronous.  ev: with SPHGPU_PROF=2 on the first device, the events between the kernels.
void launch_chunks(Dev &d, const View &V0, int slice, int ch, std::vector<cudaEvent_t> *ev)
{
  CK(cudaSetDevice(d.id));
  const int nch = (slice + ch - 1) / ch;
  if (nch > 250) throw SphError(3, "too many chunks");
  CK(cudaMemsetAsync(d.ccnt, 0, 3 * 256 * sizeof(int), d.st));
  CK(cudaEventRecord(d.evB, d.st));
  for (int c = 0; c < nch; c++)
  {
    cudaStream_t sc = d.sc[c % 4];
    CK(cudaStreamWaitEvent(sc, d.evB, 0));
    View V = V0;
    V.tbase = c * ch;
    V.cn = std::min(ch, slice - c * ch);
    V.list = d.list + (size_t)c * ch * CAP;
    V.ltot = d.ccnt + c;
    V.manyq = many_enabled() ? d.manyq + (size_t)c * ch : 0;
    V.nmany = d.ccnt + 256 + c;
    V.lroom = many_room(V.cn);
    if (ev)
    {
      cudaEvent_t e;
      cudaEventCreate(&e); cudaEventRecord(e, sc); ev->push_back(e);
    }
    k_solve<<<nblocks(V.cn, NTHR), NTHR, 0, sc>>>(V);
    if (V.manyq) k_many<<<std::min(MBLK, nblocks(V.cn, 32)), 32, 0, sc>>>(V);
    CK(cudaGetLastError());
    if (ev)
    {
      cudaEvent_t e;
      cudaEventCreate(&e); cudaEventRecord(e, sc); ev->push_back(e);
    }
    CK(cudaEventRecord(d.evS[c], sc));
  }
}

// ---------------------------------------------------------------------------------------------------- the Verlet lists and the launch of the kernels of a call
// What a call does to the state of the Verlet lists before its results are used, kept so that it can be put back if a call that was made in advance (see IntState) is not used
struct VerletSnap
{
  bool vvalid = false, vforce = false;
  int vused = 0, voff = 0, vofflen = 24, vbn = 0, vbnlow = 0, vbnown = 0;
};
VerletSnap verlet_snap(const Dev &d)
{
  VerletSnap s;
  s.vvalid = d.vvalid; s.vforce = d.vforce; s.vused = d.vused; s.voff = d.voff; s.vofflen = d.vofflen; s.vbn = d.vbn; s.vbnlow = d.vbnlow; s.vbnown = d.vbnown;
  return s;
}
void verlet_restore(Dev &d, const VerletSnap &s, int vmode)
{
  d.vvalid = s.vvalid; d.vforce = s.vforce; d.vused = s.vused; d.voff = s.voff; d.vofflen = s.vofflen; d.vbn = s.vbn; d.vbnlow = s.vbnlow; d.vbnown = s.vbnown;
  if (vmode == 2) d.vvalid = false;   // (the call wrote the lists again: the ones that were there are gone)
}

// Verlet lists: what a call decides and queues for them: built by this call (2), or used (1), or not at all (0)
int verlet_prep(int ndev, int n, int nlow, int nown, double skin)
{
  int vmode = 0;
  if (skin > 0.0 && ndev == 1 && nown > 0 && g_dev[0].voff > 0)
  {
    // the lists were built again too soon (see below): they are not used for a number of calls, counted, and then tried again
    g_dev[0].voff--;
    g_dev[0].vvalid = false;
  }
  else if (skin > 0.0 && ndev == 1 && nown > 0 && vl_reserve(g_dev[0], n, nown))
  {
    Dev &d = g_dev[0];
    CK(cudaSetDevice(d.id));
    const bool same = d.vvalid && d.vbn == n && d.vbnlow == nlow && d.vbnown == nown && !d.vforce;
    vmode = same ? 1 : 2;
    if (vmode == 2)
    {
      CK(cudaMemsetAsync(d.vl_len, 0xff, (size_t)nown * sizeof(int), d.st));
      CK(cudaMemcpyAsync(d.vxr, d.x, (size_t)n * 8, cudaMemcpyDeviceToDevice, d.st));
      CK(cudaMemcpyAsync(d.vyr, d.y, (size_t)n * 8, cudaMemcpyDeviceToDevice, d.st));
      CK(cudaMemcpyAsync(d.vzr, d.z, (size_t)n * 8, cudaMemcpyDeviceToDevice, d.st));
      CK(cudaMemsetAsync(d.vdmax, 0, sizeof(double), d.st));
    }
    else
    {
      const int nbm = std::min(256, nblocks(n, 256));
      k_vdmax<<<nbm, 256, 0, d.st>>>(n, d.x, d.y, d.z, d.vxr, d.vyr, d.vzr, d.vpart);
      k_vdmax_final<<<1, 256, 0, d.st>>>(nbm, d.vpart, d.vdmax);
    }
    CK(cudaMemsetAsync(d.vnfall, 0, sizeof(int), d.st));
    d.vforce = false;
  }
  return vmode;
}

// what the kernel needs to read the Verlet lists
inline void verlet_view(View &V, const Dev &d, int vmode, double skin)
{
  if (!vmode) return;
  V.vmode = vmode; V.px = d.x; V.py = d.y; V.pz = d.z; V.pu = d.u; V.vl_len = d.vl_len; V.vl_idx = d.vl_idx; V.vl_R = d.vl_R;
  V.dmaxp = d.vdmax; V.vskin = skin; V.nfall = d.vnfall;
}

// the kernels of the smoothing lengths of the devices (ev: with SPHGPU_PROF=2 the events between them, on the first device)
void launch_all(int ndev, int n, int nlow, int nup, const Phys &ph, int vmode, double skin, int nown, int ch, std::vector<cudaEvent_t> *ev)
{
  g_tid++;
  for (int k = 0; k < ndev; k++)
  {
    Dev &d = g_dev[k];
    CK(cudaSetDevice(d.id));
    View V = makeview(d, ndev, k, n, nlow, nup, ph);
    verlet_view(V, d, vmode, skin);
    const int ns = slice_of(nown, ndev, k);
    if (k == 0) mark("(before the kernels)", d.st);
    if (ns > 0) launch_chunks(d, V, ns, ch, k == 0 ? ev : 0);
  }
}

// after the results of a call have been collected: what the Verlet lists learn from it
void verlet_post(int vmode, int n, int nlow, int nown, double skin, int ierr, int plev)
{
  if (!vmode) return;
  Dev &d = g_dev[0];
  CK(cudaSetDevice(d.id));
  if (ierr == 0)
  {
    int nf = 0;
    double dm = 0.0;
    CK(cudaMemcpy(&nf, d.vnfall, sizeof nf, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(&dm, d.vdmax, sizeof dm, cudaMemcpyDeviceToHost));
    if (vmode == 2) { d.vvalid = true; d.vbn = n; d.vbnlow = nlow; d.vbnown = nown; d.vused = 0; }
    // the lists are built again when more than 2% of the particles have a list that no longer reaches the radius they need: a geometric criterion
    d.vforce = (vmode == 1) && ((long long)nf * 50 > (long long)nown);
    if (vmode == 1) d.vused++;
    // A list set that served fewer than VMINLIFE calls (counted, not timed) costs more than it saves, because building it is dearer than a plain search: the lists are
    // then left alone for vofflen calls, which doubles each time up to 384 and goes back to 24 when a set lasts; after them they are built again and judged again
    if (d.vforce)
    {
      if (d.vused + 1 < VMINLIFE) { d.voff = d.vofflen; d.vofflen = std::min(2 * d.vofflen, 384); d.vvalid = false; }
      else d.vofflen = 24;
    }
    if (plev) fprintf(stderr, "SPHGPU verlet: %s, largest displacement %.3e, %d of %d lists did not reach%s%s\n", vmode == 2 ? "built" : "used", dm, nf, nown, d.vforce ? " (built again next call)" : "", d.voff > 0 ? " (off)" : "");
  }
  else d.vvalid = false;
}

// The results, chunk by chunk as the kernels finish them: the number of entries of the lists of the chunk is read, the records and the
// lists are copied to the caller (the lists one after the other in list(1:), whatever the device), and the records of the chunk before
// are spread over the arrays of the caller while the copies and the kernels go on.  The arrays of the caller change as the records are
// spread: on a return with ierr=2 (the lists do not fit) the caller has to put back what it needs of them (the guess of h).
void drain(int nown, int nlow, int ch, const Host &H, int *ltot, int *ierr, long *nflagged, std::vector<std::vector<int> > *flagrec = 0)
{
  const int ndev = (int)g_dev.size();
  std::vector<int> slice(ndev), nch(ndev);
  int nchmax = 0;
  for (int k = 0; k < ndev; k++)
  {
    slice[k] = slice_of(nown, ndev, k);
    nch[k] = (slice[k] + ch - 1) / ch;
    nchmax = std::max(nchmax, nch[k]);
  }
  long long hb = 0;
  long nfl = 0;
  bool full = false;
  std::vector<std::vector<long long> > base(ndev, std::vector<long long>(nchmax + 1, 0)), tots(ndev, std::vector<long long>(nchmax + 1, 0));
  g_ls.valid = false;
  auto spread = [&](int c) {
    // the records of chunk c of every device, to the arrays of the caller
    for (int k = 0; k < ndev; k++)
    {
      if (c >= nch[k]) continue;
      Dev &d = g_dev[k];
      CK(cudaSetDevice(d.id));
      CK(cudaEventSynchronize(d.evC[c]));
      const int o0 = c * ch, o1 = std::min(slice[k], (c + 1) * ch);
      const long long b0 = base[k][c];
#pragma omp parallel for schedule(static) reduction(+ : nfl)
      for (int o = o0; o < o1; o++)
      {
        const SphOut s = d.hout[o];
        const int i = s.idx;
        H.sflag[i - nlow] = s.flag;
        nfl += s.flag;
        if (s.flag)
        {
          if (flagrec)
          {
#pragma omp critical(sphgpu_flagrec)
            (*flagrec)[k].push_back(o);
          }
          continue;
        }
        H.hp[i] = s.hp;
        H.rho[i] = s.rho;
        H.omega[i] = s.omega;
        H.om0[i] = s.om0;
        H.psi[i] = s.psi;
        if (H.u[i] != 0.0) H.wn[i] = s.wn;
        H.zeta[i] = 0.0;
        H.nn[i] = s.nn;
        H.first[i] = (int)(b0 + s.first);
      }
    }
  };
  for (int c = 0; c < nchmax; c++)
  {
    for (int k = 0; k < ndev; k++)
    {
      if (c >= nch[k]) continue;
      Dev &d = g_dev[k];
      CK(cudaSetDevice(d.id));
      CK(cudaEventSynchronize(d.evS[c]));
      CK(cudaMemcpyAsync(&d.hcc[c], d.ccnt + c, sizeof(int), cudaMemcpyDeviceToHost, d.st2));
      if (many_enabled()) CK(cudaMemcpyAsync(&d.hcc[256 + c], d.ccnt + 256 + c, sizeof(int), cudaMemcpyDeviceToHost, d.st2));
      CK(cudaStreamSynchronize(d.st2));
      const int o0 = c * ch, o1 = std::min(slice[k], (c + 1) * ch);
      const int tot = std::min(d.hcc[c], list_room(o1 - o0));      // (more: what was asked for by k_many and did not fit)
      base[k][c] = hb;
      if ((size_t)(hb + tot) > H.listcap) full = true;
      if (!full)
      {
        CK(cudaMemcpyAsync(d.hout + o0, d.out + o0, (size_t)(o1 - o0) * sizeof(SphOut), cudaMemcpyDeviceToHost, d.st2));
        if (!H.skiplist) CK(cudaMemcpyAsync(H.list + hb, d.list + (size_t)c * ch * CAP, (size_t)tot * 4, cudaMemcpyDeviceToHost, d.st2));
      }
      CK(cudaEventRecord(d.evC[c], d.st2));
      tots[k][c] = tot;
      hb += tot;
    }
    if (!full && c > 0) spread(c - 1);
  }
  for (int k = 0; k < ndev; k++)
  {
    CK(cudaSetDevice(g_dev[k].id));
    CK(cudaStreamSynchronize(g_dev[k].st2));
    CK(cudaStreamSynchronize(g_dev[k].st));
    for (int q = 0; q < 4; q++) CK(cudaStreamSynchronize(g_dev[k].sc[q]));
  }
  if (full) { *ierr = 2; return; }
  g_ls.valid = true; g_ls.ch = ch; g_ls.base = base; g_ls.tot = tots;
  if (nchmax > 0) spread(nchmax - 1);
  *ltot = (int)hb;
  if (nflagged) *nflagged = nfl;
  g_nleft += nfl;
  for (int k = 0; k < ndev && many_enabled(); k++)
    for (int c = 0; c < nch[k]; c++) g_nmany += g_dev[k].hcc[256 + c];
}


// ---------------------------------------------------------------------------------------------------- the results, in the order of the particles (one device)
// With one device and the lists kept on it (skiplist), the copies of the results are queued behind the kernels before the CPUs start their own work, with no call of the CPU in
// between: a kernel puts the records in the order of the particles (dev_unperm), and what comes back is what the CPU reads, 24 bytes for each particle instead of 64, which the CPU
// stores in order instead of one place for each record in a random order.  The rest of the records is what only the pair sums of the CPU read (omega, 0mega, psi, wn and the places
// of the lists: nothing else on the CPU reads them, no dump writes them): the arrays of the CPU are not written with it, and fetch_records makes them as they were if the CPU needs
// them (it needs them where it needs the lists: getlists, and the forces when they are not made from what the device holds).  The values the arrays get are the same as the ones drain gives.
struct LazyRec
{
  bool pending = false;
  Host H;
  int nown = 0, nlow = 0, ch = 0;
  std::vector<long long> base;   // where the lists of each chunk go in list()
};
LazyRec g_lazy;

// The results straight to the arrays of the CPU (one device).  The arrays are registered with the driver (pin_all), and the device writes in them what the threads of the CPU would copy there
// from a buffer: the smoothing lengths, densities and numbers of neighbours (gpu_sph_rhoh_), the pressures and temperatures (EosState) and, from the forces, div v, du/dt, uijmax, the gravity and
// the accelerations as uvdots adds them, which the integration on the device makes for itself (k_int_acc).  The numbers are the same.  The threads are left the work that the device waits for,
// the tree of the gravity: with 8 of them and 100000 particles the copies and the sums took 1.3 ms of a step of 7.4 on an L40S.
// A copy is queued when nobody on the CPU reads any more what the array holds: that of the smoothing lengths not with the call made in advance (IntState) but when the CPU arrives at it, that of the
// pressures in the forces.
// The gravity of a visit that had to be done again (gpu_tree_wait_) is not the one the device used: the CPU then makes the accelerations from the sums of the pairs (gpu_sph_direct_undo_), which
// stay on the device until then (FDev::acc2).
// SPHGPU_NODIRECT=1 turns it off (the same bits), and so does SPHGPU_INTCHECK, which compares what the device made with what the CPU makes.
struct Direct
{
  bool known = false, asked = false;    // gpu_sph_direct_arrays_ has given the arrays / whether they can be used has been looked at
  bool on = false;
  size_t nmax = 0;                      // their length
  double *vdot[3] = {0, 0, 0}, *g[4] = {0, 0, 0, 0}, *udot = 0, *uij = 0, *divv = 0, *por2 = 0, *temp = 0;      // the accelerations, gx gy gz grpot, du/dt, uijmax, div v, the pressure, the temperature
  bool ask = false;                     // the caller of the forces takes the accelerations made here
  bool now = false;                     // the forces that are running count on it: what only the other way needs has not been queued
  bool got = false;                     // the copies of this step are queued, and the CPU has not waited for the last
  const double *acc = 0;                // the sums of the pairs of this step
  double *gd = 0;                       // the gravity by particle, 4 arrays of gcap
  size_t gcap = 0;
  cudaStream_t st = 0;
  cudaEvent_t evP = 0, evA = 0;         // du/dt, uijmax and div v are made / the accelerations and the gravity
  cudaEvent_t evV = 0, evW = 0, evG = 0;      // on the CPU: the accelerations and what comes before them / the potential / the gravity
  bool leftok = false;                  // left: the particles that the last call of gpu_sph_rhoh_ left to the CPU (from 0, in increasing order)
  std::vector<int> left;
  const int *sflag = 0;                 // the array of the flags of that call, which holds zeros but for them, and its length
  int sfn = 0;
  bool zeta = false;                    // zeta has been cleared (nothing writes anything else in it)
  long n_step = 0, n_undo = 0;
  // The state at the start of the next step's forces (gpu_sph_state_).  When the device has gone on with the right dt it has made the corrector of this step and the predictor of the next, which
  // the CPU would make again; if nothing reads the particles between the two (no output, no checkpoint: gi_state in gpusph.f90 knows), the CPU makes neither and the arrays of the device come to
  // it.  The accelerations, du/dt, uijmax and the gravity of this step are then not wanted either: held says that their copies wait to know (direct_rest queues them).
  // SPHGPU_NOSTATE=1 turns it off (the same bits)
  double *sv[11] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};      // x y z, vx vy vz u, vxo vyo vzo uo
  bool st_on = false, held = false, st_got = false;      // st_got: the state is on its way, and the CPU has not waited for all of it
  cudaEvent_t evPos = 0, evAll = 0;     // on the CPU: the positions / all of it
  long n_state = 0;
};
Direct g_dir;

// once, when the arrays have been registered: whether the device can write in them
void direct_look(const double *hp, const double *rho, const int *nn)
{
  if (!g_dir.known || g_dir.asked) return;
  g_dir.asked = true;
  if (g_dev.size() != 1 || getenv("SPHGPU_NODIRECT") || getenv("SPHGPU_INTCHECK")) return;
  const double *a[] = {g_dir.vdot[0], g_dir.vdot[1], g_dir.vdot[2], g_dir.g[0], g_dir.g[1], g_dir.g[2], g_dir.g[3], g_dir.udot, g_dir.uij, g_dir.divv, g_dir.por2, g_dir.temp, hp, rho};
  for (size_t k = 0; k < sizeof a / sizeof a[0]; k++)
    if (!is_pinned(a[k], g_dir.nmax * 8)) return;
  if (!is_pinned(nn, g_dir.nmax * 4)) return;
  CK(cudaStreamCreateWithFlags(&g_dir.st, cudaStreamNonBlocking));
  cudaEvent_t *e[] = {&g_dir.evP, &g_dir.evA, &g_dir.evV, &g_dir.evW, &g_dir.evG};
  for (size_t k = 0; k < sizeof e / sizeof e[0]; k++) CK(cudaEventCreateWithFlags(e[k], cudaEventDisableTiming));
  g_dir.on = true;
  if (getenv("SPHGPU_NOSTATE")) return;
  for (int k = 0; k < 11; k++)
    if (!g_dir.sv[k] || !is_pinned(g_dir.sv[k], g_dir.nmax * 8)) return;
  CK(cudaEventCreateWithFlags(&g_dir.evPos, cudaEventDisableTiming));
  CK(cudaEventCreateWithFlags(&g_dir.evAll, cudaEventDisableTiming));
  g_dir.st_on = true;
}

// an error in the copies of what only the device has: the run cannot go on
void direct_stop(const char *what, cudaError_t e)
{
  fprintf(stderr, "StarSmasher (SPH on the GPU): error in the copies of %s to the CPU: %s\n", what, cudaGetErrorString(e));
  fflush(stderr);
  exit(EXIT_FAILURE);
}

// waits for the state of the next step, or for its positions only
void state_here(bool all)
{
  if (!g_dir.st_got) return;
  const cudaError_t e = cudaEventSynchronize(all ? g_dir.evAll : g_dir.evPos);
  if (e != cudaSuccess) direct_stop("the state", e);
  if (!all) return;
  g_dir.st_got = false;
  g_dir.got = false;
  g_dir.now = false;
}

// nothing is on its way to the arrays of the CPU any more
void direct_quiet()
{
  state_here(true);
  if (g_dir.st) cudaStreamSynchronize(g_dir.st);
  g_dir.got = false;
  g_dir.now = false;
  g_dir.held = false;
}

bool fast_drain_enabled()
{
  static const bool e = getenv("SPHGPU_SLOWDRAIN") == NULL;
  return e;
}

void queue_results(Dev &d, int nown, int nlow, int nch)
{
  CK(cudaSetDevice(d.id));
  for (int c = 0; c < nch; c++) CK(cudaStreamWaitEvent(d.st2, d.evS[c], 0));
  CK(cudaMemcpyAsync(d.hcc, d.ccnt, (size_t)(256 + nch) * sizeof(int), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaMemsetAsync(d.fcntd, 0, sizeof(int), d.st2));
  if (g_dir.on)
  {
    // (direct_results takes them from there)
    static_assert(sizeof(HRec) >= 2 * sizeof(double) + sizeof(int), "the room of the three arrays");
    double *hd = (double *)d.hrecd;
    dev_unperm3<<<nblocks(nown, 256), 256, 0, d.st2>>>(nown, nlow, d.out, d.hp, hd, hd + nown, (int *)(hd + 2 * (size_t)nown), d.fcntd, d.flod);
    CK(cudaGetLastError());
  }
  else
  {
    dev_unperm<<<nblocks(nown, 256), 256, 0, d.st2>>>(nown, nlow, d.out, d.hrecd, d.fcntd, d.flod);
    CK(cudaGetLastError());
    CK(cudaMemcpyAsync(d.hrech, d.hrecd, (size_t)nown * sizeof(HRec), cudaMemcpyDeviceToHost, d.st2));
  }
  CK(cudaMemcpyAsync(d.fcnth, d.fcntd, sizeof(int), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaMemcpyAsync(d.floh, d.flod, (size_t)FLCAP * sizeof(int2), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaEventRecord(d.evC[0], d.st2));
}

// with Direct: the smoothing lengths, densities and numbers of neighbours that queue_results made, into the arrays of the CPU
void direct_results(Dev &d, int nown, int nlow, const Host &H)
{
  CK(cudaSetDevice(d.id));
  const double *hd = (const double *)d.hrecd;
  CK(cudaMemcpyAsync(H.hp + nlow, hd, (size_t)nown * sizeof(double), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaMemcpyAsync(H.rho + nlow, hd + nown, (size_t)nown * sizeof(double), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaMemcpyAsync(H.nn + nlow, (const int *)(hd + 2 * (size_t)nown), (size_t)nown * sizeof(int), cudaMemcpyDeviceToHost, d.st2));
  CK(cudaEventRecord(d.evC[0], d.st2));
}

// with Direct: the flags of the particles left to the CPU (their numbers, from 0, are in g_dir.left); returns how many there are
long direct_flags(Dev &d, int nown, int nlow, const Host &H)
{
  if (g_dir.sflag == H.sflag && g_dir.sfn == nown && g_dir.leftok)
    for (size_t j = 0; j < g_dir.left.size(); j++) H.sflag[g_dir.left[j] - nlow] = 0;
  else
  {
#pragma omp parallel for schedule(static)
    for (int q = 0; q < nown; q++) H.sflag[q] = 0;
  }
  if (!g_dir.zeta)
  {
    for (size_t i = 0; i < g_dir.nmax; i++) H.zeta[i] = 0.0;
    g_dir.zeta = true;
  }
  g_dir.left.clear();
  const int fc = d.fcnth[0];
  if (fc <= FLCAP)
    for (int j = 0; j < fc; j++) g_dir.left.push_back(d.floh[j].y);
  else
  {
    CK(cudaMemcpy(d.hout, d.out, (size_t)nown * sizeof(SphOut), cudaMemcpyDeviceToHost));
    for (int o = 0; o < nown; o++)
      if (d.hout[o].flag) g_dir.left.push_back(d.hout[o].idx);
  }
  std::sort(g_dir.left.begin(), g_dir.left.end());
  for (size_t j = 0; j < g_dir.left.size(); j++) H.sflag[g_dir.left[j] - nlow] = 1;
  g_dir.sflag = H.sflag;
  g_dir.sfn = nown;
  g_dir.leftok = true;
  return (long)g_dir.left.size();
}

// the same as drain for one device with the results queued by queue_results
void drain_fast(Dev &d, int nown, int nlow, int ch, int nch, const Host &H, int *ltot, int *ierr, long *nflagged, std::vector<std::vector<int> > *flagrec, bool ahead)
{
  CK(cudaSetDevice(d.id));
  CK(cudaEventSynchronize(d.evC[0]));
  std::vector<std::vector<long long> > base(1, std::vector<long long>(nch + 1, 0)), tots(1, std::vector<long long>(nch + 1, 0));
  long long hb = 0;
  bool full = false;
  for (int c = 0; c < nch; c++)
  {
    const long long tot = std::min(d.hcc[c], list_room(std::min(ch, nown - c * ch)));
    base[0][c] = hb;
    if ((size_t)(hb + tot) > H.listcap) full = true;
    tots[0][c] = tot;
    hb += tot;
  }
  CK(cudaStreamSynchronize(d.st2));
  if (!ahead) CK(cudaStreamSynchronize(d.st));      // (ahead: the forces are queued on it, see FAhead)
  for (int q = 0; q < 4; q++) CK(cudaStreamSynchronize(d.sc[q]));
  g_ls.valid = false;
  g_lazy.pending = false;
  if (full) { *ierr = 2; return; }
  g_ls.valid = true; g_ls.ch = ch; g_ls.base = base; g_ls.tot = tots;
  long nfl = 0;
  if (g_dir.on) nfl = direct_flags(d, nown, nlow, H);      // (the rest is there)
  else
  {
    const HRec *r = d.hrech;
#pragma omp parallel for schedule(static) reduction(+ : nfl)
    for (int q = 0; q < nown; q++)
    {
      const HRec s = r[q];
      H.sflag[q] = s.flag;
      nfl += s.flag;
      if (s.flag) continue;
      const int i = nlow + q;
      H.hp[i] = s.hp;
      H.rho[i] = s.rho;
      H.zeta[i] = 0.0;
      H.nn[i] = s.nn;
    }
  }
  // the records left to the CPU: where they are in the order of the curve, and the particle of each (the forces read it from the pinned copy of the records)
  const int fc = d.fcnth[0];
  if (fc != nfl) throw SphError(3, "the number of particles left to the CPU is not what the results say");
  if (fc <= FLCAP)
  {
    for (int j = 0; j < fc; j++)
    {
      if (flagrec) (*flagrec)[0].push_back(d.floh[j].x);
      d.hout[d.floh[j].x].idx = d.floh[j].y;
    }
  }
  else
  {
    CK(cudaMemcpy(d.hout, d.out, (size_t)nown * sizeof(SphOut), cudaMemcpyDeviceToHost));
    for (int o = 0; o < nown; o++)
      if (d.hout[o].flag && flagrec) (*flagrec)[0].push_back(o);
  }
  *ltot = (int)hb;
  if (nflagged) *nflagged = nfl;
  g_nleft += nfl;
  for (int c = 0; c < nch; c++) g_nmany += d.hcc[256 + c];
  g_lazy.pending = true; g_lazy.H = H; g_lazy.nown = nown; g_lazy.nlow = nlow; g_lazy.ch = ch; g_lazy.base = base[0];
}

// The rest of the records of the last call, to the arrays of the CPU, as drain gives them (the particles left to the CPU are not touched).
void fetch_records()
{
  if (!g_lazy.pending) return;
  g_lazy.pending = false;
  Dev &d = g_dev[0];
  CK(cudaSetDevice(d.id));
  const int nown = g_lazy.nown, ch = g_lazy.ch;
  const Host &H = g_lazy.H;
  CK(cudaMemcpy(d.hout, d.out, (size_t)nown * sizeof(SphOut), cudaMemcpyDeviceToHost));
#pragma omp parallel for schedule(static)
  for (int o = 0; o < nown; o++)
  {
    const SphOut s = d.hout[o];
    if (s.flag || s.wn == PATCHED) continue;      // (solved by the CPU, which has its results already: with the flag of the solve, or as k_patch left it)
    const int i = s.idx;
    H.omega[i] = s.omega;
    H.om0[i] = s.om0;
    H.psi[i] = s.psi;
    if (H.u[i] != 0.0) H.wn[i] = s.wn;
    H.first[i] = (int)(g_lazy.base[o / ch] + s.first);
  }
}


// ====================================================================================================================== the forces
// Bit 2 of ngpusph: the pair sums of uvdots (balAV3.f: getderivs, uvchunk and uvpairs) on the GPU, for nav=0..3 (the Riemann solver of
// nav=4 stays on the CPU), without periodic boxes and with dynhco=0.  Every term is formed here with the operations, in the order and
// with the tables of the CPU code (one multiplication or addition at a time, --fmad=false), so that each term of a pair is the number the
// CPU computes; the one difference is the root of the viscosity term, r2**0.5d0, which gfortran compiles as a call to pow and which is
// the correctly rounded sqrt here (it differs from pow's result in the last bit now and then).
//
// How the sums are made.  The CPU makes the term of the pair (i,j) for each j in the list of i and adds it to i (the "gather" part, in
// the order of the list) and to j (the "scatter" part, in a buffer of the chunk of pb_chunk=512 consecutive particles i, the buffers being
// added to j one chunk after the other: pairbuf.f90).  Here the same terms are made once, by one thread for each particle i (k_fpair:
// div v and curl v, then the pair loop, which keeps the terms of the pairs, csij and csijgc, in a place of its own for each entry of the
// lists).  The entries are then sorted by the particle they act on (a stable radix sort by j of the entries listed by i: for each j its
// entries come out in the order of i) and one thread for each j (k_fscat) adds them in that order, chunk by chunk, to what the gather
// part gave, exactly as the CPU does.  There is no atomic operation on floating-point numbers and the order of every sum is fixed by the
// index of the particles, whatever the order in which the threads run: the same bits in every run, with any number of devices (a device
// takes whole chunks).  With the viscosity off, or where no term goes through the root of the viscosity, the sums are the bits of the CPU.
//
// The results come back to the host while the sums are still being made, on a stream of their own: the results of the targets (FOut) and the count of the large terms as
// soon as the pair terms are done, and the six sums of the particles in slices of the particles, each slice when the scatter kernel of that slice is done (the
// sum of a particle is made by one thread, so a slice is final when its kernel is): only the copy of the last slice is left to wait for, which takes a few per cent of
// the time of the copy of all of them (0.6 ms on an L40S at the collision of two stars, 0.1 ms after).  It changes no number.
constexpr int PBCHUNK = 512;   // pb_chunk of pairbuf.f90
constexpr int FSLICES = 16;    // room for the slices of the sums on the neighbours: 1 + log2(1 + n / 100000) of them, at most 15 for any n that an int holds
#ifndef SPH_FTHR
#define SPH_FTHR 128
#endif
#ifndef SPH_FMINB
#define SPH_FMINB 1
#endif
constexpr int FTHR = SPH_FTHR;   // threads of a block of the kernels of the forces (-DSPH_FTHR, -DSPH_FMINB: tests of the launch)
constexpr int SB = 4;            // entries that a thread of k_fscat reads together

struct FPar
{
  double alpha1, beta1, hfloor, gam, ctab, c4;
  int nav3;          // nav=3 (else the other viscosities of uvchunk)
  int nintvar2;      // nintvar=2
  int relaxnoheat;   // nrelax=1 and t<treloff: no heating by the viscosity
  int udotother;     // nrelax=0 or t>=treloff
  int ngr;           // the gravity correction is on
  int blocks;        // block steps: only the active particles take part
  double sk, sc, sf; // the numbers of steepfac (balAV3.f): sf=0 if cnsteep=0
};

// cnsteep: what uijmax of a particle is multiplied by where its density changes steeply with its place (steepfac of balAV3.f, the same bits)
__device__ __forceinline__ double steep2(const FPar &P, double h, double om, double rho)
{
  if (!(P.sf > 0.0) || !(rho > 0.0)) return 1.0;
  const double s = 3.0 + h * om / rho;
  return s > 3.0 ? fmax(1.0, (P.sk + s) * (P.sk + s) * (P.sc - 0.5 / s) * P.sf) : 1.0;
}

struct FOut
{
  double udot, uij, divv;
  int p;      // the particle (from 0); -1: no particle at this place of the work (the device does not take it)
  int pad;
};

// what the pair loop of a particle of the work needs: its smoothing length and sums, where its list starts in the list of the device and
// how long it is (valid=0: this device does not do this place of the work)
struct TPar
{
  double hp, rho, om, om0, psi;
  int p, nn, off, valid;
};

struct FView
{
  int n, nts, t0;                  // particles; targets of this device and the first one of them (in the arrays of all targets)
  const D4 *pos;                   // x y z mass
  const D4 *vel;                   // vx vy vz u
  const double *por2;
  const TPar *tpar;                // for each place of the work of this device (or, with inv, nothing)
  const int *inv;                  // with the records of the smoothing-length kernel: the record of each place of the work (-1: not done by this device)
  const SphOut *sout;              // those records
  int sch;                         // and the places of a chunk of its lists
  const int *list;
  const int *act;
  const int *tp, *tiw;             // the particle (from 1) and its place in the work of the rank (from 1), for all targets
  int contig, p0;                  // contig=1: the target t (from 0) is the particle p0+t (from 1), and its place in the work is t+1 (tp and tiw hold the same)
  const int *eoff;                 // where the entries of the targets of this device start (nts+1 of them)
  const double2 *dw, *dg;          // the tables of the kernel: each entry with the next one less it
  const float *dwf, *dgf;          // the same tables in single precision (ngpusphprec=1)
  int prec;                        // 1: the terms of the pairs in single precision
  FPar P;
  double2 *c;                      // csij and csijgc of every entry: at e (the entries of the places in order), or with cil at wbase[place / 32] + 32 * (place in the list) + place % 32
  int *key, *et, *val;             // for every entry: the particle it acts on (n: none), its target, its number (see vpack)
  const int *skey, *sval;          // the same sorted by key
  int nent;
  int cil;                         // 1: c is laid out by warps (see c): the 32 threads of a warp write 32 neighbouring numbers at a time
  const int *wbase;                // for every warp of 32 places of the work: where its part of c starts (the sum of 32 times the longest list of the warps before it)
  int wkeys;                       // 1: the pair kernels write the key, the target and the number of each entry (0: k_fkeys has written them)
  int vpack, kshift;               // vpack=1: the number of an entry is (its target << kshift) | its place in the list (and there is no et), else the number of the entry
  int q0, q1;                      // k_fscat: the particles q0..q1-1 of this launch
  double *acc;                     // 6 arrays of n: the gather sums, then the sums with the scatter parts
  FOut *out;
  int *nlarge;                     // [0]: the terms with a large viscosity; [1]: the longest list; [2]: 1 if some particle is not gas; [3]: the places in longq; [4]: those that k_fpair_long has taken
  int *longq;                      // the places whose lists have more than CAP entries: k_fpair leaves them to k_fpair_long (0: it does not)
  int ahead;                       // 1: the kernels were queued before the smoothing lengths were solved (see FAhead): the lists must fit in the room there is, and some places are left for later
  int nw;                          // (ahead) the warps of places
  int res;                         // (ahead) the entries set aside for a particle that the CPU solves
  long long ecap, ccap;            // (ahead) the room of the arrays of the entries, and of c
};

// (ahead) The entries set aside for a particle that the CPU solves (FView::res): at least FLRES, and more than the longest list of the step before (see ahead_usable), so a place with this many is one of
// those.  If a list of the device turns out to be as long, nothing that was queued is used.
constexpr int FLRES = CAP < 255 ? 255 : CAP < 511 ? 511 : 1023;      // (one less than a power of two: the bits of a place in a list are what this takes)
constexpr long long PORLATER = 0x7ff80a11ead00001LL;     // (ahead) in por2: the CPU makes the pressure of this particle (the bits of a NaN that no operation gives)
static_assert(FLRES > CAP, "the entries set aside for a particle that the CPU solves");
constexpr int NFLARGE = 5;
constexpr int FLBLK = 256;                               // the blocks of k_fpair_long
// (ahead) false if the lists did not fit: the host finds the same and makes the forces again from the start
__device__ __forceinline__ bool ahead_fits(const FView &V)
{
  return V.nlarge[1] < V.res && V.eoff[V.nts] <= V.ecap && (!V.cil || (V.wbase[V.nw] >= 0 && V.wbase[V.nw] <= V.ccap));
}
// (ahead) true if the place tl is left for k_fpair_some: its particle is solved by the CPU, or the CPU has to make its pressure
__device__ __forceinline__ bool ahead_later(const FView &V, int tl, double por2)
{
  return V.eoff[tl + 1] - V.eoff[tl] == V.res || __double_as_longlong(por2) == PORLATER;
}

// the data of place tl of the work of this device: false if the device does not do it
__device__ __forceinline__ bool load_place(const FView &V, int tl, TPar &q)
{
  if (!V.inv)
  {
    q = V.tpar[tl];
    return q.valid != 0;
  }
  const int o = V.inv[tl];
  if (o < 0) return false;
  const SphOut s = V.sout[o];
  q.hp = s.hp; q.rho = s.rho; q.om = s.omega; q.om0 = s.om0; q.psi = s.psi;
  q.p = s.idx; q.nn = s.nn; q.off = (o / V.sch) * V.sch * CAP + s.first; q.valid = 1;
  return true;
}

// the term of the pairs of the particle p at place tl of the work: div v and curl v of p, then csij and csijgc of each entry of its list
__device__ __forceinline__ void pair_terms(const FView &V, int tl)
{
  const int t = V.t0 + tl;
  TPar tq;
  if (!load_place(V, tl, tq))
  {
    FOut o;
    o.udot = 0.0; o.uij = 0.0; o.divv = 0.0; o.p = -1; o.pad = 0;
    V.out[tl] = o;
    return;
  }
  const int p = tq.p;
  const FPar &P = V.P;
  const int nn = tq.nn, fo = tq.off;
  const int e0 = V.eoff[tl];
  const int cb = V.cil ? V.wbase[tl >> 5] + (tl & 31) : e0, cs = V.cil ? 32 : 1;      // where the terms of this thread go in c, and the distance between two of them
  const D4 pp = V.pos[p], pv = V.vel[p];
  const double hpi = tq.hp, rhoi = tq.rho, por2i = V.por2[p], omi = tq.om, om0i = tq.om0, psii = tq.psi;
  const bool actp = P.blocks ? (V.act[p] != 0) : true;
  const double h2 = hpi * hpi;
  const double h5 = hpi * (h2 * h2);
  // getderivs.f
  double cx = 0.0, cy = 0.0, cz = 0.0, dvv = 0.0;
  if (rhoi > 0.0)
  {
    const double ctoh2 = P.ctab / h2;
    for (int k = 0; k < nn; k++)
    {
      const int j = V.list[fo + k] - 1;
      const D4 vj = V.vel[j];
      if (dnonzero(vj.w))
      {
        const D4 pj = V.pos[j];
        const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
        const double r2 = (dx * dx + dy * dy) + dz * dz;
        double xq = ctoh2 * r2;
        xq = dlt(xq, P.c4) ? xq : P.c4;
        double fq;
        const int it = tab_place(xq, fq);
        const double2 w = V.dw[it];
        const double dwi = w.x + fq * w.y;
        const double dvx = pv.x - vj.x, dvy = pv.y - vj.y, dvz = pv.z - vj.z;
        const double cxi = dz * dvy - dy * dvz;
        const double cyi = dx * dvz - dz * dvx;
        const double czi = dy * dvx - dx * dvy;
        cx = cx + (pj.w * dwi) * cxi;
        cy = cy + (pj.w * dwi) * cyi;
        cz = cz + (pj.w * dwi) * czi;
        const double divin = (dx * dvx + dy * dvy) + dz * dvz;
        const double tij = dwi * divin;
        dvv = dvv - pj.w * tij;
      }
    }
    const double den = rhoi * h5;
    cx = cx / den;
    cy = cy / den;
    cz = cz / den;
    dvv = dvv / den;
  }
  const double abscurl = sqrt((cx * cx + cy * cy) + cz * cz);
  const double ci2 = (P.gam * por2i) * rhoi;
  const double ci = sqrt(ci2);
  // uvchunk
  const double hpt = hpi - P.hfloor;
  const double h2t = hpt * hpt, h2t4 = 4.0 * h2t;
  const double invh = 1.0 / hpi, invh2 = 1.0 / h2, invh2t = 1.0 / h2t, invh5 = 1.0 / h5;
  const bool gasp = pv.w != 0.0;
  // the factor of the viscosity that depends on the particle only: the expression of uvchunk, made once here and not for each entry that has divin < 0 (the same operations on the
  // same numbers, so the same bits)
  const double fi = fabs(dvv) / ((fabs(dvv) + abscurl) + (0.00001 * ci) * invh);
  const double hpor2 = 0.5 * por2i, hpsi = 0.5 * psii;      // (a product by 0.5 is exact, so it can be made here once and not for each entry)
  double gx = 0.0, gy = 0.0, gz = 0.0, ggx = 0.0, ggy = 0.0, ggz = 0.0, ud = 0.0, um = 0.0, pmax = 0.0;
  bool some = false;
  for (int k = 0; k < nn; k++)
  {
    const int j = V.list[fo + k] - 1;
    const D4 vj = V.vel[j];
    int keyv = j;
    double csij = 0.0, csijgc = 0.0;
    bool term = gasp && dnonzero(vj.w);
    if (P.blocks)
    {
      const bool actj = V.act[j] != 0;
      if (!(actp || actj)) term = false;   // not a term of this substep (the CPU skips it)
      if (!actj) keyv = V.n;               // the particle it acts on does not keep what it gets
    }
    if (term)
    {
      const D4 pj = V.pos[j];
      const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
      const double dvx = pv.x - vj.x, dvy = pv.y - vj.y, dvz = pv.z - vj.z;
      const double r2 = (dx * dx + dy * dy) + dz * dz;
      const double q4 = r2 * invh2;
      const double xq = P.ctab * (dlt(q4, 4.0) ? q4 : 4.0);
      double fq;
      const int it = tab_place(xq, fq);
      double diwkin = 0.0;
      if (dlt(r2, h2t4))
      {
        const double xqt = (P.ctab * r2) * invh2t;
        double fqt;
        const int itt = tab_place(xqt, fqt);
        const double2 g = V.dg[itt];
        diwkin = (g.x + fqt * g.y) * invh2t;
      }
      const double2 w = V.dw[it];
      const double dwijin = (w.x + fq * w.y) * invh5;
      const double divin = (dx * dvx + dy * dvy) + dz * dvz;
      double hpij = 0.0;      // (half of pijin of uvchunk)
      if (dnegative(divin))
      {
        double udbij = 0.0;
        if (dnonzero(r2))
        {
          if (P.nav3) udbij = divin / (ci * sqrt(r2)) * fi;
          else udbij = (hpi * divin) / (ci * r2) * fi;
        }
        if (dlt(1.0e8, fabs(udbij))) atomicAdd(V.nlarge, 1);
        hpij = (hpor2 * (P.alpha1 + P.beta1 * udbij)) * udbij;
      }
      const double invbonnet = 1.0 / (om0i * pj.w);
      csij = por2i * (-(omi * invbonnet * diwkin) + dwijin);
      csijgc = hpij * dwijin;
      const double csiju = P.relaxnoheat ? csij : csij + csijgc;
      if (P.nintvar2) ud = ud + (pj.w * csiju) * divin;
      else if (P.udotother) ud = ud + ((pj.w * (2.0 * hpij)) * dwijin) * divin;
      if (actp)
      {
        // (the largest (por2i + hpij) * rhoi of the pairs is the one of the largest hpij: a sum and a product that are rounded keep the order)
        if (!some || dorder(hpij) > dorder(pmax)) pmax = hpij;
        some = true;
      }
      if (P.ngr) csijgc = csijgc - (diwkin * hpsi) * invbonnet;
      const double sx = csij * dx, sy = csij * dy, sz = csij * dz;
      const double sgx = csijgc * dx, sgy = csijgc * dy, sgz = csijgc * dz;
      gx = gx - pj.w * sx;
      gy = gy - pj.w * sy;
      gz = gz - pj.w * sz;
      ggx = ggx - pj.w * sgx;
      ggy = ggy - pj.w * sgy;
      ggz = ggz - pj.w * sgz;
    }
    else
    {
      // no term (a point particle, or a pair that the substep leaves out): the entry does not go to the sums on the neighbours
      keyv = V.n;
    }
    V.c[cb + k * cs] = make_double2(csij, csijgc);
    if (V.wkeys)
    {
      V.key[e0 + k] = keyv;
      if (V.vpack) V.val[e0 + k] = (t << V.kshift) | k;
      else
      {
        V.et[e0 + k] = t;
        V.val[e0 + k] = e0 + k;
      }
    }
  }
  if (some)
  {
    const double uv = (por2i + pmax) * rhoi;
    um = um > uv ? um : uv;
    um = um * steep2(P, tq.hp, tq.om, tq.rho);
  }
  const size_t n = (size_t)V.n;
  V.acc[0 * n + p] = gx;
  V.acc[1 * n + p] = gy;
  V.acc[2 * n + p] = gz;
  V.acc[3 * n + p] = ggx;
  V.acc[4 * n + p] = ggy;
  V.acc[5 * n + p] = ggz;
  FOut o;
  o.udot = ud; o.uij = um; o.divv = dvv; o.p = p; o.pad = 0;
  V.out[tl] = o;
}

__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fpair(FView V)
{
  const int tl = blockIdx.x * FTHR + threadIdx.x;
  if (tl >= V.nts) return;
  if (V.ahead && (!ahead_fits(V) || ahead_later(V, tl, V.por2[tl]))) return;
  if (V.longq && V.eoff[tl + 1] - V.eoff[tl] > CAP) return;      // (k_fpair_long)
  pair_terms(V, tl);
}

// The same made by the 32 threads of a block together, for the places that one thread takes too long for (a list of some hundreds of entries): thread l makes the terms of the entries l, l+32, ... and,
// after each round, thread a adds the terms of the a-th sum in the order of the list.  The operations are those of pair_terms, in the same order for each sum: the same bits.
// (por2v: where the pressure of the particle is, 0 for por2)
struct PairSh
{
  double t[32][8];      // the terms of the sums of the round, for each of its entries
  double s[8];
  int on[32];
};
__device__ void pair_terms_block(const FView &V, PairSh &S, int l, int tl, const double *por2v)
{
  const int t = V.t0 + tl;
  TPar tq;
  if (!load_place(V, tl, tq))
  {
    if (l == 0)
    {
      FOut o;
      o.udot = 0.0; o.uij = 0.0; o.divv = 0.0; o.p = -1; o.pad = 0;
      V.out[tl] = o;
    }
    return;
  }
  const int p = tq.p;
  const FPar &P = V.P;
  const int nn = tq.nn, fo = tq.off;
  const int e0 = V.eoff[tl];
  const int cb = V.cil ? V.wbase[tl >> 5] + (tl & 31) : e0, cs = V.cil ? 32 : 1;
  const D4 pp = V.pos[p], pv = V.vel[p];
  const double hpi = tq.hp, rhoi = tq.rho, por2i = por2v ? *por2v : V.por2[p], omi = tq.om, om0i = tq.om0, psii = tq.psi;
  const bool actp = P.blocks ? (V.act[p] != 0) : true;
  const double h2 = hpi * hpi;
  const double h5 = hpi * (h2 * h2);
  // getderivs.f
  double su = 0.0;
  if (rhoi > 0.0)
  {
    const double ctoh2 = P.ctab / h2;
    for (int k0 = 0; k0 < nn; k0 += 32)
    {
      __syncthreads();
      S.on[l] = 0;
      if (k0 + l < nn)
      {
        const int j = V.list[fo + k0 + l] - 1;
        const D4 vj = V.vel[j];
        if (dnonzero(vj.w))
        {
          const D4 pj = V.pos[j];
          const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
          const double r2 = (dx * dx + dy * dy) + dz * dz;
          double xq = ctoh2 * r2;
          xq = dlt(xq, P.c4) ? xq : P.c4;
          double fq;
          const int it = tab_place(xq, fq);
          const double2 w = V.dw[it];
          const double dwi = w.x + fq * w.y;
          const double dvx = pv.x - vj.x, dvy = pv.y - vj.y, dvz = pv.z - vj.z;
          const double cxi = dz * dvy - dy * dvz;
          const double cyi = dx * dvz - dz * dvx;
          const double czi = dy * dvx - dx * dvy;
          const double divin = (dx * dvx + dy * dvy) + dz * dvz;
          const double tij = dwi * divin;
          S.t[l][0] = (pj.w * dwi) * cxi;
          S.t[l][1] = (pj.w * dwi) * cyi;
          S.t[l][2] = (pj.w * dwi) * czi;
          S.t[l][3] = -(pj.w * tij);
          S.on[l] = 1;
        }
      }
      __syncthreads();
      if (l < 4) for (int q = 0; q < 32; q++) if (S.on[q]) su = su + S.t[q][l];
    }
    if (l < 4) su = su / (rhoi * h5);
  }
  const double cx = __shfl_sync(0xffffffffu, su, 0), cy = __shfl_sync(0xffffffffu, su, 1), cz = __shfl_sync(0xffffffffu, su, 2), dvv = __shfl_sync(0xffffffffu, su, 3);
  const double abscurl = sqrt((cx * cx + cy * cy) + cz * cz);
  const double ci2 = (P.gam * por2i) * rhoi;
  const double ci = sqrt(ci2);
  // uvchunk
  const double hpt = hpi - P.hfloor;
  const double h2t = hpt * hpt, h2t4 = 4.0 * h2t;
  const double invh = 1.0 / hpi, invh2 = 1.0 / h2, invh2t = 1.0 / h2t, invh5 = 1.0 / h5;
  const bool gasp = pv.w != 0.0;
  const double fi = fabs(dvv) / ((fabs(dvv) + abscurl) + (0.00001 * ci) * invh);
  double pmax = 0.0;        // (of the entries of this thread)
  bool some = false;
  su = 0.0;
  for (int k0 = 0; k0 < nn; k0 += 32)
  {
    const int k = k0 + l;
    __syncthreads();
    S.on[l] = 0;
    if (k < nn)
    {
      const int j = V.list[fo + k] - 1;
      const D4 vj = V.vel[j];
      int keyv = j;
      double csij = 0.0, csijgc = 0.0;
      bool term = gasp && dnonzero(vj.w);
      if (P.blocks)
      {
        const bool actj = V.act[j] != 0;
        if (!(actp || actj)) term = false;
        if (!actj) keyv = V.n;
      }
      if (term)
      {
        const D4 pj = V.pos[j];
        const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
        const double dvx = pv.x - vj.x, dvy = pv.y - vj.y, dvz = pv.z - vj.z;
        const double r2 = (dx * dx + dy * dy) + dz * dz;
        const double q4 = r2 * invh2;
        const double xq = P.ctab * (dlt(q4, 4.0) ? q4 : 4.0);
        double fq;
        const int it = tab_place(xq, fq);
        double diwkin = 0.0;
        if (dlt(r2, h2t4))
        {
          const double xqt = (P.ctab * r2) * invh2t;
          double fqt;
          const int itt = tab_place(xqt, fqt);
          const double2 g = V.dg[itt];
          diwkin = (g.x + fqt * g.y) * invh2t;
        }
        const double2 w = V.dw[it];
        const double dwijin = (w.x + fq * w.y) * invh5;
        const double divin = (dx * dvx + dy * dvy) + dz * dvz;
        double pijin = 0.0;
        if (dnegative(divin))
        {
          double udbij = 0.0;
          if (dnonzero(r2))
          {
            if (P.nav3) udbij = divin / (ci * sqrt(r2)) * fi;
            else udbij = (hpi * divin) / (ci * r2) * fi;
          }
          if (dlt(1.0e8, fabs(udbij))) atomicAdd(V.nlarge, 1);
          pijin = (por2i * (P.alpha1 + P.beta1 * udbij)) * udbij;
        }
        const double invbonnet = 1.0 / (om0i * pj.w);
        csij = por2i * (-(omi * invbonnet * diwkin) + dwijin);
        csijgc = (0.5 * pijin) * dwijin;
        const double csiju = P.relaxnoheat ? csij : csij + csijgc;
        // (without a term of du/dt a zero is added, which changes nothing: the sum starts from +0)
        S.t[l][6] = P.nintvar2 ? (pj.w * csiju) * divin : P.udotother ? ((pj.w * pijin) * dwijin) * divin : 0.0;
        if (actp)
        {
          if (!some || dorder(pijin) > dorder(pmax)) pmax = pijin;
          some = true;
        }
        if (P.ngr) csijgc = csijgc - ((0.5 * diwkin) * psii) * invbonnet;
        S.t[l][0] = -(pj.w * (csij * dx));
        S.t[l][1] = -(pj.w * (csij * dy));
        S.t[l][2] = -(pj.w * (csij * dz));
        S.t[l][3] = -(pj.w * (csijgc * dx));
        S.t[l][4] = -(pj.w * (csijgc * dy));
        S.t[l][5] = -(pj.w * (csijgc * dz));
        S.on[l] = 1;
      }
      else keyv = V.n;
      V.c[cb + k * cs] = make_double2(csij, csijgc);
      if (V.wkeys)
      {
        V.key[e0 + k] = keyv;
        if (V.vpack) V.val[e0 + k] = (t << V.kshift) | k;
        else
        {
          V.et[e0 + k] = t;
          V.val[e0 + k] = e0 + k;
        }
      }
    }
    __syncthreads();
    if (l < 7) for (int q = 0; q < 32; q++) if (S.on[q]) su = su + S.t[q][l];
  }
  if (l < 6) V.acc[(size_t)l * V.n + p] = su;
  const double ud = __shfl_sync(0xffffffffu, su, 6);
  __syncthreads();
  S.t[l][7] = pmax;
  S.on[l] = some ? 1 : 0;
  __syncthreads();
  if (l == 0)
  {
    for (int q = 1; q < 32; q++)
      if (S.on[q])
      {
        if (!some || dorder(S.t[q][7]) > dorder(pmax)) pmax = S.t[q][7];
        some = true;
      }
    double um = 0.0;
    if (some)
    {
      const double uv = (por2i + 0.5 * pmax) * rhoi;
      um = um > uv ? um : uv;
      um = um * steep2(P, hpi, omi, rhoi);
    }
    FOut o;
    o.udot = ud; o.uij = um; o.divv = dvv; o.p = p; o.pad = 0;
    V.out[tl] = o;
  }
}

// the places with a long list: a block takes one after the other from longq, where k_fcount put them, until there are no more
__global__ void k_fpair_long(FView V)
{
  __shared__ PairSh S;
  if (V.ahead && !ahead_fits(V)) return;
  for (;;)
  {
    int q = threadIdx.x == 0 ? atomicAdd(V.nlarge + 4, 1) : 0;
    q = __shfl_sync(0xffffffffu, q, 0);
    if (q >= V.nlarge[3]) return;
    const int tl = V.longq[q];
    if (V.ahead && ahead_later(V, tl, V.por2[tl])) continue;
    pair_terms_block(V, S, threadIdx.x, tl, 0);
  }
}

// (ahead) the places that k_fpair left, once the CPU has given what they waited for (idx: their particles)
// It runs beside k_fpair, which may not have come to these places yet: so the pressures come from the list of the CPU (val) and not from por2, where k_fpair must go on finding PORLATER.
// A block for each place: the lists of the particles that the CPU solved are long.
__global__ void k_fpair_some(FView V, int m, const int *idx, const double *val)
{
  __shared__ PairSh S;
  const int j = blockIdx.x;
  if (j < m) pair_terms_block(V, S, threadIdx.x, idx[j], val + j);
}

// The same as k_fpair with the terms of the pairs in single precision (ngpusphprec=1): div v and curl v stay in double precision
__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fpair_mix(FView V)
{
  const int tl = blockIdx.x * FTHR + threadIdx.x;
  if (tl >= V.nts) return;
  const int t = V.t0 + tl;
  TPar tq;
  if (!load_place(V, tl, tq))
  {
    FOut o;
    o.udot = 0.0; o.uij = 0.0; o.divv = 0.0; o.p = -1; o.pad = 0;
    V.out[tl] = o;
    return;
  }
  const int p = tq.p;
  const FPar &P = V.P;
  const int nn = tq.nn, fo = tq.off;
  const int e0 = V.eoff[tl];
  const int cb = V.cil ? V.wbase[tl >> 5] + (tl & 31) : e0, cs = V.cil ? 32 : 1;      // where the terms of this thread go in c, and the distance between two of them
  const D4 pp = V.pos[p], pv = V.vel[p];
  const double hpi = tq.hp, rhoi = tq.rho, por2i = V.por2[p], omi = tq.om, om0i = tq.om0, psii = tq.psi;
  const bool actp = P.blocks ? (V.act[p] != 0) : true;
  const double h2 = hpi * hpi;
  const double h5 = hpi * (h2 * h2);
  // getderivs.f
  double cx = 0.0, cy = 0.0, cz = 0.0, dvv = 0.0;
  if (rhoi > 0.0)
  {
    const double ctoh2 = P.ctab / h2;
    for (int k = 0; k < nn; k++)
    {
      const int j = V.list[fo + k] - 1;
      const D4 vj = V.vel[j];
      if (vj.w != 0.0)
      {
        const D4 pj = V.pos[j];
        const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
        const double r2 = (dx * dx + dy * dy) + dz * dz;
        double xq = ctoh2 * r2;
        xq = xq < P.c4 ? xq : P.c4;
        double fq;
        const int it = tab_place(xq, fq);
        const double2 w = V.dw[it];
        const double dwi = w.x + fq * w.y;
        const double dvx = pv.x - vj.x, dvy = pv.y - vj.y, dvz = pv.z - vj.z;
        const double cxi = dz * dvy - dy * dvz;
        const double cyi = dx * dvz - dz * dvx;
        const double czi = dy * dvx - dx * dvy;
        cx = cx + (pj.w * dwi) * cxi;
        cy = cy + (pj.w * dwi) * cyi;
        cz = cz + (pj.w * dwi) * czi;
        const double divin = (dx * dvx + dy * dvy) + dz * dvz;
        const double tij = dwi * divin;
        dvv = dvv - pj.w * tij;
      }
    }
    const double den = rhoi * h5;
    cx = cx / den;
    cy = cy / den;
    cz = cz / den;
    dvv = dvv / den;
  }
  const double abscurl = sqrt((cx * cx + cy * cy) + cz * cz);
  const double ci2 = (P.gam * por2i) * rhoi;
  const double ci = sqrt(ci2);
  // uvchunk with the terms of the pairs in single precision: the differences of positions and velocities are made in double and rounded to float, everything else of the
  // term is float (the tables too), and what is added up (the accelerations, du/dt, the maximum) is double
  const double hpt = hpi - P.hfloor;
  const double h2t = hpt * hpt;
  const double invh = 1.0 / hpi, invh2 = 1.0 / h2, invh2t = 1.0 / h2t, invh5 = 1.0 / h5;
  const float invh2f = (float)invh2, invh5f = (float)invh5, invh2tf = (float)invh2t, invhf = (float)invh, h2t4f = (float)(4.0 * h2t), hpif = (float)hpi;
  const float por2f = (float)por2i, cif = (float)ci, advf = (float)fabs(dvv), abscf = (float)abscurl, omf = (float)omi, om0f = (float)om0i, psif = (float)psii;
  const float a1f = (float)P.alpha1, b1f = (float)P.beta1, rhof = (float)rhoi;
  const bool gasp = pv.w != 0.0;
  const float fi = advf / ((advf + abscf) + (0.00001f * cif) * invhf);      // (made once: see k_fpair)
  double gx = 0.0, gy = 0.0, gz = 0.0, ggx = 0.0, ggy = 0.0, ggz = 0.0, ud = 0.0, um = 0.0;
  for (int k = 0; k < nn; k++)
  {
    const int j = V.list[fo + k] - 1;
    const D4 vj = V.vel[j];
    int keyv = j;
    double csij_d = 0.0, csijgc_d = 0.0;
    bool term = gasp && vj.w != 0.0;
    if (P.blocks)
    {
      const bool actj = V.act[j] != 0;
      if (!(actp || actj)) term = false;
      if (!actj) keyv = V.n;
    }
    if (term)
    {
      const D4 pj = V.pos[j];
      const double dx = pp.x - pj.x, dy = pp.y - pj.y, dz = pp.z - pj.z;
      const float dxf = (float)dx, dyf = (float)dy, dzf = (float)dz;
      const float dvxf = (float)(pv.x - vj.x), dvyf = (float)(pv.y - vj.y), dvzf = (float)(pv.z - vj.z);
      const float amj = (float)pj.w;
      const float r2 = (dxf * dxf + dyf * dyf) + dzf * dzf;
      const float q4 = r2 * invh2f;
      const double xq = P.ctab * (double)(q4 < 4.0f ? q4 : 4.0f);
      const int it = (int)xq;
      const float fq = (float)(xq - (double)it);
      float diwkin = 0.0f;
      if (r2 < h2t4f)
      {
        const double xqt = P.ctab * (double)(r2 * invh2tf);
        const int itt = (int)xqt;
        const float fqt = (float)(xqt - (double)itt);
        diwkin = (V.dgf[itt] + fqt * (V.dgf[itt + 1] - V.dgf[itt])) * invh2tf;
      }
      const float dwijin = (V.dwf[it] + fq * (V.dwf[it + 1] - V.dwf[it])) * invh5f;
      const float divin = (dxf * dvxf + dyf * dvyf) + dzf * dvzf;
      float pijin = 0.0f;
      if (divin < 0.0f)
      {
        float udbij = 0.0f;
        if (r2 > 0.0f)
        {
          if (P.nav3) udbij = divin / (cif * sqrtf(r2)) * fi;
          else udbij = (hpif * divin) / (cif * r2) * fi;
        }
        if (fabsf(udbij) > 1.0e8f) atomicAdd(V.nlarge, 1);
        pijin = (por2f * (a1f + b1f * udbij)) * udbij;
      }
      const float invbonnet = 1.0f / (om0f * amj);
      float csij = por2f * (-(omf * invbonnet * diwkin) + dwijin);
      float csijgc = (0.5f * pijin) * dwijin;
      const float csiju = P.relaxnoheat ? csij : csij + csijgc;
      if (P.nintvar2) ud = ud + (double)((amj * csiju) * divin);
      else if (P.udotother) ud = ud + (double)(((amj * pijin) * dwijin) * divin);
      if (actp)
      {
        const float uv = (por2f + 0.5f * pijin) * rhof;
        um = um > (double)uv ? um : (double)uv;
      }
      if (P.ngr) csijgc = csijgc - ((0.5f * diwkin) * psif) * invbonnet;
      csij_d = (double)csij;
      csijgc_d = (double)csijgc;
      const double sx = csij_d * dx, sy = csij_d * dy, sz = csij_d * dz;
      const double sgx = csijgc_d * dx, sgy = csijgc_d * dy, sgz = csijgc_d * dz;
      gx = gx - pj.w * sx;
      gy = gy - pj.w * sy;
      gz = gz - pj.w * sz;
      ggx = ggx - pj.w * sgx;
      ggy = ggy - pj.w * sgy;
      ggz = ggz - pj.w * sgz;
    }
    else
    {
      keyv = V.n;
    }
    V.c[cb + k * cs] = make_double2(csij_d, csijgc_d);
    if (V.wkeys)
    {
      V.key[e0 + k] = keyv;
      if (V.vpack) V.val[e0 + k] = (t << V.kshift) | k;
      else
      {
        V.et[e0 + k] = t;
        V.val[e0 + k] = e0 + k;
      }
    }
  }
  const size_t n = (size_t)V.n;
  V.acc[0 * n + p] = gx;
  V.acc[1 * n + p] = gy;
  V.acc[2 * n + p] = gz;
  V.acc[3 * n + p] = ggx;
  V.acc[4 * n + p] = ggy;
  V.acc[5 * n + p] = ggz;
  FOut o;
  o.udot = ud; o.uij = um * steep2(P, tq.hp, tq.om, tq.rho); o.divv = dvv; o.p = p; o.pad = 0;
  V.out[tl] = o;
}

// 1 in *flag if some particle has no energy (a particle that is not gas: it has no terms, and its entries have no key)
__global__ void k_fnogas(int n, const D4 *vel, int *flag)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n && vel[i].w == 0.0) *flag = 1;
}

// The key, the target and the number of every entry when every term is made (every particle is gas, and no block steps: the pair kernel then gives each entry the key
// of the particle it names): a warp for each place of the work, the lanes copy its list.
__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fkeys(FView V)
{
  const int w = (blockIdx.x * FTHR + threadIdx.x) >> 5, lane = threadIdx.x & 31;
  if (w >= V.nts || (V.ahead && !ahead_fits(V))) return;
  TPar tq;
  if (!load_place(V, w, tq)) return;
  const int e0 = V.eoff[w], t = V.t0 + w;
  for (int k = lane; k < tq.nn; k += 32)
  {
    V.key[e0 + k] = V.list[tq.off + k] - 1;
    if (V.vpack) V.val[e0 + k] = (t << V.kshift) | k;
    else
    {
      V.et[e0 + k] = t;
      V.val[e0 + k] = e0 + k;
    }
  }
}

// (ahead) the keys of the particles that the CPU solved, when they were made apart: the entries set aside and not used get no key
__global__ void k_fkeys_some(FView V, int m, const int *idx)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= m) return;
  const int tl = idx[j], t = V.t0 + tl;
  TPar tq;
  load_place(V, tl, tq);
  const int e0 = V.eoff[tl], e1 = V.eoff[tl + 1];
  for (int e = e0; e < e1; e++)
  {
    const int k = e - e0;
    V.key[e] = k < tq.nn ? V.list[tq.off + k] - 1 : V.n;
    V.val[e] = (t << V.kshift) | k;
  }
}

// (ahead) the places after the last entry, up to the number ns that the sort queued with the pair kernel takes: no key
__global__ void k_fpad(FView V, int ns)
{
  for (long long e = (long long)V.eoff[V.n] + blockIdx.x * blockDim.x + threadIdx.x; e < ns; e += (long long)gridDim.x * blockDim.x)
  {
    V.key[e] = V.n;
    V.val[e] = 0;
  }
}

// the first entry with key >= q in the sorted keys
__device__ __forceinline__ int lower_key(const int *key, int m, int q)
{
  int lo = 0, hi = m;
  while (lo < hi)
  {
    const int mid = (lo + hi) >> 1;
    if (key[mid] < q) lo = mid + 1; else hi = mid;
  }
  return lo;
}

// the terms that act on each particle q as the scatter part: for each q the entries that name it, in the order of the work (the
// particle i, then the place in its list), added chunk by chunk to the gather sum that is in acc
__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fscat(FView V)
{
  // where the entries of the particles of the block start: those of the first and the one after the last are looked for in all of them, the rest between the two
  __shared__ int first[FTHR + 1];
  const int qb = V.q0 + blockIdx.x * FTHR, q = qb + threadIdx.x;
  if (threadIdx.x == 0) first[0] = lower_key(V.skey, V.nent, qb);
  if (threadIdx.x == 1) first[FTHR] = lower_key(V.skey, V.nent, qb + FTHR);
  __syncthreads();
  if (threadIdx.x > 0) first[threadIdx.x] = first[0] + lower_key(V.skey + first[0], first[FTHR] - first[0], q);
  __syncthreads();
  if (q >= V.q1) return;
  const int lo = first[threadIdx.x], hi = first[threadIdx.x + 1];
  if (lo >= hi) return;
  const size_t n = (size_t)V.n;
  double tot[6];
  for (int a = 0; a < 6; a++) tot[a] = V.acc[a * n + q];
  double b[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  int chunk = -1;
  const D4 pq = V.pos[q];
  for (int s = lo; s < hi; s += SB)
  {
    // what SB entries need is read together (the waits for the memory overlap); then they are added one after the other
    int t[SB], e[SB];
    double2 c[SB];
    D4 pp[SB];
#pragma unroll
    for (int u = 0; u < SB; u++) t[u] = V.sval[min(s + u, hi - 1)];
#pragma unroll
    for (int u = 0; u < SB; u++)
    {
      const int v = t[u];
      if (V.vpack)
      {
        t[u] = v >> V.kshift;
        const int tp = t[u] - V.t0, kk = v & ((1 << V.kshift) - 1);
        e[u] = V.cil ? V.wbase[tp >> 5] + kk * 32 + (tp & 31) : V.eoff[tp] + kk;
      }
      else
      {
        e[u] = v;
        t[u] = V.et[v];
      }
    }
#pragma unroll
    for (int u = 0; u < SB; u++)
    {
      c[u] = V.c[e[u]];
      pp[u] = V.pos[(V.contig ? V.p0 + t[u] : V.tp[t[u]]) - 1];
    }
#pragma unroll
    for (int u = 0; u < SB; u++)
    {
      if (s + u >= hi) break;
      const int ch = (V.contig ? t[u] : V.tiw[t[u]] - 1) / PBCHUNK;
      if (ch != chunk)
      {
        if (chunk >= 0) for (int a = 0; a < 6; a++) tot[a] = tot[a] + b[a];
        for (int a = 0; a < 6; a++) b[a] = 0.0;
        chunk = ch;
      }
      const double dx = pp[u].x - pq.x, dy = pp[u].y - pq.y, dz = pp[u].z - pq.z;
      const double sx = c[u].x * dx, sy = c[u].x * dy, sz = c[u].x * dz;
      const double sgx = c[u].y * dx, sgy = c[u].y * dy, sgz = c[u].y * dz;
      b[0] = b[0] + pp[u].w * sx;
      b[1] = b[1] + pp[u].w * sy;
      b[2] = b[2] + pp[u].w * sz;
      b[3] = b[3] + pp[u].w * sgx;
      b[4] = b[4] + pp[u].w * sgy;
      b[5] = b[5] + pp[u].w * sgz;
    }
  }
  for (int a = 0; a < 6; a++) tot[a] = tot[a] + b[a];
  for (int a = 0; a < 6; a++) V.acc[a * n + q] = tot[a];
}

// The particles a device touches in the forces with the data of the smoothing-length kernel (useb): its own targets (the gather sums are written for them) and the keys of
// the dispersion (the particles that get a scatter term).  Every other element of its sums is the +0.0 of the clearing, so the host adds only these.  The mask is
// written by many threads with the same value; the list of the touched particles comes out in the order of the index.
__global__ void k_tmark_own(int sl, const SphOut *out, int *mask)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= sl) return;
  mask[out[o].idx] = 1;
}

__global__ void k_tmark_keys(int nent, int n, const int *key, int *mask)
{
  const int e = blockIdx.x * blockDim.x + threadIdx.x;
  if (e >= nent) return;
  const int k = key[e];
  if (k < n) mask[k] = 1;
}

// the touched particles in the order of the index (pos: the exclusive sum of the mask), and how many
__global__ void k_tcompact(int n, const int *mask, const int *pos, int *idx, int *cnt)
{
  const int q = blockIdx.x * blockDim.x + threadIdx.x;
  if (q >= n) return;
  if (mask[q]) idx[pos[q]] = q;
  if (q == n - 1) cnt[0] = pos[q] + mask[q];
}

// the sums of the touched particles, packed (six numbers for each, in the order of the list), and the results of the targets in the order of the records
__global__ void k_tgather(int m, int n, const int *idx, const double *acc, double *v)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= m) return;
  const int q = idx[j];
  for (int a = 0; a < 6; a++) v[(size_t)j * 6 + a] = acc[(size_t)a * n + q];
}

__global__ void k_foutc(int sl, int nlow, const SphOut *sout, const FOut *out, FOut *oc)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= sl) return;
  oc[o] = out[sout[o].idx - nlow];
}

// the records of the particles that the CPU solved put into the records of the device (the places of the records in pidx)
__global__ void k_patch(int np, const int *pidx, const SphOut *rec, SphOut *out)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= np) return;
  out[pidx[j]] = rec[j];
}

__global__ void k_fpack(int n, const double *x, const double *y, const double *z, const double *am, const double *vx, const double *vy,
                        const double *vz, const double *u, D4 *pos, D4 *vel)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  pos[i] = make_d4(x[i], y[i], z[i], am[i]);
  vel[i] = make_d4(vx[i], vy[i], vz[i], u[i]);
}

// The particles of the tree of the gravity as its visit reads them (gpu_tree_src_ in grav_tree_gpu.cu), at the places that gind (from 1) gives them: the position from (ox,oy,oz) as two floats, the mass
// and 2h.  The operations are those of gpu_visit_pack and visit_hfill in gravtree.f90, so the bits are too.
__global__ void k_tree_fill(int n, const int *gind, const D4 *pos, const int *inv, const SphOut *out, double ox, double oy, double oz, float4 *pa, float4 *pb)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const int p = gind[i] - 1;
  const D4 q = pos[p];
  const double dx = q.x - ox, dy = q.y - oy, dz = q.z - oz;
  const float hx = (float)dx, hy = (float)dy, hz = (float)dz;
  pa[i] = make_float4(hx, hy, hz, (float)q.w);
  pb[i] = make_float4((float)(dx - (double)hx), (float)(dy - (double)hy), (float)(dz - (double)hz), (float)(2.0 * out[inv[p]].hp));
}

// The same for the tree that the device makes itself (gpu_tree_make_ in grav_tree_gpu.cu), whose order is that of the curve: the positions are from the lower corner of the box of the particles, 2h is
// negative for a point particle, and gind says which particle (from 1) is at each place.  hp: the smoothing lengths in the order of the particles (0: those of the records)
__global__ void k_tree_curve(int n, const int *perm, const D4 *rec, const float4 *frec, const SphOut *out, const double *hp, const double *bb, float4 *pa, float4 *pb, int *gind)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const int p = perm[i];
  const D4 q = rec[i];
  const double dx = q.x - bb[0], dy = q.y - bb[1], dz = q.z - bb[2];
  const float hx = (float)dx, hy = (float)dy, hz = (float)dz, h2 = (float)(2.0 * (hp ? hp[p] : out[i].hp));
  pa[i] = make_float4(hx, hy, hz, (float)q.w);
  pb[i] = make_float4((float)(dx - (double)hx), (float)(dy - (double)hy), (float)(dz - (double)hz), (__float_as_int(frec[i].w) & 1) ? h2 : -h2);
  gind[i] = p + 1;
}

__global__ void k_fcontig(int nt, int p0, int *tp, int *tiw)
{
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= nt) return;
  tp[t] = p0 + t;
  tiw[t] = t + 1;
}

__global__ void k_fcount(FView V, int *cnt, int *maxnn, int *wsz)
{
  const int tl = blockIdx.x * blockDim.x + threadIdx.x;
  int nn = 0, nl = 0;      // the entries of the place; the length of its list (0 if the CPU has still to make it)
  if (tl <= V.nts)
  {
    TPar q;
    nn = (tl < V.nts && load_place(V, tl, q)) ? q.nn : 0;
    nl = nn;
    if (V.ahead && tl < V.nts && V.sout[V.inv[tl]].flag) { nn = V.res; nl = 0; }
    cnt[tl] = nn;
    if (V.longq && nl > CAP) V.longq[atomicAdd(V.nlarge + 3, 1)] = tl;
  }
  // the longest list: the maximum of the warp, then one atomic operation for the warp
  for (int o = 16; o > 0; o >>= 1)
  {
    nn = max(nn, __shfl_down_sync(0xffffffffu, nn, o));
    nl = max(nl, __shfl_down_sync(0xffffffffu, nl, o));
  }
  if ((threadIdx.x & 31) == 0)
  {
    if (wsz) wsz[tl >> 5] = nn * 32;     // (lane 0 has the most entries of the 32 places of the warp)
    if (nl > 0) atomicMax(maxnn, nl);
  }
}

#ifndef SPH_FTPAR_SCATTER
// the inverse of the order of the records: the record of each place of the work
__global__ void k_finv(int sl, int nlow, const SphOut *out, int *inv)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= sl) return;
  inv[out[o].idx - nlow] = o;
}
#endif

// the data of the places of the work from arrays indexed by the particle (the CPU's), for the targets t0.. of the arrays of all targets
__global__ void k_ftpar_u(int nts, int t0, const int *tp, const double *hp, const double *rho, const double *om, const double *om0, const double *psi,
                          const int *nn, const int *first, TPar *tpar)
{
  const int tl = blockIdx.x * blockDim.x + threadIdx.x;
  if (tl >= nts) return;
  const int p = tp[t0 + tl] - 1;
  TPar q;
  q.hp = hp[p]; q.rho = rho[p]; q.om = om[p]; q.om0 = om0[p]; q.psi = psi[p];
  q.p = p; q.nn = nn[p]; q.off = first[p]; q.valid = 1;
  tpar[tl] = q;
}

#ifdef SPH_FTPAR_SCATTER
// the same from what the smoothing-length kernel left on this device (the records of its slice, whose lists are in chunks of ch places of
// CAP entries): the place of the work of a particle is its index minus the first of the rank
__global__ void k_ftpar_r(int sl, int nlow, int ch, const SphOut *out, TPar *tpar)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= sl) return;
  const SphOut s = out[o];
  TPar q;
  q.hp = s.hp; q.rho = s.rho; q.om = s.omega; q.om0 = s.om0; q.psi = s.psi;
  q.p = s.idx; q.nn = s.nn; q.off = (o / ch) * ch * CAP + s.first; q.valid = 1;
  tpar[s.idx - nlow] = q;
}
#endif

// the buffers of one device for the forces (the particles of the call are uploaded whole: the arrays of the CPU are the source)
struct FDev
{
  int ncap = 0, ntcap = 0;
  size_t ecap = 0, lcap = 0, ccap = 0;
  int *wsz = 0, *wbase = 0;            // for every warp of places: 32 times its longest list, and the sum of those before it
  double *x = 0, *y = 0, *z = 0, *vx = 0, *vy = 0, *vz = 0, *am = 0, *u = 0, *hp = 0, *rho = 0, *por2 = 0, *om = 0, *om0 = 0, *psi = 0;
  D4 *pos = 0, *vel = 0;
  int *nn = 0, *first = 0, *act = 0;
  TPar *tpar = 0;
  int *inv = 0;
  int *hE = 0;           // pinned: the entries of the lists of this device
  double *acc = 0;
  double *acc2 = 0;      // with Direct: the forces of the next step, when they are queued in advance, are summed here (the two change places)
  int *tp = 0, *tiw = 0, *eoff = 0, *cnt = 0;
  FOut *out = 0;
  int *list = 0;
  double2 *c = 0;
  int *ka = 0, *kb = 0, *va = 0, *vb = 0, *et = 0;
  double2 *dw = 0, *dg = 0;
  float *dwf = 0, *dgf = 0;
  void *tmp = 0;
  size_t tmpbytes = 0;
  double *hacc = 0;      // pinned: the 6 arrays of n that come back
  size_t haccn = 0;
  FOut *hout = 0;        // pinned
  size_t houtn = 0;
  int *nlarge = 0, *hnlarge = 0;
  int *longq = 0;                                     // see FView
  int *tmask = 0, *tpos = 0, *tidx = 0, *tcnt = 0;   // the particles this device touches (see k_tmark_own): mask, its exclusive sum, the list, how many
  int *hidx = 0, *hcnt = 0;                           // pinned: the list and the count
  int fastdp = -1;                                    // the device makes double precision at a good fraction of single (see the use of k_fkeys): 1 yes, 0 no, -1 not asked yet
  cudaStream_t st3 = 0;                               // the sort, while the pair terms are made
  cudaEvent_t evk = 0, evsort = 0;                    // the keys are written / the sort is done
  cudaStream_t stc = 0;                               // the copies of the results back to the host, while the sort and the scatter run (a stream of its own: st2 is the default stream)
  cudaEvent_t evp = 0, evs[FSLICES] = {};             // the pair terms are done / a slice of the sums is done (see gpu_sph_forces_)
  double *tv = 0;                                     // the sums of the touched particles, six for each (see k_tgather)
  FOut *oc = 0;                                       // the results of the targets in the order of the records
  SphOut *prec = 0;                                   // the records of the particles the CPU solved (see k_patch) and the places of the records
  int *pidx = 0;
  size_t pcap = 0;
};
std::vector<FDev> g_fdev;

void ffree(FDev &f)
{
  double **dd[] = {&f.x, &f.y, &f.z, &f.vx, &f.vy, &f.vz, &f.am, &f.u, &f.hp, &f.rho, &f.por2, &f.om, &f.om0, &f.psi, &f.acc, &f.acc2};
  for (size_t k = 0; k < sizeof dd / sizeof dd[0]; k++) dfree(*dd[k]);
  dfree(f.tpar); dfree(f.inv); if (f.hE) { cudaFreeHost(f.hE); f.hE = 0; }
  dfree(f.pos); dfree(f.vel); dfree(f.nn); dfree(f.first); dfree(f.act); dfree(f.tp); dfree(f.tiw); dfree(f.eoff); dfree(f.cnt); dfree(f.out);
  dfree(f.wsz); dfree(f.wbase);
  dfree(f.list); dfree(f.c); dfree(f.ka); dfree(f.kb); dfree(f.va); dfree(f.vb); dfree(f.et); dfree(f.tmp); dfree(f.nlarge); dfree(f.longq);
  if (f.hacc) { cudaFreeHost(f.hacc); f.hacc = 0; }
  if (f.hout) { cudaFreeHost(f.hout); f.hout = 0; }
  if (f.hnlarge) { cudaFreeHost(f.hnlarge); f.hnlarge = 0; }
  dfree(f.tmask); dfree(f.tpos); dfree(f.tidx); dfree(f.tcnt); dfree(f.tv); dfree(f.oc); dfree(f.prec); dfree(f.pidx); f.pcap = 0;
  if (f.hidx) { cudaFreeHost(f.hidx); f.hidx = 0; }
  if (f.hcnt) { cudaFreeHost(f.hcnt); f.hcnt = 0; }
  f.ncap = f.ntcap = 0; f.ecap = f.lcap = 0; f.tmpbytes = 0; f.haccn = f.houtn = 0;
}

// The arrays of the CPU that the forces send are not registered with the driver (cudaHostRegister makes whole pages of the memory pinned, and the pages
// at the ends of an array are shared with the arrays next to it in the common blocks: a later copy of one of those, by the gravity for instance, then
// starts in a registered page and ends in a page that is not, which the driver refuses): they are copied by the threads of the rank into a pinned buffer
// of ours, and sent from it.
char *g_stage = 0;
size_t g_stagecap = 0;
struct StageItem
{
  const void *src;
  size_t bytes, off;
};
struct Stager
{
  std::vector<StageItem> items;
  size_t total = 0;
  size_t put(const void *src, size_t bytes)
  {
    const size_t o = total;
    total += (bytes + 255) / 256 * 256;
    StageItem it = {src, bytes, o};
    items.push_back(it);
    return o;
  }
  // allocates the buffer if it is too small and copies everything into it
  void fill()
  {
    if (total > g_stagecap || !g_stage)
    {
      if (g_stage) cudaFreeHost(g_stage);
      g_stage = 0;
      g_stagecap = total + total / 8 + 4096;
      CK(cudaHostAlloc((void **)&g_stage, g_stagecap, cudaHostAllocPortable));
    }
    const size_t blk = 1 << 20;
    std::vector<std::pair<int, size_t> > tasks;
    for (size_t i = 0; i < items.size(); i++)
      for (size_t b = 0; b < items[i].bytes; b += blk) tasks.push_back(std::make_pair((int)i, b));
#pragma omp parallel for schedule(static)
    for (long long t = 0; t < (long long)tasks.size(); t++)
    {
      const StageItem &it = items[tasks[t].first];
      const size_t b = tasks[t].second;
      memcpy(g_stage + it.off + b, (const char *)it.src + b, std::min(blk, it.bytes - b));
    }
  }
};
// the copy of one staged array to a device (what: its name, for the message of an error)
inline void h2d_staged(void *dst, size_t off, size_t bytes, cudaStream_t st, const char *what)
{
  if (!bytes) return;
  const cudaError_t e = cudaMemcpyAsync(dst, g_stage + off, bytes, cudaMemcpyHostToDevice, st);
  if (e != cudaSuccess)
  {
    char b_[256];
    snprintf(b_, sizeof b_, "CUDA error in the copy of %s (%zu bytes) to the device: %s", what, bytes, cudaGetErrorString(e));
    throw SphError(e == cudaErrorMemoryAllocation ? 4 : 3, b_);
  }
}
#define H2S(dst, off, bytes) h2d_staged(dst, off, bytes, st, #dst)

// What the forces need that is known before the smoothing lengths are solved: the velocities and u, which the predictor made (nothing between it and the forces writes them).  They are
// sent, and packed with the positions (k_fpack), while the devices solve (gpu_sph_fearly_, called by the work of gpu_sph_rhoh_), so that the forces send only the pressure term.  g_fe
// says the devices hold them for n particles; the forces use them if they are there and say so by clearing it.  g_estage is the pinned buffer of the copies (not g_stage: the forces fill
// that one while these copies may be on their way).
struct FEarly
{
  bool valid = false;
  int n = 0;
};
FEarly g_fe;
bool g_rhoh_queued = false;     // the call of gpu_sph_rhoh_ that is running has queued its kernels and its results (the work may send)
char *g_estage = 0;
size_t g_estagecap = 0;
bool fe_enabled()
{
  static const bool e = getenv("SPHGPU_NOEARLY") == NULL;
  return e;
}
// SPHGPU_FECHECK=1 (a test): the forces compare the arrays of the CPU with what was sent early, and stop at a difference
bool fe_check()
{
  static const bool e = getenv("SPHGPU_FECHECK") != NULL;
  return e;
}

// the sorted-by-key bits: enough for the keys 0..n (n = no key)
inline int key_bits(int n)
{
  int b = 1;
  while ((1LL << b) <= (long long)n) b++;
  return b;
}

// The pressure on the device (gpu_sph_eos_).  The forces need p/rho^2 of every particle, which the CPU finds from the density and u once the smoothing lengths are there: the device waits
// for it.  With one device that holds the results of the smoothing-length call and u, a kernel makes it there from the same formulas (pressure_one and gettemperature: ideal gas and
// radiation), and the CPU takes it (with the temperature) from there while the forces are made.
// The bits are the CPU's.  The one operation of the CPU that the device does not have is the power 0.25 that starts the iteration for the temperature, when the radiation holds most of the
// energy.  sqrt(sqrt()) is within one unit in the last place of it, so the iteration is made from that and from its two neighbours: where the three end at the same temperature, so does the
// CPU's.  The particles for which they do not (a few in a hundred of those that start from the power) are listed, and the CPU makes their pressure (few) while it waits for the count of the
// entries of the lists.
struct EosPar { double g, munit, runit, runit3, qconst, boltz, arad, punit; };
enum { EOSHEAD = 2, EOSLIST = 1022 };   // the list: its count, the number of particles with an impossible Gamma_1, the particles; and how many of those always come back (more take another copy)
struct EosState
{
  bool on = false;
  EosPar p;
  const double *mu = 0;                 // the mean molecular weights of the CPU
  void (*need)(void) = 0;               // makes the pressure of the CPU, when the device cannot make it after all
  void (*few)(int *, int *, double *) = 0;      // makes the pressure of the particles of a list (from 0)
  void (*get)(double *, double *, int *, int *, int *) = 0;     // takes the pressures and the temperatures of the device, but for the particles of the list
  bool late = false;                    // the gravity of the step has not been started: grav does it, called when the kernels of the forces are queued
  void (*grav)(void) = 0;
  void (*after)(void) = 0;              // what the CPU still has to do, called when the device has been started on the next step or is still at work on the gravity
  double *dmu = 0;                      // the copy of the device, and what it was made from
  int *dlist = 0, *hlist = 0;           // the count and the list of the particles the CPU has to make (device, pinned)
  double *dval = 0, *hval = 0;          // their pressures
  double *dtemp = 0, *hback = 0;        // the temperatures, and the pressures and temperatures for the CPU (pinned, the two one after the other)
  cudaStream_t st = 0;                  // the stream of that copy
  cudaEvent_t ev = 0;
  size_t cap = 0;
  std::vector<double> hmu;
};
EosState g_eos;

__device__ inline double eos_newton(double q, double r, double t)
{
  for (int k = 0; k < 50; k++)
  {
    const double t2 = t * t;
    const double dx = (t2 * t2 + q * t + r) / (4.0 * (t2 * t) + q);
    t = t - dx;
    if (fabs(dx) <= 1.0e-15 * t) break;
  }
  return t;
}

// later (see FAhead): the particles that the CPU solves have no density yet, and those of the list get PORLATER instead of the first guess, so that the pair kernel leaves both
__global__ void k_eos(int nown, const SphOut *out, const double *u, const double *mu, EosPar e, double *por2, double *temp, int *list, int later)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nown) return;
  const int i = out[o].idx;
  if (later && out[o].flag) { por2[i] = __longlong_as_double(PORLATER); temp[i] = 0.0; return; }
  bool few = false;
  const double rho = out[o].rho, ui = u[i];
  if (ui == 0.0) { por2[i] = 0.0; temp[i] = 0.0; return; }
  const double rhocgs = rho * e.munit / e.runit3;
  const double ucgs = ui * e.g * e.munit / e.runit;
  const double q = e.qconst * rhocgs / mu[i], r = -ucgs * rhocgs / e.arad;
  double t = 0.0;
  if (!(r >= 0.0))
  {
    const double s = sqrt(sqrt(-r));
    const long long b = __double_as_longlong(s);
    double s0 = __longlong_as_double(b - 1), s1 = s, s2 = __longlong_as_double(b + 1);
    if (q > 0.0) { const double c = -r / q; s0 = fmin(s0, c); s1 = fmin(s1, c); s2 = fmin(s2, c); }
    t = eos_newton(q, r, s1);
    if ((s0 != s1 && eos_newton(q, r, s0) != t) || (s2 != s1 && eos_newton(q, r, s2) != t)) { list[EOSHEAD + atomicAdd(list, 1)] = i; few = true; }
  }
  const double pgas = rhocgs * e.boltz * t / mu[i], t2 = t * t, prad = e.arad * (t2 * t2) / 3.0;
  por2[i] = (pgas + prad) / (rho * rho) / e.punit;
  if (later && few) por2[i] = __longlong_as_double(PORLATER);
  temp[i] = t;
  // (the test of pressure_one, with its constants: the CPU makes everything itself then, says which particle it is and stops)
  const double beta1 = pgas / (pgas + prad), gam1 = (32.0 - 24.0 * beta1 - 3.0 * (beta1 * beta1)) / (24.0 - 21.0 * beta1);
  if (gam1 < (double)0.999f * 4.0 / 3.0 || gam1 > (double)1.001f * 5.0 / 3.0) atomicAdd(list + 1, 1);
}

__global__ void k_eosfew(int m, const int *idx, const double *val, double *por2)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j < m) por2[idx[j]] = val[j];
}

// the buffers of k_eos
void eos_room(Dev &d, int n)
{
  if ((size_t)n <= g_eos.cap) return;
  cudaStreamSynchronize(d.st);
  dfree(g_eos.dmu); dfree(g_eos.dlist); dfree(g_eos.dval); dfree(g_eos.dtemp);
  if (g_eos.hback) { cudaFreeHost(g_eos.hback); g_eos.hback = 0; }
  if (g_eos.hlist) { cudaFreeHost(g_eos.hlist); g_eos.hlist = 0; }
  if (g_eos.hval) { cudaFreeHost(g_eos.hval); g_eos.hval = 0; }
  g_eos.hmu.clear();
  g_eos.cap = 0;
  const size_t cap = (size_t)n + n / 8 + 1024;
  dmalloc(g_eos.dmu, cap); dmalloc(g_eos.dlist, cap + EOSHEAD); dmalloc(g_eos.dval, cap); dmalloc(g_eos.dtemp, cap);
  CK(cudaMallocHost((void **)&g_eos.hlist, (cap + EOSHEAD) * sizeof(int)));
  CK(cudaMallocHost((void **)&g_eos.hback, 2 * cap * sizeof(double)));
  if (!g_eos.st) { CK(cudaStreamCreateWithFlags(&g_eos.st, cudaStreamNonBlocking)); CK(cudaEventCreateWithFlags(&g_eos.ev, cudaEventDisableTiming)); }
  CK(cudaMallocHost((void **)&g_eos.hval, cap * sizeof(double)));
  g_eos.cap = cap;
}

// the pressures of the listed particles, made by the CPU (the stream has been waited for, so the count and the start of the list are here)
void eos_few(Dev &d, FDev &f)
{
  int m = g_eos.hlist[0];
  if (m <= 0) return;
  if (m > EOSLIST) CK(cudaMemcpy(g_eos.hlist + EOSHEAD + EOSLIST, g_eos.dlist + EOSHEAD + EOSLIST, (size_t)(m - EOSLIST) * sizeof(int), cudaMemcpyDeviceToHost));
  (*g_eos.few)(&m, g_eos.hlist + EOSHEAD, g_eos.hval);
  CK(cudaMemcpyAsync(g_eos.dval, g_eos.hval, (size_t)m * sizeof(double), cudaMemcpyHostToDevice, d.st));
  k_eosfew<<<nblocks(m, 128), 128, 0, d.st>>>(m, g_eos.dlist + EOSHEAD, g_eos.dval, f.por2);
  CK(cudaGetLastError());
}

// the mean molecular weights on the device: sent when they are not the ones it has (they change when particles are removed, or in a relaxation with tresplintmuoff)
bool eos_mu_same(int n)
{
  if (g_eos.hmu.size() != (size_t)n) return false;
  int bad = 0;
#pragma omp parallel for schedule(static) reduction(+ : bad)
  for (int b = 0; b < n; b += 4096)
    if (memcmp(&g_eos.hmu[b], g_eos.mu + b, (size_t)std::min(4096, n - b) * 8) != 0) bad++;
  return bad == 0;
}
void eos_mu(Dev &d, int n)
{
  if (eos_mu_same(n)) return;
  cudaStreamSynchronize(d.st);
  g_eos.hmu.assign(g_eos.mu, g_eos.mu + n);
  copy_in(g_eos.dmu, g_eos.hmu.data(), (size_t)n * 8);
}

// Copies the lists the last call left on the devices to list() (the places drain would have given them). ierr: 0 ok, 3 error of CUDA or no lists
void getlists(int *list, int *ierr)
{
  if (!g_ls.valid) { *ierr = 3; return; }
  try
  {
    fetch_records();      // (the CPU that needs the lists needs the sums of the same particles)
    const int ndev = (int)g_dev.size();
    for (int k = 0; k < ndev; k++)
    {
      Dev &d = g_dev[k];
      CK(cudaSetDevice(d.id));
      for (size_t c = 0; c < g_ls.tot[k].size(); c++)
      {
        const long long tot = g_ls.tot[k][c];
        if (tot > 0) CK(cudaMemcpyAsync(list + g_ls.base[k][c], d.list + (size_t)c * g_ls.ch * CAP, (size_t)tot * 4, cudaMemcpyDeviceToHost, d.st2));
      }
    }
    for (int k = 0; k < ndev; k++)
    {
      CK(cudaSetDevice(g_dev[k].id));
      CK(cudaStreamSynchronize(g_dev[k].st2));
    }
    CK(cudaSetDevice(g_dev[0].id));
  }
  catch (const SphError &e)
  {
    fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
    *ierr = e.code;
  }
}


// ====================================================================================================================== the integration on the device
// With one device, one rank and the forces made on the device (ngpusph 3 and 7) the device goes on by itself while the CPU finishes the step: from the accelerations that it holds, the
// step that the CPU gives it (tstep: dt), it makes the corrector of this step and the predictor of the next one, as the CPU does, and queues the build of the tree of boxes and the
// kernel of the smoothing lengths of the next step, the data of which it then has.  The CPU goes on exactly as before (its arrays are the truth: files, log, checkpoints) and, when it
// arrives at the smoothing lengths of the next step, compares a 64-bit sum of the bits of what the device used with its own (made in the predictor loop): the same sums mean the same
// state, and the results that are already on their way are collected; otherwise the launch is dropped and the step is made as it would be without all this.  A wrong guess costs time of
// the device and nothing else.
//
// Why the bits are the CPU's.  Every operation is the one of advance.f90 in the same order on the same numbers, in double precision and with no fused multiply-add (this file is compiled
// with --fmad=false and the CPU code of a build that can fuse is not used with the SPH on the GPU, see gpu_sph_available_): the accelerations are (sum of the pairs + gravity) + gravity
// correction as uvdots adds them (one rank, the gravity of the GPU for every particle: fuseacc), the velocities of the corrector vo+(dth+dthnew)*a, the positions x+dt*v, the velocities
// of the predictor v+dthnew*a, u as the velocities.  The smoothing lengths and div v that start the next solve are the ones the CPU keeps (hp and div v of this step: the records of the
// kernel with what the CPU made of the particles it solves, and div v of the forces).
//
// The sum of the check: for each particle the words (positions, velocities, u, the old velocities and u, h, div v, mass: 14 doubles) are mixed one after the other,
// q = (rotl(q,27) ^ word) * M1 starting from (index+1)*K1 and finished with q = (q ^ q>>32) * M2, and the particles' values are added modulo 2^64.  The rotation makes a change of the same bit
// in two words not cancel, the index in the start makes the swap of two particles' data change the sum, and the sum does not depend on the order in which the particles are added (threads of the
// CPU, blocks of the GPU).  A particle with u = 0 (point particle, not done here) poisons the sum.
//
// dt.  The device does not wait for tstep either (int_early): once the forces and the gravity are done it sends the CPU the few particles that can give the smallest limit of the step
// (see k_cand_min), the CPU makes the exact dt of them with the routine tstep uses, and the device goes on from there; tstep then makes its dt as always and the call at the end of the
// step only checks that it is the same.  The check of the sums above is what keeps this honest: whatever is wrong in the guess (dt, the accelerations, the gravity of a visit that had to be done
// again) ends in other sums and the launch is dropped.  After 8 calls in a row that the check dropped (the CPU's data are not what the device goes on from: a point particle, something
// that writes the particles every step) the integration is turned off for the run.
//
// What was tried and is not here.  The sum of the check in a loop of its own on the CPU costs 0.05 ms (63 threads), in the loop of the predictor 0.018 ms.  The candidates copied back with
// cudaMemcpyAsync came 0.09 ms late at the pericentre, stuck behind the copy of the gravity in the engine that copies to the host: the kernel writes them to host memory the device can reach
// and the CPU polls the event (it has nothing else to do while it waits).  The place of each particle in the tree of the gravity, written by the CPU into a second array while it makes the tree, cost
// 0.07 ms of the CPU's critical path at the pericentre, where the CPU is what the step waits for: the device copies gind, the particle at each place of the tree, from the call of the forces, while
// the CPU is idle, and adds the gravity by place of the tree.  A copy of the arrays of the CPU to the device from the arrays themselves is refused when it starts in a page registered for another
// array and ends in one that is not (see Stager): everything that comes from the CPU goes through a pinned buffer of ours.
//
// SPHGPU_NOINT=1 turns all this off.  SPHGPU_INTNODT=1 (a test of the code, to measure what the candidates of dt add) keeps the integration on the device but makes it wait for the dt of tstep.
// SPHGPU_INTCHECK=1 compares, at every step, every array the device holds with the CPU's, bit by bit, and stops at the first difference, saying which array and which particle.
constexpr unsigned long long IM1 = 0x9E3779B97F4A7C15ULL, IM2 = 0xC2B2AE3D27D4EB4FULL, IK1 = 0xD6E8FEB86659FD93ULL, IPOISON = 0xA5A5A5A55A5A5A5BULL;
constexpr int INW = 14;     // the words of a particle in the sum

__host__ __device__ inline unsigned long long imix(unsigned long long q, double w)
{
  unsigned long long b;
#ifdef __CUDA_ARCH__
  b = (unsigned long long)__double_as_longlong(w);
#else
  memcpy(&b, &w, 8);
#endif
  return (((q << 27) | (q >> 37)) ^ b) * IM1;
}
// the value of particle i (from 0) with its INW words
__host__ __device__ inline unsigned long long ihash(long long i, const double *w)
{
  unsigned long long q = (unsigned long long)(i + 1) * IK1;
  for (int k = 0; k < INW; k++) q = imix(q, w[k]);
  q ^= q >> 32;
  return q * IM2;
}

// what the Fortran side says about the step (gpu_sph_int_arm_): the same for the call in the middle of the step (the candidates of dt) and the one at its end
struct IntArm
{
  bool armed = false;
  int n = 0, nlow = 0, nup = 0, skiplist = 0, nnopt = 0, nselfg = 0, ngrav = 0;
  double dth = 0, skin = 0, hfloor = 0, cn[4] = {0, 0, 0, 0}, dtforce = 0;
  double *vxo = 0, *vyo = 0, *vzo = 0, *uo = 0, *vxdot = 0, *vydot = 0, *vzdot = 0, *udot = 0, *uijmax = 0, *divv = 0;
  void (*cb)(int *, double *, double *, int *) = 0;     // Fortran: the exact dt of the candidates (gpusph.f90, gi_dtcand_cb)
};
constexpr int NCAND = 64;      // the most candidates for dt that are sent to the CPU
constexpr int NLIM = 5;        // the numbers whose minima they are: the step of a particle and its four limits

struct IntState
{
  bool enabled = true;                 // not SPHGPU_NOINT
  bool check = false;                  // SPHGPU_INTCHECK
  bool nodt = false;                   // SPHGPU_INTNODT: no dt from the candidates (the device goes on when the CPU gives it dt)
  bool env_read = false;
  bool f_ok = false;                   // the forces of this step left their sums and results on the device (set by gpu_sph_forces_)
  int f_n = 0, f_nt = 0;
  bool state_valid = false;            // the device holds the old velocities and u of the step that the next call continues
  bool pending = false;                // a call has been made in advance and nothing has decided what to do with it
  bool adopt = false;                  // gpu_sph_int_check_ found it good: gpu_sph_rhoh_ collects it
  bool fe_pack = false, fe_ready = false;
  // what the call made in advance assumed (the call that adopts it must have the same)
  int n = 0, nlow = 0, nup = 0, skiplist = 0, nnopt = 0, nselfg = 0, ch = 0, vmode = 0, hold = 0;
  double dt = 0, skin = 0, hfloor = 0;
  VerletSnap snap;
  size_t cap = 0;
  double *vxo = 0, *vyo = 0, *vzo = 0, *uo = 0, *udot = 0, *uij = 0, *dax = 0, *day = 0, *daz = 0;
  int *ginv = 0;                       // on the device: the particle of each place of the tree of the gravity (from 1), copied from gind of the CPU
  const int *gind = 0;                 // the CPU's: gind of gravtree.f90 for this step's tree (the pointer is valid until the tree is made again)
  int ginv_n = 0;
  bool ginv_valid = false;
  unsigned long long *dhash = 0, *hhash = 0;
  double *hst = 0;                     // pinned: the old velocities and u of the CPU on their way to the device (the arrays of the CPU are not registered: see Stager)
  size_t ginvcap = 0;
  int *ginvh = 0;                      // pinned: the CPU's gind on its way to the device (a copy from pageable memory makes the stream wait, see Stager)
  cudaStream_t sx = 0;
  cudaEvent_t evK = 0, evX = 0, evGi = 0, evB = 0;      // (evB: the particles of the next step are sorted, see gpu_sph_state_)
  long n_go = 0, n_adopt = 0, n_hash = 0, n_params = 0, n_other = 0, n_ref[10] = {0};
  int nbad = 0;                        // calls in a row that the check dropped (the integration is turned off for the run after 8: the CPU's data is not what the device goes on from)
  // dt from the device (the candidates): the call is made in the middle of the step, from the accelerations and gravity as soon as they are done, with the exact dt that the CPU makes of the
  // candidates; the call at the end of the step then only checks that tstep found the same dt
  IntArm arm;
  bool early_ok = false;               // the forces of this step are laid out on the device as the integration needs (set by gpu_sph_forces_ before it calls the early part)
  bool early_started = false;          // the call has been made from the candidates
  bool early_wait = false;             // the candidates are queued and have not been looked at
  double early_dt = 0;
  const double *gout = 0;              // the gravity of this step on the device (4 doubles for each particle in the order of the tree), or 0
  double *dbdt = 0, *dcand = 0, *hcand = 0, *hcandd = 0;
  float *dfw = 0;                      // the five numbers in single precision, and their minima (k_cand_first)
  unsigned *dfmin = 0;
  double *ddt = 0;                     // on the device: the step it made of the candidates (also in hcand[12*NCAND])
  bool dtdev = true;                   // not SPHGPU_NODTDEV: the device goes on with it before the CPU has seen the candidates
  bool dt_trust = false;               // the last step made so was the CPU's: the next call may be queued without waiting
  bool launched = false;               // the call is queued with the step of the device, which the CPU has not checked yet
  bool moved = false;                  // the arrays of the device are not those of this step any more
  bool arm_used = false;               // the early part was made in this step (moved is of it)
  int dtwrong = 0;                     // SPHGPU_DTWRONG=k, a test of the code: every k-th step made by the device is wrong by its last bit
  long n_dtdev = 0, n_dtwrong = 0;
  unsigned long long *dmin = 0;
  int *dflag = 0, *hflag = 0, *hflagd = 0;   // the flags of the kernels of the candidates and their count (on the device); the candidates are written to host memory the device can reach (hcand, hflag; hcandd, hflagd: the device's addresses)
  cudaEvent_t evF = 0, evC = 0;        // the forces of this step are done / the candidates are on the host
  bool early_queued = false;           // gpu_sph_forces_ has queued work after the forces: it must not wait for the whole stream
  long n_early = 0, n_dtmis = 0, n_eref = 0;
  // ngravevery>1 (gravrate.f90): in the steps between two calculations of the gravity the CPU predicts it from the last two, and so does the device, from its own copy of them: gh[] (3 arrays of
  // ghcap doubles, by particle), each with the number of the calculation it holds (-1: none).  gnev is the number of the last calculation (of this step's, if it makes one).
  int gevery = 1, gnev = 0;
  double ga1 = 1.0, ga2 = 0.0;
  double *gh[2] = {0, 0};
  int ghid[2] = {-1, -1};
  size_t ghcap = 0;
  // a relaxation with nrelax=1 (relax.f): the drag that uvdots adds last to the accelerations, -(v - ospin x r) / tdrag
  int drag = 0;
  double ospin = 0.0, tdrag = 1.0;
  // nvpred=2 or 3 (velpred.f90): the accelerations of the last steps are used in the predictor too.  vp: nvpred; vkept: how many of them there are (0, 1 or 2); vdt2: the length of the step before
  // this one; hpa: the CPU's arrays (three of the last predictor, three of the one before); pa: the device's
  int vp = 1, vkept = 0;
  double vdt2 = 0.0;
  double *hpa[6] = {0, 0, 0, 0, 0, 0}, *pa[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  // (three sets of three arrays that take turns, so that the two that a predictor has read are still there after it: the CPU may want them, gpu_sph_vpget_.  ps: the set of the last predictor, of the one
  // before, and the one to write; ptag: the step whose accelerations a set holds; vtag: the step that is being made)
  int ps[3] = {0, 1, 2}, ptag[3] = {-9, -9, -9}, vtag = 0;
  size_t pacap = 0;
  double *hstp = 0;                    // pinned, as hst
  bool vseed = false;                  // pa is new
};
IntState g_it;

void int_env()
{
  if (g_it.env_read) return;
  g_it.env_read = true;
  g_it.enabled = getenv("SPHGPU_NOINT") == NULL;
  g_it.check = getenv("SPHGPU_INTCHECK") != NULL;
  g_it.nodt = getenv("SPHGPU_INTNODT") != NULL;
  g_it.dtdev = getenv("SPHGPU_NODTDEV") == NULL;
  g_it.dtwrong = getenv("SPHGPU_DTWRONG") ? atoi(getenv("SPHGPU_DTWRONG")) : 0;
}

// a call made in advance that is not used: wait for everything it queued (its kernels write buffers that the next call writes too), put back the state of the Verlet lists and forget the
// state of the old velocities (the CPU's step is the one that goes on)
void ahead_drop();
void int_discard()
{
  gpu_tree_forget_();
  if (!g_it.pending) return;
  ahead_drop();
  g_it.pending = false;
  g_it.adopt = false;
  g_it.early_started = false;
  g_it.state_valid = false;
  g_it.fe_ready = false;
  g_it.ginv_valid = false;
  g_it.ghid[0] = g_it.ghid[1] = -1;
  g_lazy.pending = false;
  g_ls.valid = false;
  if (g_dev.empty()) return;
  Dev &d = g_dev[0];
  cudaSetDevice(d.id);
  cudaStreamSynchronize(d.st);
  cudaStreamSynchronize(d.st2);
  for (int q = 0; q < 4; q++) if (d.sc[q]) cudaStreamSynchronize(d.sc[q]);
  if (g_it.sx) cudaStreamSynchronize(g_it.sx);
  cudaGetLastError();
  verlet_restore(d, g_it.snap, g_it.vmode);
}

// the arguments of the kernels of the integration
struct IntK
{
  int n, grav;
  const double *mvx, *mvy, *mvz, *mgx, *mgy, *mgz;   // the sums of the forces (6 arrays of n)
  const double *gout;                                // the gravity in the order of the tree, 4 doubles for each
  const int *ginv;                                   // the particle (from 1) at every place of that order (gind of the CPU)
  const double *g1, *g2;                             // grav=2: the gravity is ga1 * g1 + ga2 * g2 (3 arrays of gn doubles each, by particle)
  double *gs;                                        // grav=1: where the gravity of this step is kept (the same layout), or 0
  size_t gn;
  double *gd;                                        // grav=1: the gravity and the potential by particle for the CPU (Direct), 4 arrays of gdn, or 0
  size_t gdn;
  double ga1, ga2;
  int drag;                                          // nrelax=1: the drag of relax.f
  double ospin, tdrag;
  const double *udot, *am, *hp, *divv;
  double *ax, *ay, *az;                              // the accelerations as uvdots adds them up
  double *x, *y, *z, *u, *fu, *vx, *vy, *vz, *vxo, *vyo, *vzo, *uo;
  double dth, dthnew, dt;
  const double *dtp;                                 // if not 0, where dt is on the device (dthnew is half of it)
  double *pa[6];                                     // nvpred=2 or 3: the accelerations of the last two predictors (0: nvpred=1)
  double *pw[3];                                     // where those of this one go
  int vp, vkept;
  double vdt2;
  unsigned long long *hash;
};

// div v, du/dt and uijmax of each particle from the results of the targets of the forces, and a poison if a place has no particle
__global__ void k_int_pre(int nt, int nlow, const FOut *fo, double *divv, double *udot, double *uij, unsigned long long *hash)
{
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= nt) return;
  const FOut s = fo[t];
  if (s.p < 0) { atomicAdd(hash, IPOISON); return; }
  divv[s.p - nlow] = s.divv;
  udot[s.p] = s.udot;
  uij[s.p] = s.uij;
}
// the smoothing lengths the CPU holds after this step: the records of the kernel (with what the CPU made of the particles it solved, patched in by the forces)
__global__ void k_int_hp(int nown, int nlow, const SphOut *out, double *hp)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nown) return;
  hp[out[o].idx - nlow] = out[o].hp;
}
// uvdots: the accelerations are (the sum of the pairs + the gravity) + the gravity correction, one rank and the gravity of the GPU for every particle (fuseacc); without gravity the
// sum of the pairs and the correction
__device__ inline void int_drag(const IntK &K, int i)
{
  // (relax.f, nrelax=1: each operation as it is written there)
  K.ax[i] = __dadd_rn(K.ax[i], -__ddiv_rn(__dadd_rn(K.vx[i], __dmul_rn(K.ospin, K.y[i])), K.tdrag));
  K.ay[i] = __dadd_rn(K.ay[i], -__ddiv_rn(__dadd_rn(K.vy[i], -__dmul_rn(K.ospin, K.x[i])), K.tdrag));
  K.az[i] = __dadd_rn(K.az[i], -__ddiv_rn(K.vz[i], K.tdrag));
}

__global__ void k_int_acc(IntK K)
{
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= K.n) return;
  if (K.grav == 2)
  {
    // (the gravity is the prediction of the CPU, gr_predict in gravrate.f90)
    const double px = __dadd_rn(__dmul_rn(K.ga1, K.g1[t]), __dmul_rn(K.ga2, K.g2[t]));
    const double py = __dadd_rn(__dmul_rn(K.ga1, K.g1[t + K.gn]), __dmul_rn(K.ga2, K.g2[t + K.gn]));
    const double pz = __dadd_rn(__dmul_rn(K.ga1, K.g1[t + 2 * K.gn]), __dmul_rn(K.ga2, K.g2[t + 2 * K.gn]));
    K.ax[t] = __dadd_rn(__dadd_rn(K.mvx[t], px), K.mgx[t]);
    K.ay[t] = __dadd_rn(__dadd_rn(K.mvy[t], py), K.mgy[t]);
    K.az[t] = __dadd_rn(__dadd_rn(K.mvz[t], pz), K.mgz[t]);
    if (K.drag) int_drag(K, t);
  }
  else if (K.grav)
  {
    // (a thread for each place of the tree of the gravity, which holds the particle gind(t) from 1: the places are a permutation of the particles, each is written once)
    const double *g = K.gout + 4 * (size_t)t;
    const int i = K.ginv[t] - 1;
    K.ax[i] = __dadd_rn(__dadd_rn(K.mvx[i], g[0]), K.mgx[i]);
    K.ay[i] = __dadd_rn(__dadd_rn(K.mvy[i], g[1]), K.mgy[i]);
    K.az[i] = __dadd_rn(__dadd_rn(K.mvz[i], g[2]), K.mgz[i]);
    if (K.gs) { K.gs[i] = g[0]; K.gs[i + K.gn] = g[1]; K.gs[i + 2 * K.gn] = g[2]; }
    if (K.gd) { K.gd[i] = g[0]; K.gd[i + K.gdn] = g[1]; K.gd[i + 2 * K.gdn] = g[2]; K.gd[i + 3 * K.gdn] = g[3]; }
    if (K.drag) int_drag(K, i);
  }
  else
  {
    K.ax[t] = __dadd_rn(K.mvx[t], K.mgx[t]);
    K.ay[t] = __dadd_rn(K.mvy[t], K.mgy[t]);
    K.az[t] = __dadd_rn(K.mvz[t], K.mgz[t]);
    if (K.drag) int_drag(K, t);
  }
}

// the corrector of this step and the predictor of the next one (advance.f90), and the sum of the check
__global__ void __launch_bounds__(256) k_int_step(IntK K)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  unsigned long long h = 0;
  if (i < K.n)
  {
    const double ax = K.ax[i], ay = K.ay[i], az = K.az[i];
    const double dt = K.dtp ? *K.dtp : K.dt, dthnew = K.dtp ? __dmul_rn(0.5, dt) : K.dthnew;
    const double sdt = __dadd_rn(K.dth, dthnew);
    // the corrector
    const double vxn = __dadd_rn(K.vxo[i], __dmul_rn(sdt, ax));
    const double vyn = __dadd_rn(K.vyo[i], __dmul_rn(sdt, ay));
    const double vzn = __dadd_rn(K.vzo[i], __dmul_rn(sdt, az));
    const double u0 = K.u[i], ud = K.udot[i];
    double un = u0;
    bool bad = false;
    if (u0 != 0.0) un = __dadd_rn(K.uo[i], __dmul_rn(sdt, ud));
    else if (ud != 0.0) bad = true;
    // the predictor of the next step
    const double xn = __dadd_rn(K.x[i], __dmul_rn(dt, vxn));
    const double yn = __dadd_rn(K.y[i], __dmul_rn(dt, vyn));
    const double zn = __dadd_rn(K.z[i], __dmul_rn(dt, vzn));
    double gx = ax, gy = ay, gz = az;
    if (K.vp > 1)
    {
      // (velpred.f90, vp_begin; the step before had the length 2 dth.  Without vkept what is in the arrays may not be numbers)
      double b = 0.0, c = 0.0;
      if (K.vkept > 0)
      {
        const double e1 = __dmul_rn(dt, dt), s2 = __dadd_rn(dt, __dmul_rn(2.0, K.dth)), e2 = __dmul_rn(s2, s2);
        b = __ddiv_rn(e1, __dadd_rn(e2, -e1));
        if (K.vp == 3 && K.vkept > 1)
        {
          const double s3 = __dadd_rn(s2, K.vdt2), e3 = __dmul_rn(s3, s3);
          const double b3 = __dadd_rn(__ddiv_rn(__dmul_rn(e2, e3), __dmul_rn(__dadd_rn(e2, -e1), __dadd_rn(e3, -e1))), -1.0);
          const double c3 = -__ddiv_rn(__dmul_rn(e1, e2), __dmul_rn(__dadd_rn(e3, -e1), __dadd_rn(e3, -e2)));
          if (b3 <= 1.0 && c3 >= -1.0)
          {
            b = b3;
            c = c3;
          }
        }
        b = fmin(1.0, b);
      }
      const double a1[3] = {ax, ay, az};
      double g[3];
      for (int k = 0; k < 3; k++)
      {
        const double a2 = K.vkept ? K.pa[k][i] : 0.0, a3 = K.vkept ? K.pa[k + 3][i] : 0.0;
        g[k] = __dadd_rn(__dadd_rn(a1[k], __dmul_rn(b, __dadd_rn(a1[k], -a2))), __dmul_rn(c, __dadd_rn(a2, -a3)));
        K.pw[k][i] = a1[k];
        if (!K.vkept) K.pa[k][i] = 0.0;
      }
      gx = g[0]; gy = g[1]; gz = g[2];
    }
    const double vxp = __dadd_rn(vxn, __dmul_rn(dthnew, gx));
    const double vyp = __dadd_rn(vyn, __dmul_rn(dthnew, gy));
    const double vzp = __dadd_rn(vzn, __dmul_rn(dthnew, gz));
    double uon = K.uo[i], up = un;
    if (un != 0.0)
    {
      uon = un;
      up = __dadd_rn(un, __dmul_rn(dthnew, ud));
    }
#ifdef SPH_INT_BUG
    // (a build to test the check: the last bit of x of one particle is wrong, in the positions the device uses and in its sum)
    const double xb = (i == 12345) ? __longlong_as_double(__double_as_longlong(xn) ^ 1LL) : xn;
#else
    const double xb = xn;
#endif
    K.x[i] = xb; K.y[i] = yn; K.z[i] = zn;
    K.vx[i] = vxp; K.vy[i] = vyp; K.vz[i] = vzp;
    K.u[i] = up; K.fu[i] = up;
    K.vxo[i] = vxn; K.vyo[i] = vyn; K.vzo[i] = vzn; K.uo[i] = uon;
    const double w[INW] = {xb, yn, zn, vxp, vyp, vzp, up, vxn, vyn, vzn, uon, K.hp[i], K.divv[i], K.am[i]};
    h = ihash(i, w);
    if (u0 == 0.0 || bad) h += IPOISON;
  }
  __shared__ unsigned long long sh[32];
  for (int o = 16; o > 0; o >>= 1) h += __shfl_down_sync(0xffffffffu, h, o);
  if ((threadIdx.x & 31) == 0) sh[threadIdx.x >> 5] = h;
  __syncthreads();
  if (threadIdx.x < 32)
  {
    unsigned long long t = threadIdx.x < (blockDim.x >> 5) ? sh[threadIdx.x] : 0ULL;
    for (int o = 16; o > 0; o >>= 1) t += __shfl_down_sync(0xffffffffu, t, o);
    if (threadIdx.x == 0) atomicAdd(K.hash, t);
  }
}

// The candidates of dt.  tstep takes, over the particles that are gas, the smallest of bdt = (1/dtivel + 1/dtiacc + 1/dtiu + 1/dtiacc4)**(-1) (advance's dt is that minimum).  The CPU
// raises two of the numbers to the powers 0.5, 0.25 and -1 with pow of the C library, which is not the pow of CUDA, so the device does not make the minimum itself: it makes the same
// expression with the functions of CUDA for every particle, finds the smallest value, and sends to the CPU the particles whose value is within a relative 1e-12 of it, with what the
// formula needs; the CPU makes bdt of those with the very routine tstep uses (dtlimit) and takes the smallest.  That is the minimum of tstep as long as the particle that gives it is among
// the candidates, which it is: the value of the device differs from the exact one by a few units in the last place (sqrt and the divisions are correctly rounded, pow is within 2 ulp of
// CUDA's, five roundings in all: under 3e-15 in relative terms, 6.4e-16 was the largest seen on 2.4 million particles of the collisions and the stars), so the exact minimum's value on the
// device is at most 6e-15 above the smallest value on the device, far inside the 1e-12.  If the candidates do not fit (NCAND), or a value is not a positive finite number below the
// 1e30 that tstep starts from, or a particle has u=0 (the limits of point particles, which this does not make), the device does not go on from the candidates.
// The same is done with each of the four limits (NLIM: bdt and the four), whose minima tstep writes to the log with the particles that have them: it need not look for any of them again.
// Before that, k_cand_first makes the same five numbers in single precision, where the device is many times faster, and their minima.  A particle that is more than 1e-3 above all five cannot be
// within 1e-12 of any minimum (the numbers in single precision are off by about 1e-6), and k_cand_min leaves it.  A particle with a number that is not an ordinary one (0, infinite, not a number, or
// outside 1e-30..1e30: the four limits are taken without their Courant numbers) is never left, and does not count for the minima.
struct CandF { float w[NLIM]; bool ok; };
__device__ CandF cand_float(double hp, double vx, double vy, double vz, double ax, double ay, double az, double ud, double u, double uij, float i1, float i2, float i3, float i4)
{
  const float x = (float)vx, y = (float)vy, z = (float)vz, fx = (float)ax, fy = (float)ay, fz = (float)az, h = (float)hp, uj = (float)uij;
  const float v2 = (x * x + y * y + z * z) * 0.0625f, a2 = fx * fx + fy * fy + fz * fz, sa = sqrtf(a2);
  CandF c;
  c.w[1] = h / sqrtf(uj > v2 ? uj : v2);
  c.w[2] = sqrtf(h) / sqrtf(sa);
  c.w[3] = (float)u / fabsf((float)ud);
  c.w[4] = sqrtf(uj) / sa;
  c.w[0] = 1.0f / (i1 / c.w[1] + i2 / c.w[2] + i3 / c.w[3] + i4 / c.w[4]);
  c.ok = a2 > 1.0e-30f && a2 < 1.0e30f && v2 < 1.0e30f;
  for (int q = 0; q < NLIM; q++) c.ok = c.ok && c.w[q] > 1.0e-30f && c.w[q] < 1.0e29f;
  return c;
}
__global__ void k_cand_first(int n, const double *hp, const double *vx, const double *vy, const double *vz, const double *ax, const double *ay, const double *az, const double *ud,
                             const double *u, const double *uij, float i1, float i2, float i3, float i4, float *fw, size_t cap, unsigned *fmn)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  float m[NLIM];
  for (int q = 0; q < NLIM; q++) m[q] = 1.0e30f;
  if (i < n)
  {
    const CandF c = cand_float(hp[i], vx[i], vy[i], vz[i], ax[i], ay[i], az[i], ud[i], u[i], uij[i], i1, i2, i3, i4);
    for (int q = 0; q < NLIM; q++)
    {
      fw[(size_t)q * cap + i] = c.ok ? c.w[q] : 0.0f;      // (0: it is not left)
      if (c.ok) m[q] = c.w[q];
    }
  }
  for (int q = 0; q < NLIM; q++)
  {
    for (int o = 16; o > 0; o >>= 1) m[q] = fminf(m[q], __shfl_down_sync(0xffffffffu, m[q], o));
    if ((threadIdx.x & 31) == 0) atomicMin(fmn + q, __float_as_uint(m[q]));      // (positive numbers: their bits are in the same order)
  }
}
__global__ void k_cand_min(int n, const double *hp, const double *vx, const double *vy, const double *vz, const double *ax, const double *ay, const double *az, const double *ud,
                           const double *u, const double *uij, double c1, double c2, double c3, double c4, const float *fw, const unsigned *fmn, double *val, size_t cap, unsigned long long *mn,
                           int *flags)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  const unsigned long long inf = 0x7FF0000000000000ULL;
  unsigned long long m[NLIM] = {inf, inf, inf, inf, inf};
  bool left = i < n;
  for (int q = 0; q < NLIM && left; q++)
    if (fw[(size_t)q * cap + i] <= __uint_as_float(fmn[q]) * 1.001f) left = false;
  if (left)
    for (int q = 0; q < NLIM; q++) val[(size_t)q * cap + i] = 0.0;      // (k_cand_collect takes no value of 0)
  if (i < n && !left)
  {
    double r = 1.0e30, w[NLIM] = {0.0, 0.0, 0.0, 0.0, 0.0};
    if (u[i] != 0.0)
    {
      const double v2 = (vx[i] * vx[i] + vy[i] * vy[i]) + vz[i] * vz[i];
      const double a2 = (ax[i] * ax[i] + ay[i] * ay[i]) + az[i] * az[i];
      const double dtivel = c1 * hp[i] / sqrt(fmax(uij[i], v2 / 16.0));
      const double dtiacc = c2 * pow(hp[i], 0.5) / pow(a2, 0.25);
      const double dtiu = c3 * u[i] / fabs(ud[i]);
      const double dtiacc4 = c4 * sqrt(uij[i]) / pow(a2, 0.5);
      r = pow(1.0 / dtivel + 1.0 / dtiacc + 1.0 / dtiu + 1.0 / dtiacc4, -1.0);
      if (!(r > 0.0 && r < 1.0e30)) atomicOr(flags, 1);
      w[1] = dtivel; w[2] = dtiacc; w[3] = dtiu; w[4] = dtiacc4;
    }
    else atomicOr(flags, 2);
    if (r > 0.0 && r < 1.0e30) m[0] = (unsigned long long)__double_as_longlong(r);
    val[i] = r;
    for (int q = 1; q < NLIM; q++)
    {
      val[(size_t)q * cap + i] = w[q];
      if (w[q] > 0.0) m[q] = (unsigned long long)__double_as_longlong(w[q]);      // (+inf stays +inf)
    }
  }
  for (int q = 0; q < NLIM; q++)
  {
    for (int o = 16; o > 0; o >>= 1) { const unsigned long long t = __shfl_down_sync(0xffffffffu, m[q], o); m[q] = t < m[q] ? t : m[q]; }
    if ((threadIdx.x & 31) == 0) atomicMin(mn + q, m[q]);
  }
}
__global__ void k_cand_collect(int n, const double *val, size_t cap, const unsigned long long *mn, const double *hp, const double *vx, const double *vy, const double *vz, const double *ax,
                               const double *ay, const double *az, const double *ud, const double *u, const double *uij, double *cand, int *flags)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  bool take = false;
  for (int q = 0; q < NLIM; q++)
  {
    const double m = __longlong_as_double((long long)mn[q]), v = val[(size_t)q * cap + i];
    if (v > 0.0 && m < 1.0e300 && v <= m * (1.0 + 1.0e-12)) take = true;
  }
  if (take)
  {
    const int slot = atomicAdd(&flags[1], 1);
    if (slot < NCAND)
    {
      double *c = cand + 12 * (size_t)slot;
      c[0] = hp[i]; c[1] = vx[i]; c[2] = vy[i]; c[3] = vz[i]; c[4] = ax[i]; c[5] = ay[i]; c[6] = az[i]; c[7] = u[i]; c[8] = ud[i]; c[9] = uij[i]; c[10] = (double)(i + 1); c[11] = 0.0;
    }
  }
}

// The step made by the device from the candidates, so that it can go on without waiting for the CPU (int_early_launch).  It is the formula of dtlimit.inc with every operation as it is written there; the two
// powers that are not 1/2 or -1 of a number are roots, made here correctly rounded, as the C library nearly always gives them (its pow is off by at most some hundredths of a unit in the last
// place before it rounds).  The CPU makes the exact step of the same candidates a moment later (gi_dtcand_cb): if it has other bits, what the device did from here is not used.  0 if the candidates are not
// a case for this: the device then stays where it is, and what it does is not used either.
__device__ double root4(double a)
{
  const double s = sqrt(a), sl = fma(-s, s, a) / (2.0 * s), r = sqrt(s);
  return r + (fma(-r, r, s) + sl) / (2.0 * r);
}
__global__ void k_cand_dt(const double *cand, const int *flags, double c1, double c2, double c3, double c4, double dtforce, int wrong, double *ddt)
{
  if (threadIdx.x != 0) return;
  double dt = 1.0e30;
  const int m = flags[1];
  bool ok = flags[0] == 0 && m > 0 && m <= NCAND;
  for (int k = 0; ok && k < m; k++)
  {
    const double *c = cand + 12 * (size_t)k;
    const double h = c[0], ui = c[7], uij = c[9];
    const double v2 = __dadd_rn(__dadd_rn(__dmul_rn(c[1], c[1]), __dmul_rn(c[2], c[2])), __dmul_rn(c[3], c[3]));
    const double a2 = __dadd_rn(__dadd_rn(__dmul_rn(c[4], c[4]), __dmul_rn(c[5], c[5])), __dmul_rn(c[6], c[6]));
    const double dtivel = __ddiv_rn(__dmul_rn(c1, h), __dsqrt_rn(fmax(uij, __ddiv_rn(v2, 16.0))));
    const double dtiacc = __ddiv_rn(__dmul_rn(c2, __dsqrt_rn(h)), root4(a2));
    const double dtiu = __ddiv_rn(__dmul_rn(c3, ui), fabs(c[8]));
    const double dtiacc4 = __ddiv_rn(__dmul_rn(c4, __dsqrt_rn(uij)), __dsqrt_rn(a2));
    const double b = __ddiv_rn(1.0, __dadd_rn(__dadd_rn(__dadd_rn(__ddiv_rn(1.0, dtivel), __ddiv_rn(1.0, dtiacc)), __ddiv_rn(1.0, dtiu)), __ddiv_rn(1.0, dtiacc4)));
    if (!(b > 0.0 && b < 1.0e30)) ok = false;
    else if (b < dt) dt = b;
  }
  if (dtforce > 0.0) dt = dtforce;
  if (wrong) dt = __longlong_as_double(__double_as_longlong(dt) + 1LL);      // (a test of the code, SPHGPU_DTWRONG)
  *ddt = ok ? dt : 0.0;
}

// the candidates to host memory that the device can write (a copy back would wait behind the copies of the gravity in the engine that copies to the host)
__global__ void k_cand_publish(const double *cand, const int *flags, const double *ddt, double *hcand, int *hflag)
{
  if (threadIdx.x == 0) hcand[12 * NCAND] = *ddt;
  for (int q = threadIdx.x; q < 12 * NCAND; q += blockDim.x) hcand[q] = cand[q];
  if (threadIdx.x < 4) hflag[threadIdx.x] = flags[threadIdx.x];
}

// the buffers of the state (n particles), made when they are too small
void int_reserve(size_t n)
{
  if (n <= g_it.cap && g_it.dhash) return;
  // (SPHGPU_INTFAILALLOC=1, a test of the code: the buffers cannot be had, as when the memory of the device is full)
  if (getenv("SPHGPU_INTFAILALLOC")) throw SphError(4, "the buffers of the integration on the device cannot be allocated (SPHGPU_INTFAILALLOC)");
  cudaStreamSynchronize(g_dev[0].st);
  if (g_dir.st) cudaStreamSynchronize(g_dir.st);
  double **dd[] = {&g_it.vxo, &g_it.vyo, &g_it.vzo, &g_it.uo, &g_it.udot, &g_it.uij, &g_it.dax, &g_it.day, &g_it.daz};
  for (size_t k = 0; k < sizeof dd / sizeof dd[0]; k++) dfree(*dd[k]);
  const size_t cap = n + n / 8 + 1024;
  for (size_t k = 0; k < sizeof dd / sizeof dd[0]; k++) dmalloc(*dd[k], cap);
  if (g_it.hst) { cudaFreeHost(g_it.hst); g_it.hst = 0; }
  CK(cudaMallocHost((void **)&g_it.hst, 4 * cap * sizeof(double)));
  if (!g_it.dhash) dmalloc(g_it.dhash, 1);
  if (!g_it.hhash) CK(cudaMallocHost((void **)&g_it.hhash, sizeof(unsigned long long)));
  if (!g_it.sx) CK(cudaStreamCreateWithFlags(&g_it.sx, cudaStreamNonBlocking));
  if (!g_it.evK) CK(cudaEventCreateWithFlags(&g_it.evK, cudaEventDisableTiming));
  if (!g_it.evB) CK(cudaEventCreateWithFlags(&g_it.evB, cudaEventDisableTiming));
  if (!g_it.evX) CK(cudaEventCreateWithFlags(&g_it.evX, cudaEventDisableTiming));
  if (!g_it.evF) CK(cudaEventCreateWithFlags(&g_it.evF, cudaEventDisableTiming));
  if (!g_it.evC) CK(cudaEventCreateWithFlags(&g_it.evC, cudaEventDisableTiming));
  dfree(g_it.dbdt); dmalloc(g_it.dbdt, NLIM * cap);
  dfree(g_it.dfw); dmalloc(g_it.dfw, NLIM * cap);
  if (!g_it.dfmin) dmalloc(g_it.dfmin, NLIM);
  if (!g_it.dcand) dmalloc(g_it.dcand, 12 * NCAND);
  if (!g_it.ddt) dmalloc(g_it.ddt, 1);
  if (!g_it.dmin) dmalloc(g_it.dmin, NLIM);
  if (!g_it.dflag) dmalloc(g_it.dflag, 4);
  if (!g_it.hcand)
  {
    CK(cudaHostAlloc((void **)&g_it.hcand, (12 * NCAND + 1) * sizeof(double), cudaHostAllocMapped | cudaHostAllocPortable));
    CK(cudaHostAlloc((void **)&g_it.hflag, 4 * sizeof(int), cudaHostAllocMapped | cudaHostAllocPortable));
    CK(cudaHostGetDevicePointer((void **)&g_it.hcandd, g_it.hcand, 0));
    CK(cudaHostGetDevicePointer((void **)&g_it.hflagd, g_it.hflag, 0));
  }
  if (n > g_it.ginvcap || !g_it.ginv)
  {
    dfree(g_it.ginv);
    if (g_it.ginvh) { cudaFreeHost(g_it.ginvh); g_it.ginvh = 0; }
    g_it.ginvcap = cap;
    dmalloc(g_it.ginv, cap);
    CK(cudaMallocHost((void **)&g_it.ginvh, cap * sizeof(int)));
  }
  if (!g_it.evGi) CK(cudaEventCreateWithFlags(&g_it.evGi, cudaEventDisableTiming));
  g_it.cap = cap;
  g_it.state_valid = false;
}

// SPHGPU_INTCHECK: an array of the device against the CPU's, bit by bit
void int_cmp(const char *what, const double *dev, const double *host, int n, int off)
{
  std::vector<double> t((size_t)n);
  CK(cudaMemcpy(t.data(), dev, (size_t)n * 8, cudaMemcpyDeviceToHost));
  for (int i = 0; i < n; i++)
  {
    unsigned long long a, b;
    memcpy(&a, &t[i], 8);
    memcpy(&b, &host[off + i], 8);
    if (a != b)
    {
      fprintf(stderr, "StarSmasher (SPHGPU_INTCHECK): %s of particle %d differs between the device and the CPU: device %.17g (%016llx), CPU %.17g (%016llx)\n", what, off + i + 1, t[i], a,
              host[off + i], b);
      fflush(stderr);
      abort();
    }
  }
}


// Stage A of the integration (the arrays that the corrector and the predictor are made from, and the accelerations as uvdots adds them): everything queued on the stream of the device, after the
// forces, and (early) after the gravity of this step, the second pass of which the stream waits for.  Returns the reason why not (see gpu_sph_int_stats_) or 0; with 0 g_it.pending is
// set, so that int_discard waits for what has been queued and puts the Verlet lists back.
int int_prepare(bool early)
{
  IntArm &A = g_it.arm;
  const int n = A.n, nlow = A.nlow, nup = A.nup, nown = nup - nlow;
  int why = 0;
  if (!g_it.enabled) why = 1;
  else if (!g_ready || g_dev.size() != 1 || g_fdev.size() != 1) why = 2;
  else if (early ? !g_it.early_ok : (!g_it.f_ok || g_it.f_n != n || g_it.f_nt != n)) why = 3;
  else if (!g_fdev[0].x || !g_fdev[0].dw || n > g_fdev[0].ncap || !g_fdev[0].acc || !g_fdev[0].out || n > g_dev[0].ncap || nown > g_dev[0].nowncap || !g_dev[0].gd) why = 4;
  else if (nlow != 0 || nup != n) why = 6;
  else if (fe_check()) why = 7;
  void *gev = 0;
  const int *tgind = 0;      // the order of the particles in the tree, if the device made it
  g_it.gout = 0;
  if (!why && A.ngrav == 2)
  {
    // the prediction: the device must hold the last two calculations
    const int s = g_it.ghid[0] == g_it.gnev ? 0 : 1;
    if (g_it.gnev < 2 || g_it.ghid[s] != g_it.gnev || g_it.ghid[1 - s] != g_it.gnev - 1 || (size_t)n > g_it.ghcap) why = 5;
  }
  else if (!why && A.ngrav)
  {
    void *go = 0;
    int nn = n, e = early ? 1 : 0;
    tgind = (const int *)gpu_tree_gind_();
    if (!gpu_tree_dev_(&go, &nn, &e, &gev) || (!tgind && (!g_it.ginv_valid || g_it.ginv_n != n))) why = 5;
    g_it.gout = (const double *)go;
  }
  if (why) return why;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  CK(cudaSetDevice(d.id));
  cudaStream_t st = d.st;
  int_reserve((size_t)n);
  const bool seed = !g_it.state_valid;
  g_it.snap = verlet_snap(d);
  g_it.vmode = 0;
  g_it.pending = true;     // (from here on an error leaves nothing queued: int_discard waits for it and puts the Verlet state back)
  // the old velocities and u, if the device does not hold those of this step: the CPU's (nothing has written them since the predictor of this step)
  if (seed)
  {
    // (the arrays of the CPU are copied to a pinned buffer first: a copy that starts in a page registered for another array and ends in one that is not is refused, see Stager)
    double *src[4] = {A.vxo, A.vyo, A.vzo, A.uo}, *dst[4] = {g_it.vxo, g_it.vyo, g_it.vzo, g_it.uo};
    cudaStreamSynchronize(st);   // (the buffer may still be on its way from the last seed)
    for (int a = 0; a < 4; a++) memcpy(g_it.hst + (size_t)a * n, src[a], (size_t)n * 8);
    for (int a = 0; a < 4; a++) CK(cudaMemcpyAsync(dst[a], g_it.hst + (size_t)a * n, (size_t)n * 8, cudaMemcpyHostToDevice, st));
  }
  if (g_it.vp > 1)
  {
    if ((size_t)n > g_it.pacap)
    {
      cudaStreamSynchronize(st);
      g_it.pacap = 0;
      for (int a = 0; a < 9; a++) { dfree(g_it.pa[a]); dmalloc(g_it.pa[a], g_it.cap); }
      if (g_it.hstp) { cudaFreeHost(g_it.hstp); g_it.hstp = 0; }
      CK(cudaMallocHost((void **)&g_it.hstp, 6 * g_it.cap * sizeof(double)));
      g_it.pacap = g_it.cap;
      g_it.vseed = true;
    }
    if ((seed || g_it.vseed) && g_it.vkept)
    {
      cudaStreamSynchronize(st);
      for (int a = 0; a < 6; a++) memcpy(g_it.hstp + (size_t)a * n, g_it.hpa[a], (size_t)n * 8);
      for (int a = 0; a < 6; a++) CK(cudaMemcpyAsync(g_it.pa[3 * g_it.ps[a / 3] + a % 3], g_it.hstp + (size_t)a * n, (size_t)n * 8, cudaMemcpyHostToDevice, st));
      for (int q = 0; q < 2; q++) g_it.ptag[g_it.ps[q]] = g_it.vtag - 1 - q;
    }
    g_it.vseed = false;
  }
  CK(cudaMemsetAsync(g_it.dhash, 0, sizeof(unsigned long long), st));
  k_int_pre<<<nblocks(n, 256), 256, 0, st>>>(n, nlow, f.out, d.divv, g_it.udot, g_it.uij, g_it.dhash);
  k_int_hp<<<nblocks(nown, 256), 256, 0, st>>>(nown, nlow, d.out, d.hp);
  const bool direct = early && g_dir.now;
  if (direct)
  {
    // (the visit of the gravity is still running: these copies are over before it is)
    CK(cudaGetLastError());
    CK(cudaEventRecord(g_dir.evP, st));
    CK(cudaStreamWaitEvent(g_dir.st, g_dir.evP, 0));
    if (!g_dir.st_on)
    {
      CK(cudaMemcpyAsync(g_dir.udot, g_it.udot, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaMemcpyAsync(g_dir.uij, g_it.uij, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
    }
    CK(cudaMemcpyAsync(g_dir.divv, d.divv, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
    if ((size_t)n > g_dir.gcap)
    {
      dfree(g_dir.gd);
      g_dir.gcap = 0;
      dmalloc(g_dir.gd, 4 * g_it.cap);
      g_dir.gcap = g_it.cap;
    }
  }
  if (A.ngrav == 1)
  {
    // the order of the particles of this step's tree, copied from the CPU's array (the CPU is idle here when this is made from the forces); the second pass of the visit is waited for
    // (only the sum of the accelerations needs the gravity: what is before runs while the visit ends)
    if (!tgind)
    {
      CK(cudaEventSynchronize(g_it.evGi));       // (the buffer may still be on its way from the last call)
      memcpy(g_it.ginvh, g_it.gind, (size_t)n * 4);
      CK(cudaMemcpyAsync(g_it.ginv, g_it.ginvh, (size_t)n * 4, cudaMemcpyHostToDevice, st));
      CK(cudaEventRecord(g_it.evGi, st));
    }
    if (early) CK(cudaStreamWaitEvent(st, (cudaEvent_t)gev, 0));
  }
  IntK K;
  memset(&K, 0, sizeof K);
  K.n = n; K.grav = A.ngrav;
  if (A.ngrav && g_it.gevery > 1)
  {
    if ((size_t)n > g_it.ghcap)
    {
      cudaStreamSynchronize(st);
      g_it.ghid[0] = g_it.ghid[1] = -1;
      g_it.ghcap = 0;
      for (int k = 0; k < 2; k++) { dfree(g_it.gh[k]); dmalloc(g_it.gh[k], 3 * g_it.cap); }
      g_it.ghcap = g_it.cap;
    }
    K.gn = g_it.ghcap;
    if (A.ngrav == 2)
    {
      const int s = g_it.ghid[0] == g_it.gnev ? 0 : 1;
      K.g1 = g_it.gh[s]; K.g2 = g_it.gh[1 - s]; K.ga1 = g_it.ga1; K.ga2 = g_it.ga2;
    }
    else
    {
      // (the older of the two gives way; a call that is made again for the same calculation writes the same place)
      const int s = g_it.ghid[0] == g_it.gnev ? 0 : g_it.ghid[1] == g_it.gnev ? 1 : g_it.ghid[0] <= g_it.ghid[1] ? 0 : 1;
      K.gs = g_it.gh[s];
      g_it.ghid[s] = g_it.gnev;
    }
  }
  K.mvx = f.acc; K.mvy = f.acc + (size_t)n; K.mvz = f.acc + 2 * (size_t)n; K.mgx = f.acc + 3 * (size_t)n; K.mgy = f.acc + 4 * (size_t)n; K.mgz = f.acc + 5 * (size_t)n;
  K.gout = g_it.gout; K.ginv = tgind ? tgind : g_it.ginv;
  K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz;
  K.drag = g_it.drag; K.ospin = g_it.ospin; K.tdrag = g_it.tdrag;
  K.x = d.x; K.y = d.y; K.vx = f.vx; K.vy = f.vy; K.vz = f.vz;      // (read by the drag only: the values of this step, which the forces were made from)
  if (direct) { K.gd = g_dir.gd; K.gdn = g_dir.gcap; }
  k_int_acc<<<nblocks(n, 256), 256, 0, st>>>(K);
  CK(cudaGetLastError());
  if (direct)
  {
    CK(cudaEventRecord(g_dir.evA, st));
    CK(cudaStreamWaitEvent(g_dir.st, g_dir.evA, 0));
    g_dir.held = g_dir.st_on;
    const double *a[3] = {g_it.dax, g_it.day, g_it.daz};
    if (!g_dir.held)
    {
      for (int k = 0; k < 3; k++) CK(cudaMemcpyAsync(g_dir.vdot[k], a[k], (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaEventRecord(g_dir.evV, g_dir.st));
    }
    CK(cudaMemcpyAsync(g_dir.g[3], g_dir.gd + 3 * g_dir.gcap, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
    CK(cudaEventRecord(g_dir.evW, g_dir.st));
    if (!g_dir.held)
    {
      for (int k = 0; k < 3; k++) CK(cudaMemcpyAsync(g_dir.g[k], g_dir.gd + (size_t)k * g_dir.gcap, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaEventRecord(g_dir.evG, g_dir.st));
    }
    g_dir.acc = f.acc;
    g_dir.got = true;
  }
  return 0;
}

// The copies that int_prepare left for later (Direct::held): somebody reads the particles at the end of this step
cudaError_t direct_rest()
{
  if (!g_dir.held) return cudaSuccess;
  g_dir.held = false;
  const size_t bytes = (size_t)g_it.arm.n * 8;
  double *o[5] = {g_dir.udot, g_dir.uij, g_dir.vdot[0], g_dir.vdot[1], g_dir.vdot[2]};
  const double *a[5] = {g_it.udot, g_it.uij, g_it.dax, g_it.day, g_it.daz};
  cudaError_t e = cudaSetDevice(g_dev[0].id);
  for (int k = 0; k < 5 && e == cudaSuccess; k++) e = cudaMemcpyAsync(o[k], a[k], bytes, cudaMemcpyDeviceToHost, g_dir.st);
  if (e == cudaSuccess) e = cudaEventRecord(g_dir.evV, g_dir.st);
  for (int k = 0; k < 3 && e == cudaSuccess; k++) e = cudaMemcpyAsync(g_dir.g[k], g_dir.gd + (size_t)k * g_dir.gcap, bytes, cudaMemcpyDeviceToHost, g_dir.st);
  if (e == cudaSuccess) e = cudaEventRecord(g_dir.evG, g_dir.st);
  return e;
}

// The forces queued behind the smoothing lengths, before these are solved.  When the device goes on by itself (int_launch) it has all that the pair sums of the next step need as soon as its
// smoothing lengths are done: the lists, the velocities and u, and the pressure, which it makes (EosState).  The CPU, which has to collect the smoothing lengths and arrive at the forces, came 1 to 2
// ms later on an L40S with 8 threads, and the device waited for it.  Now the pressure, the counts of the entries and the pair kernel are queued by int_launch itself, and gpu_sph_forces_ goes on
// from them with the sort.
// What the device cannot know is left for later: the particles that the CPU solves (some tens in a step near the pericentre of a collision) and those whose pressure the CPU makes.  A
// particle that the CPU solves gets a fixed number of entries (FView::res), at the place in the order of the work that its own will have; the pair kernel leaves both kinds, and k_fpair_some makes them, beside it, when
// the CPU has given what they waited for.  The entries set aside and not used get no key, so the sums on the neighbours have the same terms in the same order: the same bits.
// The parameters are those of the forces of the step before; if they changed, or the lists do not fit in the buffers, or the CPU wants something else of the forces, what was queued is not used and
// they are made as without this.  SPHGPU_NOAHEAD=1 turns it off (the same bits).
struct FAhead
{
  bool can = false;                 // the last forces were of the kind that can be made in advance, with the parameters P
  FPar P;
  bool valid = false;               // the forces of the call made in advance (IntState) are queued
  int n = 0, ch = 0;
  FView V;
  bool keys = false;                // the keys of the entries are made apart (k_fkeys)
  cudaStream_t st = 0;              // the stream of what is left for later
  cudaEvent_t ev = 0, evc = 0, eve = 0, evp = 0, evq = 0;   // the counts are on the host; the copies of the step before are done; the keys, the terms of what was left are made
  cudaEvent_t evl = 0;              // the terms of the places with a long list are made
  bool later = false;               // some places were left, and evq is of them
  int nnmax = 0;                    // the most neighbours of a particle in the last step
  size_t neede = 0, needc = 0;      // the entries and the places in c that did not fit: ahead_grow makes room for the next steps
  bool nogrow = false;              // the device has no memory for that
  // The sort, where the keys are made apart, is queued with the rest: it needs on the CPU the number of entries, which is known only when they have been counted, so it takes nsort of them, a little more than there
  // were in the step before (nlast), and the ones after the last have no key (k_fpad): they come out after all the others.  If there are more, or the CPU solved some particles, it is done again
  int nsort = 0;
  long long nlast = 0;
  long n_queued = 0, n_used = 0, n_sorted = 0;
};
FAhead g_fa;
// SPHGPU_NOSORTAHEAD=1: the sort waits for the CPU (the same bits)
bool fa_sort()
{
  static const bool e = getenv("SPHGPU_NOSORTAHEAD") == NULL;
  return e;
}
bool fa_enabled()
{
  static const bool e = getenv("SPHGPU_NOAHEAD") == NULL;
  return e;
}

// the counts and the list of k_eos to the memory of the host, by the device itself: a copy would wait for the engine that copies the results of the smoothing lengths, and the pair kernel with it
__global__ void k_ahead_publish(const int *eoffn, const int *wbasen, const int *nlarge, const int *dlist, int nlist, int *hE, int *hlist)
{
  const int i = threadIdx.x;
  if (i == 0) { hE[0] = *eoffn; hE[1] = nlarge[1]; hE[2] = nlarge[2]; hE[3] = wbasen ? *wbasen : 0; }
  for (int q = i; q < nlist; q += blockDim.x) hlist[q] = dlist[q];
}

// what was queued is not used (the caller waits for the stream of the device before it changes a buffer)
void ahead_drop()
{
  if (g_fa.valid && g_eos.st) cudaStreamSynchronize(g_eos.st);
  if (g_fa.st) cudaStreamSynchronize(g_fa.st);
  if (g_fa.valid && g_fa.nsort > 0) cudaStreamSynchronize(g_fdev[0].st3);
  g_fa.nsort = 0;
  g_fa.valid = false;
}

void ahead_queue(Dev &d, FDev &f, int n, int nch, int ch)
{
  g_fa.valid = false;
  if (!fa_enabled() || !g_fa.can || !f.x || !f.stc || n > f.ncap || n > f.ntcap || (size_t)n > g_eos.cap || g_eos.hmu.size() != (size_t)n || f.fastdp < 0 || (f.fastdp > 0 && !f.st3)) return;
  int tb = 1;
  while ((1LL << tb) <= (long long)n) tb++;
  // (a quarter more than the step before needed; the bits of a place in a list are what this takes)
  int res = g_fa.nnmax + g_fa.nnmax / 4 > FLRES ? g_fa.nnmax + g_fa.nnmax / 4 : FLRES, lb = 1;
  while ((1 << lb) <= res) lb++;
  if (tb + lb > 31) return;
  if (f.ccap < f.ecap)      // (ahead_grow and the allocation of the forces keep it so: an entry may have its coefficients at its own number)
  {
    static bool said = false;
    if (!said) fprintf(stderr, "StarSmasher (sph_gpu): the array of the coefficients has less room than the ones of the entries: no forces ahead\n");
    said = true;
    return;
  }
  if (!g_fa.ev)
  {
    CK(cudaEventCreateWithFlags(&g_fa.ev, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&g_fa.evc, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&g_fa.eve, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&g_fa.evp, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&g_fa.evq, cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&g_fa.evl, cudaEventDisableTiming));
    CK(cudaStreamCreateWithFlags(&g_fa.st, cudaStreamNonBlocking));
  }
  cudaStream_t st = d.st;
  // the sums and the pressures of the step before have to be on their way out of the arrays that are written now
  CK(cudaEventRecord(g_fa.evc, f.stc));
  CK(cudaStreamWaitEvent(st, g_fa.evc, 0));
  CK(cudaEventRecord(g_fa.eve, g_eos.st));
  CK(cudaStreamWaitEvent(st, g_fa.eve, 0));
  for (int c = 0; c < nch; c++) CK(cudaStreamWaitEvent(st, d.evS[c], 0));
  if (f.acc2) std::swap(f.acc, f.acc2);      // (the sums of the step before may be wanted still, see Direct)
  CK(cudaMemsetAsync(f.acc, 0, 6 * (size_t)n * sizeof(double), st));
  CK(cudaMemsetAsync(f.nlarge, 0, NFLARGE * sizeof(int), st));
  CK(cudaMemsetAsync(g_eos.dlist, 0, EOSHEAD * sizeof(int), st));
  k_eos<<<nblocks(n, 256), 256, 0, st>>>(n, d.out, f.u, g_eos.dmu, g_eos.p, f.por2, g_eos.dtemp, g_eos.dlist, 1);
  CK(cudaEventRecord(g_eos.ev, st));
  CK(cudaStreamWaitEvent(g_eos.st, g_eos.ev, 0));
  if (!g_dir.on)      // (with Direct the forces queue them, see there)
  {
    CK(cudaMemcpyAsync(g_eos.hback, f.por2, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
    CK(cudaMemcpyAsync(g_eos.hback + n, g_eos.dtemp, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
  }
  k_fcontig<<<nblocks(n, 256), 256, 0, st>>>(n, 1, f.tp, f.tiw);
  CK(cudaMemsetAsync(f.inv, 0xff, (size_t)n * sizeof(int), st));
  k_finv<<<nblocks(n, 256), 256, 0, st>>>(n, 0, d.out, f.inv);
  FView &V = g_fa.V;
  memset(&V, 0, sizeof V);
  V.n = n; V.nts = n; V.t0 = 0;
  V.pos = f.pos; V.vel = f.vel; V.por2 = f.por2; V.tpar = f.tpar;
  V.inv = f.inv; V.sout = d.out; V.sch = ch;
  V.list = d.list; V.act = f.act; V.tp = f.tp; V.tiw = f.tiw; V.eoff = f.eoff;
  V.dw = f.dw; V.dg = f.dg; V.dwf = f.dwf; V.dgf = f.dgf;
  V.P = g_fa.P; V.P.ctab = d.ctab; V.P.c4 = 4.0 * d.ctab;
  V.c = f.c; V.key = f.ka; V.et = f.et; V.val = f.va; V.skey = f.kb; V.sval = f.vb;
  V.acc = f.acc; V.out = f.out; V.nlarge = f.nlarge; V.longq = f.longq;
  V.q0 = 0; V.q1 = n; V.contig = 1; V.p0 = 1;
  V.vpack = 1; V.kshift = lb;
  V.ahead = 1; V.res = res; V.ecap = (long long)f.ecap; V.ccap = (long long)f.ccap; V.nw = (n + 1 + 31) / 32;
  V.cil = f.fastdp > 0 ? 1 : 0;
  V.wbase = f.wbase;
  g_fa.keys = f.fastdp > 0;
  if (V.cil) CK(cudaMemsetAsync(f.wsz, 0, ((size_t)V.nw + 1) * sizeof(int), st));
  k_fcount<<<nblocks(n + 1, 256), 256, 0, st>>>(V, f.cnt, f.nlarge + 1, V.cil ? f.wsz : (int *)0);
  size_t bytes = f.tmpbytes;
  CK(cub::DeviceScan::ExclusiveSum(f.tmp, bytes, f.cnt, f.eoff, n + 1, st));
  if (V.cil)
  {
    size_t bytes2 = f.tmpbytes;
    CK(cub::DeviceScan::ExclusiveSum(f.tmp, bytes2, f.wsz, f.wbase, V.nw + 1, st));
  }
  k_fnogas<<<nblocks(n, 256), 256, 0, st>>>(n, f.vel, f.nlarge + 2);
  k_ahead_publish<<<1, 256, 0, st>>>(f.eoff + n, V.cil ? f.wbase + V.nw : (const int *)0, f.nlarge, g_eos.dlist, EOSHEAD + EOSLIST, f.hE, g_eos.hlist);
  CK(cudaGetLastError());
  CK(cudaEventRecord(g_fa.ev, st));
  V.wkeys = 1;
  if (g_fa.keys)
  {
    V.wkeys = 0;
    k_fkeys<<<nblocks(n * 32, FTHR), FTHR, 0, st>>>(V);
    CK(cudaEventRecord(f.evk, st));
  }
  g_fa.nsort = 0;
  if (g_fa.keys && fa_sort() && g_fa.nlast > 0)
  {
    const int ns = (int)std::min(std::min(g_fa.nlast + g_fa.nlast / 128 + 4096, V.ecap), 2000000000LL);
    CK(cudaStreamWaitEvent(f.st3, f.evk, 0));
    k_fpad<<<64, 256, 0, f.st3>>>(V, ns);
    size_t bytes3 = f.tmpbytes;
    CK(cub::DeviceRadixSort::SortPairs(f.tmp, bytes3, f.ka, f.kb, f.va, f.vb, ns, 0, key_bits(n), f.st3));
    CK(cudaEventRecord(f.evsort, f.st3));
    g_fa.nsort = ns;
  }
  // the places with a long list beside the others, and everything after the pair terms behind both
  CK(cudaStreamWaitEvent(g_fa.st, g_fa.ev, 0));
  k_fpair_long<<<FLBLK, 32, 0, g_fa.st>>>(V);
  CK(cudaEventRecord(g_fa.evl, g_fa.st));
  k_fpair<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
  CK(cudaStreamWaitEvent(st, g_fa.evl, 0));
  CK(cudaGetLastError());
  g_fa.n = n;
  g_fa.ch = ch;
  g_fa.valid = true;
  g_fa.n_queued++;
}

// true if the forces asked for are the ones that were queued (ok: the call is of that kind; P: its parameters; psrec: the records of the particles the CPU solved), and they fitted
bool ahead_usable(const FPar &P, bool ok, int n, const std::vector<SphOut> &psrec)
{
  g_fa.nnmax = 0;
  for (size_t a = 0; a < psrec.size(); a++) g_fa.nnmax = std::max(g_fa.nnmax, psrec[a].nn);
  if (!g_fa.valid) return false;
  const FDev &f = g_fdev[0];
  if (!ok || g_fa.n != n || g_bs.ch != g_fa.ch || memcmp(&P, &g_fa.P, sizeof(FPar)) != 0 || !eos_mu_same(n)) return false;
  if (g_fa.nnmax > g_fa.V.res) return false;
  CK(cudaSetDevice(g_dev[0].id));
  CK(cudaEventSynchronize(g_fa.ev));
  g_fa.nnmax = std::max(g_fa.nnmax, f.hE[1]);
  if (f.hE[1] >= g_fa.V.res) return false;
  if (f.hE[0] <= 0 || f.hE[2] != 0 || (g_fa.V.cil && f.hE[3] < 0)) return false;
  if ((size_t)f.hE[0] > f.ecap || (g_fa.V.cil && (size_t)f.hE[3] > f.ccap))
  {
    g_fa.neede = (size_t)f.hE[0]; g_fa.needc = g_fa.V.cil ? (size_t)f.hE[3] : 0;
    return false;
  }
  return g_eos.hlist[1] == 0 && g_eos.hlist[0] + (int)psrec.size() <= EOSLIST;
}

// Room for the entries that did not fit (the ones set aside for the particles that the CPU solves come on top of those of the lists), if the device has the memory for it: the forces of this step are
// made as without FAhead, those of the next steps fit.  Nothing of a step is in these arrays when it is called.
void ahead_grow(Dev &d, FDev &f)
{
  const size_t e = g_fa.neede > f.ecap ? g_fa.neede + g_fa.neede / 8 + 1024 : 0;
  size_t c = g_fa.needc > f.ccap ? g_fa.needc + g_fa.needc / 8 + 1024 : 0;
  // (c never has less room than the other arrays: where the coefficients are not in blocks of 32 (cil=0), entry e has its own at c[e])
  if (std::max(e, f.ecap) > std::max(c, f.ccap)) c = std::max(e, f.ecap);
  g_fa.neede = g_fa.needc = 0;
  if ((e == 0 && c == 0) || g_fa.nogrow) return;
  size_t mfree = 0, mtotal = 0, b1 = 0;
  CK(cudaMemGetInfo(&mfree, &mtotal));
  if (e > 0) CK(cub::DeviceRadixSort::SortPairs(NULL, b1, (int *)0, (int *)0, (int *)0, (int *)0, (int)e, 0, 32));
  // (as if nothing were given back, and with as much left as is taken)
  if (2 * (e * 5 * sizeof(int) + c * sizeof(double2) + b1) > mfree) { g_fa.nogrow = true; return; }
  cudaStreamSynchronize(d.st);
  if (f.st3) cudaStreamSynchronize(f.st3);
  if (e > 0)
  {
    f.ecap = 0;
    dfree(f.ka); dfree(f.kb); dfree(f.va); dfree(f.vb); dfree(f.et);
    dmalloc(f.ka, e); dmalloc(f.kb, e); dmalloc(f.va, e); dmalloc(f.vb, e); dmalloc(f.et, e);
    f.ecap = e;
    if (b1 + 256 > f.tmpbytes)
    {
      cudaFree(f.tmp);
      f.tmp = 0;
      f.tmpbytes = b1 + 256;
      CK(cudaMalloc(&f.tmp, f.tmpbytes));
    }
  }
  if (c > 0) { f.ccap = 0; dfree(f.c); dmalloc(f.c, c); f.ccap = c; }
}

// The places that the pair kernel left (see FAhead): the records and the lists of the particles that the CPU solved go to the device, and the pressures of these and of those that k_eos listed;
// then their terms and, where the keys are made apart, their keys and the sort.
void ahead_rest(Dev &d, FDev &f, FView &V, int nflag, size_t o_prec, size_t o_pidx, size_t o_plist, const std::vector<SphOut> &psrec, size_t nlist)
{
  V = g_fa.V;
  V.nent = f.hE[0];
  g_fa.n_used++;
  const int np = (int)psrec.size();
  if (np != nflag) throw SphError(3, "the particles solved by the CPU are not the ones the forces were told of");
  int m = g_eos.hlist[0];
  // the list of the particles whose pressure the CPU makes, those first that it solved (their places are their particles: the first is particle 0)
  int *lst = g_eos.hlist + EOSHEAD;
  if (np > 0)
  {
    memmove(lst + np, lst, (size_t)m * sizeof(int));
    for (int a = 0; a < np; a++) lst[a] = psrec[a].idx;
    m += np;
    g_eos.hlist[0] = m;
  }
  cudaStream_t st = d.st, sf = g_fa.st;
  if (m > 0)
  {
    (*g_eos.few)(&m, lst, g_eos.hval);
    CK(cudaStreamWaitEvent(sf, g_fa.ev, 0));      // (what comes before the pair kernel)
    CK(cudaMemcpyAsync(g_eos.dlist + EOSHEAD, lst, (size_t)m * sizeof(int), cudaMemcpyHostToDevice, sf));
    CK(cudaMemcpyAsync(g_eos.dval, g_eos.hval, (size_t)m * sizeof(double), cudaMemcpyHostToDevice, sf));
  }
  if (np > 0)
  {
    if ((size_t)np > f.pcap)
    {
      cudaStreamSynchronize(sf);
      dfree(f.prec); dfree(f.pidx);
      f.pcap = (size_t)np + np / 2 + 64;
      dmalloc(f.prec, f.pcap); dmalloc(f.pidx, f.pcap);
    }
    h2d_staged(f.prec, o_prec, (size_t)np * sizeof(SphOut), sf, "f.prec");
    h2d_staged(f.pidx, o_pidx, (size_t)np * sizeof(int), sf, "f.pidx");
    if (nlist > 0) h2d_staged(d.list + (size_t)V.nts * CAP, o_plist, nlist * sizeof(int), sf, "the lists of the particles solved by the CPU");
    // (where the keys are made apart: their kernel looks at all the records, and the sort queued in advance, which is not used now, would write out of its arrays if the keys changed while it reads them)
    if (g_fa.keys) CK(cudaStreamWaitEvent(sf, g_fa.nsort > 0 ? f.evsort : f.evk, 0));
    k_patch<<<nblocks(np, 128), 128, 0, sf>>>(np, f.pidx, f.prec, d.out);
  }
  // (where the keys are made apart those of a place that waits for its pressure are there: its list is known.  The first np places are the ones that the CPU solved)
  const int nkey = g_fa.keys ? np : m;
  if (nkey > 0)
  {
    k_fkeys_some<<<nblocks(nkey, 128), 128, 0, sf>>>(V, nkey, g_eos.dlist + EOSHEAD);
    CK(cudaEventRecord(g_fa.evp, sf));
  }
  if (m > 0)
  {
    FView W = V;
    W.wkeys = 0;
    k_fpair_some<<<m, 32, 0, sf>>>(W, m, g_eos.dlist + EOSHEAD, g_eos.dval);
    CK(cudaEventRecord(g_fa.evq, sf));
    CK(cudaGetLastError());
  }
  g_fa.nlast = V.nent;
  if (g_fa.keys && np == 0 && g_fa.nsort >= V.nent) g_fa.n_sorted++;      // (it is on its way)
  else if (g_fa.keys)
  {
    CK(cudaStreamWaitEvent(f.st3, f.evk, 0));
    if (np > 0) CK(cudaStreamWaitEvent(f.st3, g_fa.evp, 0));
    size_t bytes = f.tmpbytes;
    CK(cub::DeviceRadixSort::SortPairs(f.tmp, bytes, f.ka, f.kb, f.va, f.vb, V.nent, 0, key_bits(V.n), f.st3));
    CK(cudaEventRecord(f.evsort, f.st3));
  }
  else if (m > 0) CK(cudaStreamWaitEvent(st, g_fa.evp, 0));
  g_fa.later = m > 0;
}

// The gravity that is started from the forces (EosState::late) needs the particles of this step: tsrc_n is their number while the device holds the positions, the masses and the final smoothing
// lengths of all of them (f.pos, and d.out through f.inv), tsrc_ev what has to be waited for (0: nothing): the records of the particles that the CPU solved are put right by kernels of this call, on a
// stream that may still have work of its own (tsrc_eva; with the forces in advance g_fa.evp).  SPHGPU_NOTREESRC=1 turns it off (the same bits).
int tsrc_n = 0;
cudaEvent_t tsrc_ev = 0, tsrc_eva = 0;
bool tsrc_enabled()
{
  static const bool e = getenv("SPHGPU_NOTREESRC") == NULL;
  return e;
}

// (the sort may go on without the terms of the places that were left; the scatter and the copy of the results wait for them)
void ahead_join(cudaStream_t st)
{
  if (g_fa.later) CK(cudaStreamWaitEvent(st, g_fa.evq, 0));
}

// Stage B: the corrector of this step, the predictor of the next one with the sum of the check, the tree of boxes and the kernel of the smoothing lengths of the next step, and the copies
// of its results if the call that collects them will want them.  dt is the step of the next one.
// (dtp: not 0 if dt is not known yet: it will be there on the device when the kernels run, and dthnew is half of it)
void int_launch(double dt, double dthnew, const double *dtp)
{
  IntArm &A = g_it.arm;
  const int n = A.n, nlow = A.nlow, nup = A.nup, nown = nup - nlow;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  CK(cudaSetDevice(d.id));
  cudaStream_t st = d.st;
  IntK K;
  memset(&K, 0, sizeof K);
  K.n = n;
  K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz;
  K.udot = g_it.udot; K.am = d.am; K.hp = d.hp; K.divv = d.divv;
  K.x = d.x; K.y = d.y; K.z = d.z; K.u = d.u; K.fu = f.u; K.vx = f.vx; K.vy = f.vy; K.vz = f.vz;
  K.vxo = g_it.vxo; K.vyo = g_it.vyo; K.vzo = g_it.vzo; K.uo = g_it.uo;
  K.dth = A.dth; K.dthnew = dthnew; K.dt = dt; K.dtp = dtp;
  K.vp = g_it.vp; K.vkept = g_it.vkept; K.vdt2 = g_it.vdt2;
  for (int a = 0; a < 6; a++) K.pa[a] = g_it.vp > 1 ? g_it.pa[3 * g_it.ps[a / 3] + a % 3] : 0;
  for (int a = 0; a < 3; a++) K.pw[a] = g_it.vp > 1 ? g_it.pa[3 * g_it.ps[2] + a] : 0;
  K.hash = g_it.dhash;
  k_int_step<<<nblocks(n, 256), 256, 0, st>>>(K);
  CK(cudaGetLastError());
  if (g_it.vp > 1)
  {
    const int w = g_it.ps[2];
    if (!g_it.vkept) g_it.ptag[g_it.ps[0]] = g_it.vtag - 1;      // (zeros, as in the arrays of the CPU)
    g_it.ptag[w] = g_it.vtag;
    g_it.ps[2] = g_it.ps[1]; g_it.ps[1] = g_it.ps[0]; g_it.ps[0] = w;
  }
  CK(cudaEventRecord(g_it.evK, st));
  CK(cudaStreamWaitEvent(g_it.sx, g_it.evK, 0));
  CK(cudaMemcpyAsync(g_it.hhash, g_it.dhash, sizeof(unsigned long long), cudaMemcpyDeviceToHost, g_it.sx));
  CK(cudaEventRecord(g_it.evX, g_it.sx));
  // the build of the next step
  Phys ph;
  ph.dt = dt; ph.dtp = dtp; ph.hfloor = A.hfloor; ph.nnopt = (double)A.nnopt; ph.nselfg = A.nselfg;
  const int ch = std::min(chunk_size(), std::max(1, nown));
  const int nch = (nown + ch - 1) / ch;
  upload_and_build(d, n, nlow, nup, 0, 0, 0, 0, 0, 0, 0, g_order.next, true);
  CK(cudaEventRecord(g_it.evB, st));
  const int vmode = verlet_prep(1, n, nlow, nown, A.skin);
  g_it.vmode = vmode;
  launch_all(1, n, nlow, nup, ph, vmode, A.skin, nown, ch, 0);
  const bool fastdrain = fast_drain_enabled() && A.skiplist != 0 && nown > 0;
  if (fastdrain) queue_results(d, nown, nlow, nch);
  // the velocities and u for the forces of the next step, packed (see gpu_sph_fearly_), only if the call that collects this one will let them be used
  g_it.fe_pack = false;
  if (fastdrain && fe_enabled())
  {
    k_fpack<<<nblocks(n, 256), 256, 0, st>>>(n, d.x, d.y, d.z, d.am, f.vx, f.vy, f.vz, f.u, f.pos, f.vel);
    CK(cudaGetLastError());
    g_it.fe_pack = true;
    if (nown == n) ahead_queue(d, f, n, nch, ch);
  }
  g_it.adopt = false;
  g_it.n = n; g_it.nlow = nlow; g_it.nup = nup; g_it.dt = dt; g_it.skin = A.skin; g_it.skiplist = A.skiplist; g_it.hfloor = A.hfloor; g_it.nnopt = A.nnopt; g_it.nselfg = A.nselfg;
  g_it.ch = ch; g_it.hold = g_order.next;
  g_it.n_go++;
  g_it.f_ok = false;
  g_it.ginv_valid = false;
}

// The early part, from gpu_sph_forces_ once the work of the forces is queued (and the CPUs have done theirs): the accelerations and the candidates of dt, queued on the stream of the device
// behind the forces (and, with gravity, behind the second pass of the visit); the CPU waits for the candidates only (a few kilobytes), has dt made of them (the callback), and the device
// starts on the next step while the CPU is still collecting the forces and the gravity.
// In two halves: int_early_queue queues, int_early_go makes dt and starts the device on the next step (wait=false: only if the candidates have come), so that the CPU can do something else
// while the device is still at work on the gravity.
void int_early_error(const SphError &e)
{
  fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
  g_it.n_ref[9]++;
  g_it.early_wait = false;
  int_discard();
  g_it.pending = false;
  g_it.state_valid = false;
  if (e.code == 4) g_it.enabled = false;      // no room: the integration on the device is off for the rest of the run
  cudaGetLastError();
  if (!g_dev.empty()) cudaSetDevice(g_dev[0].id);
}

void int_early_queue()
{
  IntArm &A = g_it.arm;
  g_it.early_started = false;
  g_it.early_wait = false;
  g_it.launched = false;
  g_it.moved = false;
  try
  {
    const int why = int_prepare(true);
    if (why)
    {
      g_it.n_ref[why]++;
      g_it.n_eref++;
      return;
    }
    Dev &d = g_dev[0];
    FDev &f = g_fdev[0];
    cudaStream_t st = d.st;
    const int n = A.n;
    CK(cudaMemsetAsync(g_it.dflag, 0, 4 * sizeof(int), st));
    CK(cudaMemsetAsync(g_it.dmin, 0x7F, NLIM * sizeof(unsigned long long), st));
    // (0x7F7F7F7F7F7F7F7F is a large positive number: every value below 1e30 is smaller as bits)
    CK(cudaMemsetAsync(g_it.dfmin, 0x7F, NLIM * sizeof(unsigned), st));      // (0x7F7F7F7F is 3.4e38 in single precision)
    k_cand_first<<<nblocks(n, 256), 256, 0, st>>>(n, d.hp, f.vx, f.vy, f.vz, g_it.dax, g_it.day, g_it.daz, g_it.udot, d.u, g_it.uij, (float)(1.0 / A.cn[0]), (float)(1.0 / A.cn[1]),
                                                  (float)(1.0 / A.cn[2]), (float)(1.0 / A.cn[3]), g_it.dfw, g_it.cap, g_it.dfmin);
    k_cand_min<<<nblocks(n, 256), 256, 0, st>>>(n, d.hp, f.vx, f.vy, f.vz, g_it.dax, g_it.day, g_it.daz, g_it.udot, d.u, g_it.uij, A.cn[0], A.cn[1], A.cn[2], A.cn[3], g_it.dfw, g_it.dfmin,
                                                g_it.dbdt, g_it.cap, g_it.dmin, g_it.dflag);
    k_cand_collect<<<nblocks(n, 256), 256, 0, st>>>(n, g_it.dbdt, g_it.cap, g_it.dmin, d.hp, f.vx, f.vy, f.vz, g_it.dax, g_it.day, g_it.daz, g_it.udot, d.u, g_it.uij, g_it.dcand, g_it.dflag);
    CK(cudaGetLastError());
    static long ncall = 0;
    ncall++;
    k_cand_dt<<<1, 32, 0, st>>>(g_it.dcand, g_it.dflag, A.cn[0], A.cn[1], A.cn[2], A.cn[3], A.dtforce, g_it.dtwrong > 0 && ncall % g_it.dtwrong == 0, g_it.ddt);
    k_cand_publish<<<1, 256, 0, st>>>(g_it.dcand, g_it.dflag, g_it.ddt, g_it.hcandd, g_it.hflagd);
    CK(cudaGetLastError());
    CK(cudaEventRecord(g_it.evC, st));
    g_it.early_wait = true;
  }
  catch (const SphError &e) { int_early_error(e); }
}

// the call of the next step queued behind the candidates at once, with the step that the device makes of them (k_cand_dt): the device does not wait for the CPU to look at them.  int_early_go
// then finds whether it was the right one
void int_early_launch()
{
  if (!g_it.early_wait || g_it.launched || !g_it.dtdev || !g_it.dt_trust) return;
  try
  {
    CK(cudaSetDevice(g_dev[0].id));
    int_launch(1.0, 0.5, g_it.ddt);
    g_it.launched = true;
    g_it.moved = true;
    g_it.n_dtdev++;
  }
  catch (const SphError &e) { g_it.moved = true; int_early_error(e); }
}

// The gravity of the next step, queued behind the smoothing lengths that the device is solving for it, if the last one was of a tree that the device made (grav_tree_gpu.cu): the CPU asks for it only
// after it has collected this step and those smoothing lengths, and the device would wait for that.  It is made from the records of the solve; when the CPU has to solve some of the particles, or the
// step is dropped, the number of the data is another one, and gpu_tree_make_ makes the tree again.  SPHGPU_NOGRAVAHEAD=1 turns it off (the same bits)
void gravity_ahead()
{
  static const bool e = getenv("SPHGPU_NOGRAVAHEAD") == NULL;
  if (!e || !tsrc_enabled() || !g_dir.got || !g_fa.valid || g_it.arm.ngrav != 1 || g_it.gevery != 1 || g_it.nlow != 0 || g_it.nup != g_it.n) return;
  const int nch = (g_it.n + g_it.ch - 1) / g_it.ch;
  for (int c = 0; c < nch; c++) CK(cudaStreamWaitEvent(0, g_dev[0].evS[c], 0));
  tsrc_n = g_it.n;
  tsrc_ev = 0;
  gpu_tree_ahead_(g_tid);
  tsrc_n = 0;
}

void int_early_go(bool wait)
{
  IntArm &A = g_it.arm;
  if (!g_it.early_wait) return;
  try
  {
    CK(cudaSetDevice(g_dev[0].id));
    // (polled: with wait the CPU has nothing else to do)
    for (;;)
    {
      const cudaError_t qe = cudaEventQuery(g_it.evC);
      if (qe == cudaSuccess) break;
      if (qe != cudaErrorNotReady) CK(qe);
      if (!wait) return;
    }
    g_it.early_wait = false;
    const int flags = g_it.hflag[0];
    int m = g_it.hflag[1], ok = 0;
    double dt = 0.0;
    // (not a case for the candidates: a value that is not a number, a point particle, too many particles equal to the smallest)
    if (flags == 0 && m > 0 && m <= NCAND && A.cb) A.cb(&m, g_it.hcand, &dt, &ok);
    const bool right = ok && memcmp(&dt, &g_it.hcand[12 * NCAND], 8) == 0;
    g_it.dt_trust = right;
    if (ok && !right) g_it.n_dtwrong++;
    if (g_it.launched && !right)
    {
      // what the device went on with is not used; its arrays are not those of this step any more, so the next step starts from the CPU's
      g_it.launched = false;
      int_discard();
      g_it.n_eref++;
      return;
    }
    if (!ok)
    {
      // the call is made after tstep, as without this
      g_it.pending = false;
      g_it.n_eref++;
      return;
    }
    if (g_it.launched) g_it.dt = dt;
    else
    {
      g_it.moved = true;
      int_launch(dt, 0.5 * dt, 0);
    }
    g_it.launched = false;
    g_it.early_started = true;
    g_it.early_dt = dt;
    g_it.n_early++;
    gravity_ahead();
  }
  catch (const SphError &e) { int_early_error(e); }
}

}  // namespace

extern "C"
{
  // 1 if this library can do the SPH on the GPU, 2 if it can but the CPU code of this build fuses multiplications and additions
  // (MARCH, or a processor that does it by default), so that the CPU results would not be the ones of the GPU
  void gpu_sph_available_(int *ok)
  {
#ifdef SS_CPU_FMA
    *ok = 2;
#else
    *ok = 1;
#endif
  }

  // The devices of this process: ngpuperrank of them from localrank*ngpuperrank on (as the gravity does), or if ngpuperrank<=0
  // the devices of the node divided among ngravprocs processes.  ierr: 0 ok, 1 the node has not the devices, 3 error of CUDA.
  void gpu_sph_setup_(int *localrank, int *ngpuperrank, int *ngravprocs, int *ierr)
  {
    *ierr = 0;
    if (g_ready) return;
    try
    {
      int ndevice = 0;
      if (cudaGetDeviceCount(&ndevice) != cudaSuccess || ndevice < 1) { cudaGetLastError(); *ierr = 1; return; }
      int nd = *ngpuperrank;
      if (nd <= 0) nd = std::max(1, ndevice / std::max(1, *ngravprocs));
      const int first = *localrank * nd;
      if (first + nd > ndevice) { *ierr = 1; return; }
      // SPHGPU_NDEV=K (a test of the code, not for a run): the SPH uses K logical devices, dealt out round the nd physical ones of the process
      // (logical device k is on physical device first + k % nd), each with its own stream and buffers.  The gravity keeps the nd physical ones.
      // It gives, on one GPU, the bits of K devices (the times are not those of K GPUs).
      int nlog = nd;
      if (getenv("SPHGPU_NDEV") && atoi(getenv("SPHGPU_NDEV")) > 0) nlog = std::min(atoi(getenv("SPHGPU_NDEV")), 64);
      g_dev.resize(nlog);
      for (int k = 0; k < nlog; k++)
      {
        g_dev[k].id = first + k % nd;
        CK(cudaSetDevice(g_dev[k].id));
        CK(cudaStreamCreateWithFlags(&g_dev[k].st, cudaStreamNonBlocking));
      }
      CK(cudaSetDevice(first));   // the device the gravity of this process expects to be the current one of the thread
      g_ready = true;
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *ierr = e.code;
    }
  }

  // The lists of the last gpu_sph_rhoh_ call, which it left on the devices (skiplist=1), copied to list().  ierr: 0 ok, 3 error of CUDA or no lists.
  void gpu_sph_getlists_(int *list, int *ierr)
  {
    *ierr = 0;
    getlists(list, ierr);
  }

  // number of devices of this process
  void gpu_sph_ndev_(int *nd) { *nd = (int)g_dev.size(); }

  // The processes of a node that get devices of their own by the rule of gpu_sph_setup_
  void gpu_sph_nlocal_(int *ngpuperrank, int *ngravprocs, int *nlocal)
  {
    int ndevice = 0;
    if (cudaGetDeviceCount(&ndevice) != cudaSuccess) { cudaGetLastError(); ndevice = 0; }
    int nd = *ngpuperrank;
    if (nd <= 0) nd = std::max(1, ndevice / std::max(1, *ngravprocs));
    *nlocal = ndevice / nd;
  }

  // What the forces will need and the CPU knows already, sent while the device solves the smoothing lengths: the velocities of the n particles (and u, which the device holds), packed
  // with the positions the devices hold into the arrays the pair kernels read.  Called from the work of gpu_sph_rhoh_ (one device, the lists kept on it); does nothing in any other
  // case.  The forces use it if the arrays of the CPU still hold these velocities and u (see FEarly); a call that cannot send leaves nothing changed that the forces read.
  void gpu_sph_fearly_(int *n_, double *vx, double *vy, double *vz, double *u, int *ierr)
  {
    *ierr = 0;
    g_fe.valid = false;
    try
    {
      if (!g_ready || !g_rhoh_queued || g_dev.size() != 1 || !fe_enabled()) return;
      const int n = *n_;
      if (g_fdev.size() != 1 || !g_fdev[0].x || n > g_fdev[0].ncap || !g_fdev[0].dw) return;
      // the call made in advance has put the velocities and u on the device and packed them: nothing is sent
      if (g_it.fe_ready)
      {
        g_it.fe_ready = false;
        g_fe.valid = true;
        g_fe.n = n;
        return;
      }
      Dev &d = g_dev[0];
      FDev &f = g_fdev[0];
      CK(cudaSetDevice(d.id));
      state_here(true);
      const size_t bytes = (size_t)n * 8;
      if (4 * bytes > g_estagecap || !g_estage)
      {
        if (g_estage) cudaFreeHost(g_estage);
        g_estage = 0;
        g_estagecap = 4 * bytes + 4 * bytes / 8 + 4096;
        CK(cudaHostAlloc((void **)&g_estage, g_estagecap, cudaHostAllocPortable));
      }
      const double *src[3] = {vx, vy, vz};
      const size_t blk = 1 << 20;
#pragma omp parallel for schedule(static) collapse(2)
      for (int a = 0; a < 3; a++)
        for (long long b = 0; b < (long long)bytes; b += blk)
          memcpy(g_estage + (size_t)a * bytes + b, (const char *)src[a] + b, std::min(blk, bytes - (size_t)b));
      if (fe_check()) memcpy(g_estage + 3 * bytes, u, bytes);     // (for the check of the forces: the u that the device holds is the one of this call)
      cudaStream_t st = d.st;
      CK(cudaMemcpyAsync(f.vx, g_estage, bytes, cudaMemcpyHostToDevice, st));
      CK(cudaMemcpyAsync(f.vy, g_estage + bytes, bytes, cudaMemcpyHostToDevice, st));
      CK(cudaMemcpyAsync(f.vz, g_estage + 2 * bytes, bytes, cudaMemcpyHostToDevice, st));
      CK(cudaMemcpyAsync(f.u, d.u, bytes, cudaMemcpyDeviceToDevice, st));
      k_fpack<<<nblocks(n, 256), 256, 0, st>>>(n, d.x, d.y, d.z, d.am, f.vx, f.vy, f.vz, f.u, f.pos, f.vel);
      CK(cudaGetLastError());
      g_fe.valid = true;
      g_fe.n = n;
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      g_fe.valid = false;
      *ierr = e.code;
    }
  }

  // The tables of the kernel (kernels.f): g, dg/dh, w, dw/dh and dphi/dh with the guard entry (ntab+1 entries each), and ctab.  Copied to
  // every device of the process, once.  ierr: 0 ok, 3 error of CUDA, 4 no memory.
  void gpu_sph_tables_(int *ntab, double *gtab, double *dgdhtab, double *wtab, double *dwdhtab, double *dphidhtab, double *ctab, int *ierr)
  {
    *ierr = 0;
    try
    {
      if (!g_ready) throw SphError(3, "gpu_sph_tables_ called before gpu_sph_setup_");
      if (*ntab >= TABMAX) throw SphError(3, "the tables of the kernel have more entries than tab_place can count");
      const int nt = *ntab + 1;
      std::vector<D4> gd(nt), wd(nt);
      std::vector<double2> pd(nt);
      for (int k = 0; k < nt; k++)
      {
        const int k1 = std::min(k + 1, nt - 1);      // (the guard entry is never interpolated from)
        gd[k] = make_d4(gtab[k], gtab[k1] - gtab[k], dgdhtab[k], dgdhtab[k1] - dgdhtab[k]);
        wd[k] = make_d4(wtab[k], wtab[k1] - wtab[k], dwdhtab[k], dwdhtab[k1] - dwdhtab[k]);
        pd[k] = make_double2(dphidhtab[k], dphidhtab[k1] - dphidhtab[k]);
      }
      for (size_t k = 0; k < g_dev.size(); k++)
      {
        Dev &d = g_dev[k];
        CK(cudaSetDevice(d.id));
        dfree(d.gd); dfree(d.wd); dfree(d.pd);
        dmalloc(d.gd, nt); dmalloc(d.wd, nt); dmalloc(d.pd, nt);
        copy_in(d.gd, gd.data(), nt * sizeof(D4));
        copy_in(d.wd, wd.data(), nt * sizeof(D4));
        copy_in(d.pd, pd.data(), nt * sizeof(double2));
        d.ctab = *ctab;
        d.ntab = *ntab;
      }
      CK(cudaSetDevice(g_dev[0].id));
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *ierr = e.code;
    }
  }

  // The smoothing lengths, densities and the other sums of the particles nlow..nup (from 1) and their neighbour lists, solved on the
  // GPU as rho_and_h does it on the CPU: hp (the guess on entry), rho, omega, 0mega, psi, wn, zeta, nn and first are set for every
  // particle that the GPU did (not wn of a point particle), the lists are written to list(1:ltot).  sflag(i-nlow+1) is 1 for a
  // particle that the GPU did not do, which is left as it was.  ierr: 0 ok, 2 the lists do not fit in list(1:listcap), 3 error of
  // CUDA, 4 no memory.  With ierr 2 the arrays hp... may have been changed (the caller keeps the guesses of h).
  // skin > 0 (one device for the rank): Verlet lists, the candidates of the first search kept from the call that built them with a margin of skin of the radius
  // and used while they are complete (the same lists and sums, the same bits); skin <= 0: every call searches from the root.
  // work: a function (or NULL) that is called on the calling thread once the kernels are queued and before their results are collected.
  void gpu_sph_rhoh_(int *n_, int *nlow_, int *nup_, int *nmaxarr, double *x, double *y, double *z, double *am, double *u, double *hp,
                     double *divv, double *rho, double *omega, double *om0, double *psi, double *wn, double *zeta, int *nn, int *first,
                     int *sflag, int *list, int *listcap_, int *ltot, double *dt, double *hfloor, int *nnopt, int *nselfg, double *skin_, int *skiplist_,
                     void (**work)(void), int *ierr)
  {
    *ierr = 0;
    *ltot = 0;
    g_bs.valid = false;
    g_lazy.pending = false;
    g_fe.valid = false;
    g_it.fe_ready = false;
    // the call made at the end of the step before (IntState) is the one this call is, if gpu_sph_int_check_ found its data to be the CPU's; a launch that was not asked for is dropped
    const bool adopt = g_it.adopt && g_it.pending;
    g_it.adopt = false;
    if (g_it.pending && !adopt) int_discard();
    if (!adopt) { ahead_drop(); gpu_tree_forget_(); }
    const int n = *n_, nlow = *nlow_ - 1, nup = *nup_, nown = nup - nlow;
    const size_t listcap = *listcap_;
    try
    {
      if (!g_ready) throw SphError(3, "gpu_sph_rhoh_ called before gpu_sph_setup_");
      error_asked(-1);
      const int ndev = (int)g_dev.size();
      CK(cudaSetDevice(g_dev[0].id));
      const size_t nm = (size_t)*nmaxarr * 8;
      std::vector<std::pair<const void *, size_t> > arr;
      const double *dp[13] = {x, y, z, am, u, hp, divv, rho, omega, om0, psi, wn, zeta};
      for (int k = 0; k < 13; k++) arr.push_back(std::make_pair((const void *)dp[k], nm));
      arr.push_back(std::make_pair((const void *)nn, (size_t)*nmaxarr * 4));
      arr.push_back(std::make_pair((const void *)first, (size_t)*nmaxarr * 4));
      arr.push_back(std::make_pair((const void *)list, listcap * 4));
      if (g_dir.known)
      {
        const double *da[] = {g_dir.vdot[0], g_dir.vdot[1], g_dir.vdot[2], g_dir.g[0], g_dir.g[1], g_dir.g[2], g_dir.g[3], g_dir.udot, g_dir.uij, g_dir.divv, g_dir.por2, g_dir.temp};
        for (size_t k = 0; k < sizeof da / sizeof da[0]; k++) arr.push_back(std::make_pair((const void *)da[k], g_dir.nmax * 8));
        for (int k = 0; k < 11; k++) arr.push_back(std::make_pair((const void *)g_dir.sv[k], g_dir.nmax * 8));
      }
      pin_all(arr);
      if (g_dir.got && !(g_dir.st_got && adopt)) direct_quiet();      // (the state of this step may be on its way still: the call made in advance does not read it, and the work below waits for the positions)
      direct_look(hp, rho, nn);
      Phys ph;
      ph.dt = *dt; ph.hfloor = *hfloor; ph.nnopt = (double)*nnopt; ph.nselfg = *nselfg;
      const int plev = prof_level();
#ifdef SPH_CLOCKS
      if (plev >= 2)
      {
        unsigned long long z[16] = {0};
        CK(cudaSetDevice(g_dev[0].id));
        CK(cudaMemcpyToSymbol(g_clk, z, sizeof z));
      }
#endif
      const double t0 = now_ms();
      const int ch = std::min(chunk_size(), std::max(1, (nown + ndev - 1) / ndev));
      if (!adopt)
      {
        for (int k = 0; k < ndev; k++)
        {
          if (!g_dev[k].gd) throw SphError(3, "the tables of the kernel were not sent to the device");
          reserve(g_dev[k], n, nown, ch);
        }
        for (int k = 0; k < ndev; k++) upload_and_build(g_dev[k], n, nlow, nup, x, y, z, am, u, hp + nlow, divv + nlow, g_order.step);
      }
      // Verlet lists: built by this call (2), or used (1), or not at all (0); the call made in advance (adopt) did it already
      const double skin = *skin_;
      const int vmode = adopt ? g_it.vmode : verlet_prep(ndev, n, nlow, nown, skin);
      double t1 = 0;
      if (plev) { for (int k = 0; k < ndev; k++) { CK(cudaSetDevice(g_dev[k].id)); CK(cudaStreamSynchronize(g_dev[k].st)); } t1 = now_ms(); }
      std::vector<cudaEvent_t> ev;
      if (!adopt) launch_all(ndev, n, nlow, nup, ph, vmode, skin, nown, ch, plev >= 2 ? &ev : 0);
      Host H;
      H.hp = hp; H.rho = rho; H.omega = omega; H.om0 = om0; H.psi = psi; H.wn = wn; H.zeta = zeta; H.u = u;
      H.nn = nn; H.first = first; H.sflag = sflag; H.list = list; H.listcap = listcap; H.skiplist = (*skiplist_ != 0);
      long nfl = 0;
      // The particles left to the CPU do not make the lists come back, and the forces do not leave the data on the devices: they take what the CPU made of those particles
      // to the device that owns them, so that a step with such particles is summed as the other steps are (with one device the bits are those of the plain path: the sums
      // of a step do not depend on how the work is divided when it is not divided)
      const bool keepres = true;
      std::vector<std::vector<int> > flagrec(ndev);
      // The work the caller has for its CPUs while the kernels run (the kernels are queued and the copies of the data are on their way: the
      // work must read the arrays of the particles only, and write nothing that the kernels or the copies after them read)
      // one device, the lists kept on it: the copies of the results are queued now (see queue_results)
      const bool fastdrain = fast_drain_enabled() && ndev == 1 && H.skiplist && nown > 0 && keepres;
      if (fastdrain && !adopt) queue_results(g_dev[0], nown, nlow, (nown + ch - 1) / ch);
      g_dir.leftok = g_dir.leftok && fastdrain;
      if (fastdrain && g_dir.on) direct_results(g_dev[0], nown, nlow, H);
      g_rhoh_queued = fastdrain;
      // (the velocities and u for the forces are on the device already, packed, if the call made in advance did that: gpu_sph_fearly_ only says so)
      g_it.fe_ready = adopt && g_it.fe_pack && fastdrain;
      if (work && *work) (*work)();
      state_here(true);
      g_rhoh_queued = false;
      if (fastdrain) drain_fast(g_dev[0], nown, nlow, ch, (nown + ch - 1) / ch, H, ltot, ierr, &nfl, &flagrec, g_fa.valid);
      else drain(nown, nlow, ch, H, ltot, ierr, &nfl, keepres ? &flagrec : 0);
      // lists left on the device that the CPU needs after all (particles it has to solve itself): copy them now
      if (*ierr == 0 && *skiplist_ != 0 && nfl > 0 && !keepres) getlists(list, ierr);
      verlet_post(vmode, n, nlow, nown, skin, *ierr, plev);
      if (adopt)
      {
        g_it.pending = false;
        g_it.state_valid = (*ierr == 0);
        g_it.n_adopt++;
      }
      if (g_order.step < 0) g_order.n = 0;
      else if (*ierr == 0) (g_order.last ? g_order.held : g_order.made)++;
      if (!adopt || *ierr != 0) ahead_drop();
      if (*ierr == 0 && (nfl == 0 || keepres))
      {
        g_bs.valid = true; g_bs.n = n; g_bs.nlow = nlow; g_bs.nown = nown; g_bs.ch = ch;
        g_bs.nflag = (int)nfl;
        g_bs.frec.clear();
        if (nfl > 0)
        {
          for (int k = 0; k < ndev; k++) std::sort(flagrec[k].begin(), flagrec[k].end());
          g_bs.frec = flagrec;
        }
      }
      CK(cudaSetDevice(g_dev[0].id));
      if (plev)
      {
        double tg = 0, ts = 0;
        for (size_t e = 0; e + 1 < ev.size(); e += 2)
        {
          float b = 0;
          cudaEventElapsedTime(&b, ev[e], ev[e + 1]);
          ts += b;
        }
        for (size_t e = 0; e < ev.size(); e++) cudaEventDestroy(ev[e]);
        fprintf(stderr, "SPHGPU solve: upload+build %.2f ms, kernels+copies %.2f ms, all %.2f ms (%d particles of the rank, %d entries, %d devices, %ld left to the CPU, chunk %d)",
                t1 - t0, now_ms() - t1, now_ms() - t0, nown, *ltot, ndev, nfl, ch);
        if (plev >= 2) fprintf(stderr, "; kernel %.2f ms", ts + tg);
        fprintf(stderr, "\n");
#ifdef SPH_CLOCKS
        if (plev >= 2)
        {
          unsigned long long z[16];
          CK(cudaSetDevice(g_dev[0].id));
          CK(cudaMemcpyFromSymbol(z, g_clk, sizeof z));
          const double gr = z[8] > 0 ? (double)z[8] : 1.0;
          const double wn = (double)((nown + 31) / 32), wsn = (double)((nown + NTHR - 1) / NTHR) * (NTHR / 32);
          fprintf(stderr, "SPHGPU cycles per warp (k_solve): search and solve_h %.0f, all up to the lists %.0f, lists %.0f; searches again per particle %.4f, warps with one %.3f, evaluations per particle %.3f\n",
                  z[5] / wsn, z[6] / wsn, z[7] / wsn, (double)z[13] / nown, z[11] ? (double)z[12] / z[11] : 0.0, (double)z[14] / nown);
        }
#endif
        if (plev >= 2) print_marks("build phases (ms)");
      }
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *ierr = e.code;
      if (!g_dev.empty()) cudaSetDevice(g_dev[0].id);
      state_here(true);
      if (g_dir.on) cudaStreamSynchronize(g_dev[0].st2);      // (the caller puts its guesses back in hp: nothing may land there after that)
      g_dir.leftok = false;
      g_it.state_valid = false;
      int_discard();
      g_it.pending = false;
    }
  }

  // The tables dw/dh (dwtab) and dg (dgtab) of the kernel that the forces read (kernels.f), with the guard entry (ntab+1 each), copied to
  // every device of the process, once.  ierr: 0 ok, 3 error of CUDA, 4 no memory.
  void gpu_sph_ftables_(int *ntab, double *dwtab, double *dgtab, int *ierr)
  {
    *ierr = 0;
    try
    {
      if (!g_ready) throw SphError(3, "gpu_sph_ftables_ called before gpu_sph_setup_");
      if (g_fdev.size() != g_dev.size()) g_fdev.resize(g_dev.size());
      const size_t nt = (size_t)*ntab + 1;
      for (size_t k = 0; k < g_dev.size(); k++)
      {
        FDev &f = g_fdev[k];
        CK(cudaSetDevice(g_dev[k].id));
        dfree(f.dw); dfree(f.dg);
        dfree(f.dwf); dfree(f.dgf);
        dmalloc(f.dw, nt); dmalloc(f.dg, nt); dmalloc(f.dwf, nt); dmalloc(f.dgf, nt);
        {
          std::vector<float> a(nt), b(nt);
          for (size_t q = 0; q < nt; q++) { a[q] = (float)dwtab[q]; b[q] = (float)dgtab[q]; }
          copy_in(f.dwf, a.data(), nt * sizeof(float));
          copy_in(f.dgf, b.data(), nt * sizeof(float));
        }
        {
          std::vector<double2> a(nt), b(nt);
          for (size_t q = 0; q < nt; q++)
          {
            const size_t q1 = std::min(q + 1, nt - 1);
            a[q] = make_double2(dwtab[q], dwtab[q1] - dwtab[q]);
            b[q] = make_double2(dgtab[q], dgtab[q1] - dgtab[q]);
          }
          copy_in(f.dw, a.data(), nt * sizeof(double2));
          copy_in(f.dg, b.data(), nt * sizeof(double2));
        }
      }
      CK(cudaSetDevice(g_dev[0].id));
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *ierr = e.code;
    }
  }

  // The pair sums of uvdots for the targets tp(1:nt) (particles from 1, in the order of the work of the rank, tiw(t) being the place of
  // target t in that work, from 1; contig=1: the targets are the particles tp(1)..tp(1)+nt-1 and tiw(t)=t), with the lists, smoothing
  // lengths and sums that rho_and_h left in the arrays of the CPU.  On return the arrays of the CPU named in the last line hold, for every
  // particle of 1..n, the sums mvx..mgz of getderivs/uvchunk (the "gather" and "scatter" parts, the same terms in the same order as the
  // CPU), and for each target udot (before the factor of nintvar=1 and 3), uijmax (only where act, or if blocks=0) and divv.
  // work: a function (or NULL) that is called on the calling thread when the work of the devices is queued, before the call waits for them.
  // useb=1: the smoothing lengths and lists were just made by gpu_sph_rhoh_ for the same particles (shared steps, all of them on the
  // GPU): the positions, masses, smoothing lengths, sums and lists that are on the devices are used, and only the velocities, u and
  // the pressure term are sent.  ierr: 0 ok, 3 error of CUDA, 4 no memory; a return with ierr not 0 has changed none of the arrays of
  // the CPU.
  void gpu_sph_forces_(int *n_, int *nmaxarr, int *nt_, int *nloop_, int *contig_, int *tp, int *tiw, double *x, double *y, double *z,
                       double *vx, double *vy, double *vz, double *am, double *u, double *hp, double *rho, double *por2, double *om,
                       double *om0, double *psi, int *nn, int *first, int *list, int *listcap_, int *act, int *blocks_, double *alpha1,
                       double *beta1, double *hfloor, double *gam, int *nav, int *nintvar, int *relaxnoheat, int *udotother, int *ngr,
                       int *useb_, int *prec_, double *mvx, double *mvy, double *mvz, double *mgx, double *mgy, double *mgz, double *udot,
                       double *uijmax, double *divv, int *nlarge, void (**work)(void), int *ierr)
  {
    *ierr = 0;
    *nlarge = 0;
    g_it.f_ok = false;
    g_it.early_ok = false;
    g_it.early_queued = false;
    if (g_dir.got) direct_quiet();
    g_dir.now = false;
    const int n = *n_, nt = *nt_, nloop = *nloop_, contig = *contig_, blocks = *blocks_, prec = *prec_;
    try
    {
      if (!g_ready) throw SphError(3, "gpu_sph_forces_ called before gpu_sph_setup_");
      const int ndev = (int)g_dev.size();
      if ((int)g_fdev.size() != ndev) g_fdev.resize(ndev);
      for (int k = 0; k < ndev; k++)
        if (!g_fdev[k].dw) throw SphError(3, "the tables of the forces were not sent to the device");
      if (nt <= 0) return;
      error_asked(1);
      const double tstart = now_ms();
      const int plev = prof_level();
      const int p0 = tp[0];
      // the data of the smoothing-length kernel on the devices can be used if it was just made for these particles
      bool useb = (*useb_ != 0) && contig && !blocks && g_bs.valid && g_bs.n == n && g_bs.nown == nt && g_bs.nlow == p0 - 1 && nloop == nt;
      if (!useb) fetch_records();      // (the forces made from the arrays of the CPU need all of the results of the call before)
      // The particles the CPU solved (g_bs.nflag > 0): their records and lists go to the device that owns them, as the GPU would have left
      // them, and the step is summed as a step without such particles.  The lists are placed after the lists of the slice of the device; if they do not fit, the lists
      // come back to the CPU and the forces are made from the arrays of the CPU as before.
      std::vector<std::vector<SphOut> > psrec(ndev);
      std::vector<std::vector<int> > pidx(ndev), plist(ndev);
      if (useb && g_bs.nflag > 0)
      {
        g_tid++;      // (the records of these particles are written below)
        bool fits = true;
        for (int k = 0; k < ndev && fits; k++)
        {
          Dev &d = g_dev[k];
          const size_t pb = (size_t)slice_of(nt, ndev, k) * CAP;
          for (size_t a = 0; a < g_bs.frec[k].size(); a++)
          {
            const int o = g_bs.frec[k][a];
            const int i = d.hout[o].idx;
            SphOut r = d.hout[o];
            r.hp = hp[i]; r.rho = rho[i]; r.omega = om[i]; r.om0 = om0[i]; r.psi = psi[i]; r.wn = PATCHED; r.nn = nn[i]; r.flag = 0;
            r.first = (int)(pb + plist[k].size() - (size_t)(o / g_bs.ch) * g_bs.ch * CAP);
            for (int e = 0; e < nn[i]; e++) plist[k].push_back(list[(size_t)first[i] + e]);
            psrec[k].push_back(r);
            pidx[k].push_back(o);
          }
          if (pb + plist[k].size() > ((size_t)d.nowncap + d.chcap) * CAP || pb + plist[k].size() > 2000000000ULL) fits = false;
        }
        if (!fits)
        {
          int ie = 0;
          getlists(list, &ie);
          if (ie != 0) throw SphError(ie, "the lists could not be brought back to the CPU");
          useb = false;
        }
      }
      FPar P;
      memset(&P, 0, sizeof P);
      P.alpha1 = *alpha1; P.beta1 = *beta1; P.hfloor = *hfloor; P.gam = *gam;
      P.nav3 = (*nav == 3); P.nintvar2 = (*nintvar == 2); P.relaxnoheat = *relaxnoheat; P.udotother = *udotother; P.ngr = (*ngr != 0);
      P.blocks = blocks; P.sk = g_steep[0]; P.sc = g_steep[1]; P.sf = g_steep[2];
      // the pressure terms and the pair kernel may have been queued already, behind the smoothing lengths (FAhead): they are used if they are what this call would make
      const bool ahead = ahead_usable(P, useb && g_eos.on && ndev == 1 && !prec && p0 == 1 && nt == n && g_fe.valid && g_fe.n == n, n, psrec[0]);
      if (!ahead) ahead_drop();
      // the longest list reached (the part of list() to send), and the work of each device: whole chunks of pb_chunk places (or, with the
      // data of the smoothing-length kernel, its slice of the particles)
      // three or more devices with the data of the smoothing-length kernel: a device brings back only what it touched.  With one device that is everything, with two it is more than a
      // half of the particles (the counters: 0.50-0.56 of n for each device in the collision and 0.52 in n500, 0.27-0.31 with four, 0.15 with eight) and the compaction does not pay
      // (measured: 2 devices, n500: 1% slower): they use the plain copy and the plain sum.  Both ways give the same bits.
      const bool cmp = useb && ndev > 2;
      long long listlen = 0, ebound = 0;
      std::vector<int> t0(ndev + 1, nt), nts(ndev, 0);
      std::vector<long long> ent(ndev, 0);
      if (!useb)
      {
#pragma omp parallel for schedule(static) reduction(max : listlen)
        for (int t = 0; t < nt; t++)
        {
          const int p = (contig ? p0 + t : tp[t]) - 1;
          const long long v = (long long)first[p] + nn[p];
          if (v > listlen) listlen = v;
        }
        const int nchk = (nloop + PBCHUNK - 1) / PBCHUNK;
        for (int k = 0; k < ndev; k++)
        {
          const long long cb = ((long long)nchk * k) / ndev;
          const long long iw0 = cb * PBCHUNK + 1;   // the first place of the work that the device takes
          if (k == 0) t0[k] = 0;
          else if (contig) t0[k] = (int)std::min<long long>(nt, iw0 - 1);
          else t0[k] = (int)(std::lower_bound(tiw, tiw + nt, (int)std::min<long long>(iw0, 2000000000LL)) - tiw);
        }
        for (int k = 0; k < ndev; k++)
        {
          long long e = 0;
#pragma omp parallel for schedule(static) reduction(+ : e)
          for (int t = t0[k]; t < t0[k + 1]; t++) e += nn[(contig ? p0 + t : tp[t]) - 1];
          ent[k] = e;
          nts[k] = t0[k + 1] - t0[k];
          ebound = std::max(ebound, e);
        }
      }
      else
      {
        long long e = 0;
        if (!ahead)
        {
#pragma omp parallel for schedule(static) reduction(+ : e)
          for (int t = 0; t < nt; t++) e += nn[p0 - 1 + t];
        }
        ebound = e;      // (what a device does is a part of it)
        for (int k = 0; k < ndev; k++)
        {
          t0[k] = 0;
          nts[k] = slice_of(nt, ndev, k) > 0 ? nt : 0;
        }
      }
      if (ebound >= 2000000000LL) throw SphError(4, "too many entries in the lists for the forces on the GPU");
      // the velocities and u were sent and packed while the devices solved, if the devices still hold them (and no buffer has to be made larger: that frees them)
      bool fe = useb && ndev == 1 && g_fe.valid && g_fe.n == n;
      if (fe && !ahead)
      {
        const FDev &f0 = g_fdev[0];
        if (n > f0.ncap || nt > f0.ntcap || (size_t)std::max(1LL, ebound) > f0.ecap || (size_t)listlen > f0.lcap || !f0.x) fe = false;
      }
      if (fe && fe_check())
      {
        // (a test) the arrays of the CPU are what the devices were sent
        const double *src[4] = {vx, vy, vz, u};
        for (int a = 0; a < 4; a++)
          if (memcmp(g_estage + (size_t)a * n * 8, src[a], (size_t)n * 8) != 0)
          {
            fprintf(stderr, "StarSmasher (SPH on the GPU): the velocities or u changed between the smoothing lengths and the forces (SPHGPU_FECHECK)\n");
            abort();
          }
        static int nchecked = 0;
        if (++nchecked == 1 || nchecked % 100 == 0) fprintf(stderr, "SPHGPU_FECHECK: the velocities and u sent early were the ones the CPU holds (%d calls)\n", nchecked);
      }
      g_fe.valid = false;
      // the pressure made on the device, or by the CPU now if it left it to the device and the device does not hold what it needs
      const bool eos = g_eos.on && useb && ndev == 1;
      if (g_eos.on && !eos && g_eos.need) (*g_eos.need)();
      if (eos && !ahead) { eos_room(g_dev[0], n); eos_mu(g_dev[0], n); }
      // what is sent: the velocities, u and the pressure term always (unless they were sent early); the rest unless the devices hold it
      Stager stg;
      const size_t o_vx = fe ? 0 : stg.put(vx, (size_t)n * 8), o_vy = fe ? 0 : stg.put(vy, (size_t)n * 8), o_vz = fe ? 0 : stg.put(vz, (size_t)n * 8), o_u = fe ? 0 : stg.put(u, (size_t)n * 8),
                   o_por2 = eos ? 0 : stg.put(por2, (size_t)n * 8);
      size_t o_x = 0, o_y = 0, o_z = 0, o_am = 0, o_hp = 0, o_rho = 0, o_om = 0, o_om0 = 0, o_psi = 0, o_nn = 0, o_first = 0, o_list = 0, o_act = 0, o_tp = 0, o_tiw = 0;
      if (!useb)
      {
        o_x = stg.put(x, (size_t)n * 8); o_y = stg.put(y, (size_t)n * 8); o_z = stg.put(z, (size_t)n * 8); o_am = stg.put(am, (size_t)n * 8);
        o_hp = stg.put(hp, (size_t)n * 8); o_rho = stg.put(rho, (size_t)n * 8); o_om = stg.put(om, (size_t)n * 8); o_om0 = stg.put(om0, (size_t)n * 8);
        o_psi = stg.put(psi, (size_t)n * 8); o_nn = stg.put(nn, (size_t)n * 4); o_first = stg.put(first, (size_t)n * 4);
        o_list = stg.put(list, (size_t)listlen * 4);
        if (blocks) o_act = stg.put(act, (size_t)n * 4);
        if (!contig) { o_tp = stg.put(tp, (size_t)nt * 4); o_tiw = stg.put(tiw, (size_t)nt * 4); }
      }
      std::vector<size_t> o_prec(ndev, 0), o_pidx(ndev, 0), o_plist(ndev, 0);
      if (useb)
        for (int k = 0; k < ndev; k++)
        {
          if (psrec[k].empty()) continue;
          o_prec[k] = stg.put(psrec[k].data(), psrec[k].size() * sizeof(SphOut));
          o_pidx[k] = stg.put(pidx[k].data(), pidx[k].size() * sizeof(int));
          if (!plist[k].empty()) o_plist[k] = stg.put(plist[k].data(), plist[k].size() * sizeof(int));
        }
      stg.fill();
      const int kb = key_bits(n);
      std::vector<FView> views(ndev);
      std::vector<int> used(ndev, 0);
      // phase A on every device: the buffers, the data, the places of the work, the entries of the lists
      for (int k = 0; k < ndev; k++)
      {
        if (nts[k] <= 0) continue;
        used[k] = 1;
        Dev &d = g_dev[k];
        FDev &f = g_fdev[k];
        CK(cudaSetDevice(d.id));
        if (ahead) { ahead_rest(d, f, views[k], g_bs.nflag, o_prec[k], o_pidx[k], o_plist[k], psrec[k], plist[k].size()); continue; }
        const size_t E = (size_t)std::max(1LL, ebound);
        const bool mk = (k == 0);
        if (n > f.ncap || nt > f.ntcap || E > f.ecap || (size_t)listlen > f.lcap || !f.x)
        {
          cudaStreamSynchronize(d.st);
          if (g_eos.st) cudaStreamSynchronize(g_eos.st);
          ffree(f);
          CK(cudaSetDevice(d.id));
          size_t ccap = 0;
          const size_t ncap = (size_t)n + n / 8 + 1024, ntcap = (size_t)nt + nt / 8 + 1024, ecap = E + E / 8 + 1024,
                       lcap = (size_t)listlen + listlen / 8 + 1024;
          double **dd[] = {&f.x, &f.y, &f.z, &f.vx, &f.vy, &f.vz, &f.am, &f.u, &f.hp, &f.rho, &f.por2, &f.om, &f.om0, &f.psi};
          for (size_t q = 0; q < sizeof dd / sizeof dd[0]; q++) dmalloc(*dd[q], ncap);
          dmalloc(f.acc, 6 * ncap);
          dmalloc(f.pos, ncap); dmalloc(f.vel, ncap);
          dmalloc(f.nn, ncap); dmalloc(f.first, ncap); dmalloc(f.act, ncap);
          dmalloc(f.tp, ntcap); dmalloc(f.tiw, ntcap); dmalloc(f.eoff, ntcap + 2); dmalloc(f.cnt, ntcap + 2); dmalloc(f.out, ntcap);
          dmalloc(f.tpar, ntcap);
          dmalloc(f.inv, ntcap);
          dmalloc(f.list, lcap);
          ccap = ecap + ecap / 2 + 4096;
          dmalloc(f.c, ccap);
          dmalloc(f.wsz, ntcap / 32 + 64); dmalloc(f.wbase, ntcap / 32 + 64);
          dmalloc(f.ka, ecap); dmalloc(f.kb, ecap); dmalloc(f.va, ecap); dmalloc(f.vb, ecap); dmalloc(f.et, ecap);
          dmalloc(f.nlarge, NFLARGE); dmalloc(f.longq, ntcap);
          dmalloc(f.tmask, ncap); dmalloc(f.tpos, ncap); dmalloc(f.tidx, ncap); dmalloc(f.tcnt, 4);
          dmalloc(f.tv, 6 * ncap); dmalloc(f.oc, ntcap);
          size_t b1 = 0, b2 = 0, b3 = 0;
          CK(cub::DeviceRadixSort::SortPairs(NULL, b1, (int *)0, (int *)0, (int *)0, (int *)0, (int)ecap, 0, 32));
          CK(cub::DeviceScan::ExclusiveSum(NULL, b2, (int *)0, (int *)0, (int)ntcap + 1));
          CK(cub::DeviceScan::ExclusiveSum(NULL, b3, (int *)0, (int *)0, (int)ncap));
          b2 = std::max(b2, b3);
          f.tmpbytes = std::max(b1, b2) + 256;
          CK(cudaMalloc(&f.tmp, f.tmpbytes));
          CK(cudaMallocHost((void **)&f.hacc, 6 * ncap * sizeof(double)));
          CK(cudaMallocHost((void **)&f.hout, ntcap * sizeof(FOut)));
          CK(cudaMallocHost((void **)&f.hnlarge, 4 * sizeof(int)));
          CK(cudaMallocHost((void **)&f.hE, 4 * sizeof(int)));
          CK(cudaMallocHost((void **)&f.hidx, ncap * sizeof(int)));
          CK(cudaMallocHost((void **)&f.hcnt, 4 * sizeof(int)));
          f.haccn = ncap; f.houtn = ntcap;
          f.ncap = (int)ncap; f.ntcap = (int)ntcap; f.ecap = ecap; f.lcap = lcap; f.ccap = ccap;
        }
        // (the other array of the sums, for Direct: a run that starts from t=0 makes these buffers before the smoothing lengths have been to the device for the first time, and Direct is not on yet)
        if (g_dir.on && !f.acc2 && cudaMalloc((void **)&f.acc2, 6 * (size_t)f.ncap * sizeof(double)) != cudaSuccess)
        {
          f.acc2 = 0;
          cudaGetLastError();
          g_dir.on = false;
        }
        if (k == 0 && (g_fa.neede > 0 || g_fa.needc > 0)) ahead_grow(d, f);
        cudaStream_t st = d.st;
        if (mk) mark("f start", st);
        CK(cudaMemsetAsync(f.acc, 0, 6 * (size_t)n * sizeof(double), st));
        CK(cudaMemsetAsync(f.nlarge, 0, NFLARGE * sizeof(int), st));
        if (cmp) CK(cudaMemsetAsync(f.tmask, 0, (size_t)n * sizeof(int), st));
        if (useb && !psrec[k].empty())
        {
          // the particles the CPU solved: their records and lists into the device's
          const size_t np = psrec[k].size();
          if (np > f.pcap)
          {
            cudaStreamSynchronize(st);
            dfree(f.prec); dfree(f.pidx);
            f.pcap = np + np / 2 + 64;
            dmalloc(f.prec, f.pcap); dmalloc(f.pidx, f.pcap);
          }
          H2S(f.prec, o_prec[k], np * sizeof(SphOut));
          H2S(f.pidx, o_pidx[k], np * sizeof(int));
          if (!plist[k].empty()) h2d_staged(d.list + (size_t)slice_of(nt, ndev, k) * CAP, o_plist[k], plist[k].size() * sizeof(int), st, "the lists of the particles solved by the CPU");
          k_patch<<<nblocks((int)np, 128), 128, 0, st>>>((int)np, f.pidx, f.prec, d.out);
        }
        if (!fe)
        {
          H2S(f.vx, o_vx, (size_t)n * 8); H2S(f.vy, o_vy, (size_t)n * 8); H2S(f.vz, o_vz, (size_t)n * 8);
          H2S(f.u, o_u, (size_t)n * 8);
        }
        if (eos)
        {
          CK(cudaMemsetAsync(g_eos.dlist, 0, EOSHEAD * sizeof(int), st));
          k_eos<<<nblocks(nt, 256), 256, 0, st>>>(nt, d.out, f.u, g_eos.dmu, g_eos.p, f.por2, g_eos.dtemp, g_eos.dlist, 0);
          CK(cudaMemcpyAsync(g_eos.hlist, g_eos.dlist, (size_t)(EOSHEAD + EOSLIST) * sizeof(int), cudaMemcpyDeviceToHost, st));
          CK(cudaEventRecord(g_eos.ev, st));
          CK(cudaStreamWaitEvent(g_eos.st, g_eos.ev, 0));
          CK(cudaMemcpyAsync(g_eos.hback, f.por2, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
          CK(cudaMemcpyAsync(g_eos.hback + n, g_eos.dtemp, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
        }
        else H2S(f.por2, o_por2, (size_t)n * 8);
        const double *dx_ = f.x, *dy_ = f.y, *dz_ = f.z, *dam_ = f.am;
        if (!useb)
        {
          H2S(f.x, o_x, (size_t)n * 8); H2S(f.y, o_y, (size_t)n * 8); H2S(f.z, o_z, (size_t)n * 8);
          H2S(f.am, o_am, (size_t)n * 8);
          H2S(f.hp, o_hp, (size_t)n * 8); H2S(f.rho, o_rho, (size_t)n * 8);
          H2S(f.om, o_om, (size_t)n * 8); H2S(f.om0, o_om0, (size_t)n * 8); H2S(f.psi, o_psi, (size_t)n * 8);
          H2S(f.nn, o_nn, (size_t)n * 4); H2S(f.first, o_first, (size_t)n * 4);
          H2S(f.list, o_list, (size_t)listlen * 4);
          if (blocks) H2S(f.act, o_act, (size_t)n * 4);
          if (contig) k_fcontig<<<nblocks(nt, 256), 256, 0, st>>>(nt, p0, f.tp, f.tiw);
          else { H2S(f.tp, o_tp, (size_t)nt * 4); H2S(f.tiw, o_tiw, (size_t)nt * 4); }
        }
        else
        {
          dx_ = d.x; dy_ = d.y; dz_ = d.z; dam_ = d.am;
          k_fcontig<<<nblocks(nt, 256), 256, 0, st>>>(nt, p0, f.tp, f.tiw);
        }
        if (mk) mark("f h2d", st);
        if (!fe) k_fpack<<<nblocks(n, 256), 256, 0, st>>>(n, dx_, dy_, dz_, dam_, f.vx, f.vy, f.vz, f.u, f.pos, f.vel);
        if (mk) mark("f pack", st);
        FView &V = views[k];
        memset(&V, 0, sizeof V);
        V.n = n; V.nts = nts[k]; V.t0 = t0[k];
        V.pos = f.pos; V.vel = f.vel; V.por2 = f.por2; V.tpar = f.tpar;
        V.list = useb ? d.list : f.list; V.act = f.act; V.tp = f.tp; V.tiw = f.tiw; V.eoff = f.eoff;
        V.dw = f.dw; V.dg = f.dg; V.dwf = f.dwf; V.dgf = f.dgf;
        V.P = P; V.P.ctab = d.ctab; V.P.c4 = 4.0 * d.ctab;
        V.c = f.c; V.key = f.ka; V.et = f.et; V.val = f.va; V.skey = f.kb; V.sval = f.vb;
        V.acc = f.acc; V.out = f.out; V.nlarge = f.nlarge; V.longq = prec ? 0 : f.longq;
        V.q0 = 0; V.q1 = n; V.contig = contig ? 1 : 0; V.p0 = p0;
        if (!useb)
        {
          k_ftpar_u<<<nblocks(nts[k], 256), 256, 0, st>>>(nts[k], t0[k], f.tp, f.hp, f.rho, f.om, f.om0, f.psi, f.nn, f.first, f.tpar);
        }
        else
        {
          const int sl = slice_of(nt, ndev, k);
#ifdef SPH_FTPAR_SCATTER
          CK(cudaMemsetAsync(f.tpar, 0, (size_t)nt * sizeof(TPar), st));
          k_ftpar_r<<<nblocks(sl, 256), 256, 0, st>>>(sl, g_bs.nlow, g_bs.ch, d.out, f.tpar);
#else
          CK(cudaMemsetAsync(f.inv, 0xff, (size_t)nt * sizeof(int), st));
          k_finv<<<nblocks(sl, 256), 256, 0, st>>>(sl, g_bs.nlow, d.out, f.inv);
          V.inv = f.inv; V.sout = d.out; V.sch = g_bs.ch;
#endif
        }
        if (mk) mark("f places", st);
        if (ndev == 1)
        {
          // (what the tree of the gravity reads is there: see tsrc_ev)
          if (!tsrc_eva) CK(cudaEventCreateWithFlags(&tsrc_eva, cudaEventDisableTiming));
          CK(cudaEventRecord(tsrc_eva, st));
        }
        if (f.fastdp < 0)
        {
          // does the device make double precision at a good fraction of single (see the use of k_fkeys)?
          int ratio = 0;
          CK(cudaDeviceGetAttribute(&ratio, cudaDevAttrSingleToDoublePrecisionPerfRatio, d.id));
          f.fastdp = (ratio > 0 && ratio <= 8) ? 1 : 0;
          const char *e = getenv("SPHGPU_FASTDP");      // (a test: 0 or 1, the path of the other devices, with the same bits)
          if (e) f.fastdp = atoi(e) ? 1 : 0;
        }
        // What only the devices with fast double precision use (the layout by warps with one device, the sort beside the pair kernel) is not prepared for the others, or with
        // several devices: the host that launches the work of a device after another loses the time of every launch.
        const bool lay = f.fastdp > 0 && ndev == 1;
        const int nw = (nts[k] + 1 + 31) / 32;
        if (lay) CK(cudaMemsetAsync(f.wsz, 0, ((size_t)nw + 1) * sizeof(int), st));
        k_fcount<<<nblocks(nts[k] + 1, 256), 256, 0, st>>>(V, f.cnt, f.nlarge + 1, lay ? f.wsz : (int *)0);
        size_t bytes = f.tmpbytes;
        CK(cub::DeviceScan::ExclusiveSum(f.tmp, bytes, f.cnt, f.eoff, nts[k] + 1, st));
        CK(cudaMemcpyAsync(f.hE, f.eoff + nts[k], sizeof(int), cudaMemcpyDeviceToHost, st));
        CK(cudaMemcpyAsync(f.hE + 1, f.nlarge + 1, sizeof(int), cudaMemcpyDeviceToHost, st));
        if (lay)
        {
          // where the terms of each warp of places start in c (see FView::c)
          size_t bytes2 = f.tmpbytes;
          CK(cub::DeviceScan::ExclusiveSum(f.tmp, bytes2, f.wsz, f.wbase, nw + 1, st));
          CK(cudaMemcpyAsync(f.hE + 3, f.wbase + nw, sizeof(int), cudaMemcpyDeviceToHost, st));
        }
        if (f.fastdp > 0 && !cmp)
        {
          k_fnogas<<<nblocks(n, 256), 256, 0, st>>>(n, f.vel, f.nlarge + 2);
          CK(cudaMemcpyAsync(f.hE + 2, f.nlarge + 2, sizeof(int), cudaMemcpyDeviceToHost, st));
        }
        if (mk) mark("f count+scan", st);
      }
      // the pressures and the temperatures that were made in advance, to the arrays of the CPU (see Direct).  (Not before: ahead_rest has had the CPU make some of them, in the same arrays)
      const bool dpres = g_dir.on && ahead;
      if (dpres)
      {
        CK(cudaSetDevice(g_dev[0].id));
        CK(cudaMemcpyAsync(g_dir.por2, g_fdev[0].por2, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
        CK(cudaMemcpyAsync(g_dir.temp, g_eos.dtemp, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
      }
      // the rest of the results straight to the arrays of the CPU too, if everything goes as it should: the copies that only the other way needs are left out, and made below when it does not
      g_dir.now = g_dir.on && g_dir.ask && eos && g_eos.late && useb && ndev == 1 && contig && !blocks && p0 == 1 && used[0] && nts[0] == nt && nt == n && g_fdev[0].acc2 && g_it.arm.armed &&
                  g_it.arm.n == n && g_it.arm.ngrav == 1 && g_it.gevery == 1;
      auto plain_copies = [&]() {
        FDev &f = g_fdev[0];
        CK(cudaSetDevice(g_dev[0].id));
        if (ahead) ahead_join(f.stc);
        CK(cudaStreamWaitEvent(f.stc, f.evs[FSLICES - 1], 0));
        CK(cudaMemcpyAsync(f.hout, f.out, (size_t)nts[0] * sizeof(FOut), cudaMemcpyDeviceToHost, f.stc));
        CK(cudaMemcpyAsync(f.hacc, f.acc, 6 * (size_t)n * sizeof(double), cudaMemcpyDeviceToHost, f.stc));
      };
      // phase B: the pair terms, the sort, the sums on the neighbours, the results back
      for (int k = 0; k < ndev; k++)
      {
        if (!used[k]) continue;
        Dev &d = g_dev[k];
        FDev &f = g_fdev[k];
        CK(cudaSetDevice(d.id));
        cudaStream_t st = d.st;
        const bool mk = (k == 0);
        FView &V = views[k];
        if (!ahead)
        {
          CK(cudaStreamSynchronize(st));
          if (eos) eos_few(d, f);
          g_fa.nnmax = std::max(g_fa.nnmax, f.hE[1]);
          if (f.hE[1] <= CAP) V.longq = 0;      // (there are none)
        }
        ent[k] = f.hE[0];
        if ((size_t)ent[k] > f.ecap) throw SphError(4, "the lists of the forces do not fit in the buffers");
        V.nent = (int)ent[k];
        if (!ahead)
        {
          // The number of an entry that goes with the key through the sort is its target and its place in the list, when they fit in the 31 bits that are left (they do unless
          // there are more than 16 million particles): the scatter then finds the entry from the table of the starts of the lists, and no array of the targets is written or read.
          int kb2 = 1, tb2 = 1;
          while ((1LL << kb2) <= (long long)f.hE[1]) kb2++;
          while ((1LL << tb2) <= (long long)nt) tb2++;
          V.vpack = (kb2 + tb2 <= 31) ? 1 : 0;
          V.kshift = kb2;
          V.cil = (f.fastdp > 0 && ndev == 1 && V.vpack && ent[k] < 1000000000LL && f.hE[3] >= 0 && (size_t)f.hE[3] <= f.ccap) ? 1 : 0;
          V.wbase = f.wbase;
        }
        // On a device that makes double precision at least an eighth as fast as single (the Tesla and the A100, H100 and the like; not the GeForce and the Ada and Blackwell
        // cards of the workstations, where the pair kernel is limited by the double precision and the sort that runs beside it only takes the room of its blocks: on an L40S
        // from 0.13 ms less to 0.16 ms more per call at the collision of two stars, and 1.3 ms more at 2 million particles) the pair kernel is limited by its writes, three of them for each entry that a thread makes at its own pace.  With every particle gas, no
        // block steps and the terms in double precision the key of an entry is the particle it names, so the keys need not wait for the pair terms: a light kernel writes them,
        // a warp for each list so that the writes are made 128 bytes at a time, and the sort runs on a second stream while the pair kernel makes the terms, which write only
        // csij and csijgc.  The same keys are sorted, so everything after the sort is the same.
        bool ovl = ahead && g_fa.keys;
        if (!ahead) V.wkeys = 1;
        if (!ahead && f.fastdp && f.hE[2] == 0 && !blocks && !cmp && !prec && ent[k] > 0)
        {
          ovl = true;
          V.wkeys = 0;
          if (!f.st3)
          {
            CK(cudaStreamCreateWithFlags(&f.st3, cudaStreamNonBlocking));
            CK(cudaEventCreateWithFlags(&f.evk, cudaEventDisableTiming));
            CK(cudaEventCreateWithFlags(&f.evsort, cudaEventDisableTiming));
          }
          k_fkeys<<<nblocks(nts[k] * 32, FTHR), FTHR, 0, st>>>(V);
          CK(cudaEventRecord(f.evk, st));
          CK(cudaStreamWaitEvent(f.st3, f.evk, 0));
          size_t bytes3 = f.tmpbytes;
          CK(cub::DeviceRadixSort::SortPairs(f.tmp, bytes3, f.ka, f.kb, f.va, f.vb, (int)ent[k], 0, kb, f.st3));
          CK(cudaEventRecord(f.evsort, f.st3));
        }
        if (ahead) { }      // (it is on its way)
        else if (prec) k_fpair_mix<<<nblocks(nts[k], FTHR), FTHR, 0, st>>>(V);
        else
        {
          if (V.longq) k_fpair_long<<<FLBLK, 32, 0, st>>>(V);
          k_fpair<<<nblocks(nts[k], FTHR), FTHR, 0, st>>>(V);
        }
        CK(cudaGetLastError());
        if (mk) mark("f pairs", st);
        if (!cmp)
        {
          // The results of the targets and the count of the large terms are final now: they go back on their stream while the sort and the scatter run.
          if (!f.evp)
          {
            CK(cudaStreamCreateWithFlags(&f.stc, cudaStreamNonBlocking));
            CK(cudaEventCreateWithFlags(&f.evp, cudaEventDisableTiming));
            for (int q = 0; q < FSLICES; q++) CK(cudaEventCreateWithFlags(&f.evs[q], cudaEventDisableTiming));
          }
          CK(cudaEventRecord(f.evp, st));
          CK(cudaStreamWaitEvent(f.stc, f.evp, 0));
          if (ahead) ahead_join(f.stc);
          if (ent[k] <= 0) g_dir.now = false;
          if (!g_dir.now) CK(cudaMemcpyAsync(f.hout, f.out, (size_t)nts[k] * sizeof(FOut), cudaMemcpyDeviceToHost, f.stc));
          CK(cudaMemcpyAsync(f.hnlarge, f.nlarge, sizeof(int), cudaMemcpyDeviceToHost, f.stc));
        }
        if (cmp)
        {
          // the particles this device touches: its targets and the keys of its dispersion (everything else in its sums is +0.0)
          const int sl = slice_of(nt, ndev, k);
          if (sl > 0) k_tmark_own<<<nblocks(sl, 128), 128, 0, st>>>(sl, d.out, f.tmask);
          if (ent[k] > 0) k_tmark_keys<<<nblocks((int)ent[k], 256), 256, 0, st>>>((int)ent[k], n, f.ka, f.tmask);
          size_t tb = f.tmpbytes;
          CK(cub::DeviceScan::ExclusiveSum(f.tmp, tb, f.tmask, f.tpos, n, st));
          k_tcompact<<<nblocks(n, 256), 256, 0, st>>>(n, f.tmask, f.tpos, f.tidx, f.tcnt);
          CK(cudaMemcpyAsync(f.hcnt, f.tcnt, sizeof(int), cudaMemcpyDeviceToHost, st));
        }
        if (ent[k] > 0)
        {
          if (ovl) CK(cudaStreamWaitEvent(st, f.evsort, 0));
          else
          {
            size_t bytes = f.tmpbytes;
            CK(cub::DeviceRadixSort::SortPairs(f.tmp, bytes, f.ka, f.kb, f.va, f.vb, (int)ent[k], 0, kb, st));
          }
          if (mk) mark("f sort", st);
          if (ahead)
          {
            ahead_join(st);
            // (the pressures that the CPU made: only the test of SPHGPU_INTCHECK reads them again)
            if (g_fa.later && g_it.check) k_eosfew<<<nblocks(g_eos.hlist[0], 128), 128, 0, st>>>(g_eos.hlist[0], g_eos.dlist + EOSHEAD, g_eos.dval, f.por2);
          }
          if (!cmp)
          {
            // The scatter in slices of the particles (a thread makes the sum of one particle, so the slices are independent): each slice of the sums goes back
            // on that stream while the next one is made, and only the copy of the last slice is left to wait for.
            // nsl: the number of slices.  1 below 100000 particles (a small slice does not fill the GPU and takes about as long as all of them together), 2 from there,
            // 3 from 300000, 4 from 700000, 5 from 1.5 million, ...
            const int nsl = 1 + (int)std::log2(1 + n / 100000);
            for (int sl = 0; sl < nsl; sl++)
            {
              V.q0 = (int)(((long long)n * sl) / nsl); V.q1 = (int)(((long long)n * (sl + 1)) / nsl);
              if (V.q1 > V.q0) k_fscat<<<nblocks(V.q1 - V.q0, FTHR), FTHR, 0, st>>>(V);
              CK(cudaGetLastError());
              if (sl == nsl - 1 && mk) mark("f scatter", st);
              CK(cudaEventRecord(f.evs[sl], st));
              if (g_dir.now) continue;
              CK(cudaStreamWaitEvent(f.stc, f.evs[sl], 0));
              CK(cudaMemcpy2DAsync(f.hacc + V.q0, (size_t)n * sizeof(double), f.acc + V.q0, (size_t)n * sizeof(double), (size_t)(V.q1 - V.q0) * sizeof(double), 6,
                                   cudaMemcpyDeviceToHost, f.stc));
            }
            if (mk) mark("f d2h", f.stc);
          }
          else
          {
            k_fscat<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
            CK(cudaGetLastError());
            if (mk) mark("f scatter", st);
          }
        }
        else if (!cmp)
        {
          // no entries: there is nothing to scatter, the sums go back as they are
          CK(cudaMemcpyAsync(f.hacc, f.acc, 6 * (size_t)n * sizeof(double), cudaMemcpyDeviceToHost, st));
          if (mk) mark("f d2h", st);
        }
      }
      // The integration on the device may go on from here with the candidates of dt (see int_early): it queues its work behind the forces on the stream of the device, so that this call
      // must wait for the forces only (an event after them) and not for the stream
      g_it.early_ok = g_it.arm.armed && useb && ndev == 1 && !cmp && contig && !blocks && used[0] && nts[0] == nt && nt == n;
      g_it.early_queued = false;
      g_it.arm_used = false;
      if (g_it.early_ok)
      {
        CK(cudaSetDevice(g_dev[0].id));
        if (!g_it.evF) CK(cudaEventCreateWithFlags(&g_it.evF, cudaEventDisableTiming));
        CK(cudaEventRecord(g_it.evF, g_dev[0].st));
      }
      // (the forces of the next step may be queued by the integration, with the parameters of these)
      g_fa.can = eos && useb && ndev == 1 && !prec && contig && !blocks && p0 == 1 && nt == n && ent[0] > 0;
      g_fa.P = P;
      g_fa.valid = false;
      // the gravity, if it was left for now (EosState::late), and the start of the integration behind both
      const bool late = eos && g_eos.late;
      if (late)
      {
        if (useb && ndev == 1 && !cmp && contig && !blocks && p0 == 1 && nt == n)
        {
          tsrc_n = n;
          tsrc_ev = !ahead ? tsrc_eva : g_fa.later ? g_fa.evp : 0;
        }
        gpu_tree_leave_(g_dir.now ? 1 : 0);
        (*g_eos.grav)();
        gpu_tree_leave_(0);
        tsrc_n = 0;
        if (!g_it.arm.armed) g_it.early_ok = false;
      }
      if (g_it.early_ok)
      {
        int_early_queue();
        g_it.early_queued = g_it.pending;
        g_it.arm_used = true;
      }
      if (g_dir.now && !g_dir.got)
      {
        // the device does not make the accelerations of this step after all
        g_dir.now = false;
        cudaStreamSynchronize(g_dir.st);
        gpu_tree_bring_();
        plain_copies();
      }
      if (g_dir.now) g_dir.n_step++;
      if (eos)
      {
        // the pressures and the temperatures to the arrays of the CPU (2: they are there, but for the ones that the CPU makes)
        CK(cudaStreamSynchronize(g_eos.st));
        int chk = g_it.check ? 1 : dpres ? 2 : 0;
        if (g_eos.hlist[1] == 0) (*g_eos.get)(g_eos.hback, g_eos.hback + n, g_eos.hlist, g_eos.hlist + EOSHEAD, &chk);
      }
      // (the call of the next step, now that the results of the pressure are in the arrays of the CPU: it writes the buffers they came in)
      if (g_it.early_queued && !g_it.check) int_early_launch();
      // The work the caller has for its CPUs while the devices are busy with phase B (work: a function or NULL).  It must read what the caller keeps
      // in its arrays and write nothing that this call writes (mvx.. udot, uijmax, divv) or reads from the CPU's arrays after this point.
      if (work && *work) (*work)();
      if (eos && g_it.check)
      {
        // (a test, SPHGPU_INTCHECK) the pressures of the device are the ones the CPU has just made
        std::vector<double> a(n);
        CK(cudaStreamSynchronize(g_dev[0].st));
        CK(cudaMemcpy(a.data(), g_fdev[0].por2, (size_t)n * 8, cudaMemcpyDeviceToHost));
        static long long ncalls = 0, nfew = 0, nbad = 0;
        ncalls++;
        nfew += g_eos.hlist[0];
        for (int i = p0 - 1; i < p0 - 1 + nt; i++)
          if (memcmp(&a[i], &por2[i], 8) != 0 && nbad++ == 0)
            fprintf(stderr, "StarSmasher (SPHGPU_INTCHECK): the pressure of particle %d differs between the device and the CPU: %.17g, %.17g\n", i + 1, a[i], por2[i]);
        if (nbad > 0) { fflush(stderr); abort(); }
        if (ncalls == 1 || ncalls % 100 == 0)
          fprintf(stderr, "SPHGPU_INTCHECK: the pressures of the device are the CPU's (%lld calls, %.1f particles a call left to the CPU)\n", ncalls, (double)nfew / ncalls);
      }
      if (g_it.early_queued) int_early_launch();
      int_early_go(!late);
      if (g_eos.on && g_eos.after) (*g_eos.after)();
      int_early_go(false);
      // with the data of the smoothing-length kernel only what a device touched comes back: the sums of those particles and the results of its targets
      if (cmp)
      {
        for (int k = 0; k < ndev; k++)
        {
          if (!used[k]) continue;
          Dev &d = g_dev[k];
          FDev &f = g_fdev[k];
          CK(cudaSetDevice(d.id));
          cudaStream_t st = d.st;
          CK(cudaStreamSynchronize(st));
          const int m = f.hcnt[0], sl = slice_of(nt, ndev, k);
          if (m > 0) k_tgather<<<nblocks(m, 128), 128, 0, st>>>(m, n, f.tidx, f.acc, f.tv);
          if (sl > 0) k_foutc<<<nblocks(sl, 128), 128, 0, st>>>(sl, g_bs.nlow, d.out, f.out, f.oc);
          CK(cudaMemcpyAsync(f.hacc, f.tv, (size_t)m * 6 * sizeof(double), cudaMemcpyDeviceToHost, st));
          CK(cudaMemcpyAsync(f.hidx, f.tidx, (size_t)m * sizeof(int), cudaMemcpyDeviceToHost, st));
          CK(cudaMemcpyAsync(f.hout, f.oc, (size_t)sl * sizeof(FOut), cudaMemcpyDeviceToHost, st));
          CK(cudaMemcpyAsync(f.hnlarge, f.nlarge, sizeof(int), cudaMemcpyDeviceToHost, st));
          if (k == 0) mark("f d2h", st);
        }
      }
      for (int k = 0; k < ndev; k++)
      {
        if (!used[k]) continue;
        CK(cudaSetDevice(g_dev[k].id));
        if (k == 0 && g_it.early_queued) CK(cudaEventSynchronize(g_it.evF));
        else CK(cudaStreamSynchronize(g_dev[k].st));
        if (!cmp) CK(cudaStreamSynchronize(g_fdev[k].stc));
      }
      g_it.arm.armed = false;
      const double tdev = now_ms();
      // nothing of the CPU has been changed up to here: the results now (the devices in order, so the sums do not depend on timing)
      double *outs[6] = {mvx, mvy, mvz, mgx, mgy, mgz};
      int first_used = -1;
      for (int k = 0; k < ndev; k++)
        if (used[k]) { first_used = k; break; }
      if (g_dir.now) *nlarge += *g_fdev[0].hnlarge;      // (the results are on their way to the arrays of the CPU, see gpu_sph_direct_wait_)
      else if (!cmp)
      {
        // one region of the threads for the six sums and for the results of the targets (none of these loops reads what another writes, and each takes the same share of its
        // index range for every thread, so no thread waits for another between them): a region costs the threads about 15 microseconds, ten times in the step it was 0.1 ms
        for (int k = 0; k < ndev; k++)
          if (used[k]) *nlarge += *g_fdev[k].hnlarge;
#pragma omp parallel
        {
          for (int a = 0; a < 6; a++)
          {
            double *dst = outs[a];
#pragma omp for schedule(static) nowait
            for (int q = 0; q < n; q++)
            {
              double s = g_fdev[first_used].hacc[(size_t)a * n + q];
              for (int k = first_used + 1; k < ndev; k++)
                if (used[k]) s = s + g_fdev[k].hacc[(size_t)a * n + q];
              dst[q] = s;
            }
          }
          // (the devices one after the other, as before: a particle is the target of one device only, but nothing here depends on that)
          for (int k = 0; k < ndev; k++)
          {
            if (!used[k]) continue;
            const FDev &f = g_fdev[k];
            const int nres = nts[k];
#pragma omp for schedule(static)
            for (int o = 0; o < nres; o++)
            {
              const FOut s = f.hout[o];
              if (s.p < 0) continue;
              udot[s.p] = s.udot;
              divv[s.p] = s.divv;
              if (!blocks || act[s.p]) uijmax[s.p] = s.uij;
            }
          }
        }
      }
      else
      {
        // With the data of the smoothing-length kernel a device holds +0.0 (the clearing) everywhere but at the particles it touched, so the sum of a particle is
        // that of the devices that touched it, added in the order of the devices, from the first one's value.  (The devices that did not touch it would add +0.0,
        // which changes a sum only if it is -0.0; no device's value is -0.0, see k_fpair and k_fscat: every sum there starts from +0.0 and a sum that comes out
        // as zero in round-to-nearest is +0.0, unless both terms are -0.0.)  The particles of one device are distinct, so the threads do not meet.
        for (int a = 0; a < 6; a++)
        {
          double *dst = outs[a];
#pragma omp parallel for schedule(static)
          for (int q = 0; q < n; q++) dst[q] = 0.0;
        }
        for (int k = first_used; k < ndev; k++)
        {
          if (!used[k]) continue;
          const FDev &f = g_fdev[k];
          const int m = f.hcnt[0];
          const double *v = f.hacc;      // six numbers for each touched particle, in the order of the list
          if (k == first_used)
          {
#pragma omp parallel for schedule(static)
            for (int j = 0; j < m; j++)
              for (int a = 0; a < 6; a++) outs[a][f.hidx[j]] = v[(size_t)j * 6 + a];
          }
          else
          {
#pragma omp parallel for schedule(static)
            for (int j = 0; j < m; j++)
              for (int a = 0; a < 6; a++) outs[a][f.hidx[j]] = outs[a][f.hidx[j]] + v[(size_t)j * 6 + a];
          }
        }
      }
      for (int k = 0; k < ndev && cmp; k++)      // (without cmp the loops above did this)
      {
        if (!used[k]) continue;
        const FDev &f = g_fdev[k];
        *nlarge += *f.hnlarge;
        const int nres = slice_of(nt, ndev, k);   // (with the data of the smoothing-length kernel only the targets of the device, in the order of its records)
#pragma omp parallel for schedule(static)
        for (int o = 0; o < nres; o++)
        {
          const FOut s = f.hout[o];
          if (s.p < 0) continue;
          udot[s.p] = s.udot;
          divv[s.p] = s.divv;
          if (!blocks || act[s.p]) uijmax[s.p] = s.uij;
        }
      }
      // the sums, the results of the targets and (with the smoothing-length kernel's data) the records are on the device as the integration there needs them: one device, every
      // particle a target (see IntState)
      int_early_go(true);
      g_it.f_ok = useb && ndev == 1 && !cmp && contig && !blocks && used[0] && nts[0] == nt && nt == n && !(g_it.arm_used && g_it.moved);
      g_it.f_n = n;
      g_it.f_nt = nt;
      CK(cudaSetDevice(g_dev[0].id));
      if (plev)
      {
        fprintf(stderr, "SPHGPU forces: %d targets, %lld entries, %d devices%s: devices %.2f ms, host %.2f ms, all %.2f ms\n", nt, ent[first_used], ndev,
                useb ? " (data of the smoothing-length kernel)" : "", tdev - tstart, now_ms() - tdev, now_ms() - tstart);
        if (plev >= 2) print_marks("forces phases (ms)");
      }
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *ierr = e.code;
      g_bs.valid = false;      // (what the device holds is of this step: nothing is to be made of it in the steps that the CPUs make from here on)
      g_dir.now = false;
      direct_quiet();
      if (g_it.early_wait)
      {
        g_it.early_wait = false;
        int_discard();
        g_it.pending = false;
        g_it.state_valid = false;
      }
      if (!g_dev.empty()) cudaSetDevice(g_dev[0].id);
    }
  }

  // ------------------------------------------------------------------------------------------------ the integration on the device (see IntState)

  // the device is not to go on by itself in the middle of this step after all
  void gpu_sph_int_disarm_() { g_it.arm.armed = false; }

  // 1 if the integration on the device is on (bit 1) and what SPHGPU_INTCHECK says (bit 2)
  void gpu_sph_int_flags_(int *fl)
  {
    int_env();
    *fl = (g_it.enabled ? 1 : 0) | (g_it.check ? 2 : 0);
  }

  // the value of the check for one particle (index from 1, 14 words): the Fortran side tests its own sum against this one before it relies on it
  void gpu_sph_int_hash14_(int *i, double *w, long long *out)
  {
    *out = (long long)ihash((long long)*i - 1, w);
  }

  // the counters: calls made in advance, collected, dropped because the sums differed, because the call that collects them was not the one expected, for another reason, and the
  // reasons for which none was made (index from 1: the integration is off, one device only, the forces left no data, no room, no gravity data, the rank has not all the particles, FECHECK)
  void gpu_sph_int_stats_(long long *s)
  {
    s[0] = g_it.n_go; s[1] = g_it.n_adopt; s[2] = g_it.n_hash; s[3] = g_it.n_params; s[4] = g_it.n_other;
    for (int k = 0; k < 7; k++) s[5 + k] = g_it.n_ref[k + 1];
    s[12] = g_it.n_ref[9];
    s[13] = g_it.n_early; s[14] = g_it.n_dtmis; s[15] = g_it.n_eref;
    s[16] = g_fa.n_queued; s[17] = g_fa.n_used; s[18] = g_it.n_dtdev; s[19] = g_it.n_dtwrong;
  }

  // the particles with more than CAP candidates that a block of threads solved, or tried to, all the particles that were left to the CPU, and CAP
  void gpu_sph_many_stats_(long long *s)
  {
    s[0] = g_nmany;
    s[1] = g_nleft;
    s[2] = CAP;
  }

  // The arrays of the CPU that the device may write (see Direct), each of nmax numbers: called before the first gpu_sph_rhoh_, which registers them
  void gpu_sph_direct_arrays_(int *nmax, double *vxdot, double *vydot, double *vzdot, double *gx, double *gy, double *gz, double *grpot, double *udot, double *uijmax, double *divv, double *por2,
                              double *temp, double *x, double *y, double *z, double *vx, double *vy, double *vz, double *u, double *vxo, double *vyo, double *vzo, double *uo)
  {
    if (g_dir.known) return;
    double *sv[11] = {x, y, z, vx, vy, vz, u, vxo, vyo, vzo, uo};
    for (int k = 0; k < 11; k++) g_dir.sv[k] = sv[k];
    g_dir.nmax = (size_t)*nmax;
    double *v[3] = {vxdot, vydot, vzdot}, *g[4] = {gx, gy, gz, grpot};
    for (int k = 0; k < 3; k++) g_dir.vdot[k] = v[k];
    for (int k = 0; k < 4; k++) g_dir.g[k] = g[k];
    g_dir.udot = udot; g_dir.uij = uijmax; g_dir.divv = divv; g_dir.por2 = por2; g_dir.temp = temp;
    g_dir.known = true;
  }

  // Before the forces: whether the caller takes the accelerations that the device makes
  void gpu_sph_direct_ask_(int *yes) { g_dir.ask = *yes != 0; }

  // After the forces (or in them, once the kernels are queued): 1 if the accelerations, du/dt, uijmax, div v and the gravity of this step are on their way to the arrays of the CPU
  void gpu_sph_direct_now_(int *yes) { *yes = g_dir.now ? 1 : 0; }

  // Waits for them: what=1 the accelerations, du/dt, uijmax and div v; 2 the potential too; 3 the gravity too.  Returns at once when nothing is on its way
  void gpu_sph_direct_wait_(int *what)
  {
    if (!g_dir.got) return;
    cudaError_t e = *what == 2 ? cudaSuccess : direct_rest();
    if (e == cudaSuccess) e = cudaEventSynchronize(*what <= 1 ? g_dir.evV : *what == 2 ? g_dir.evW : g_dir.evG);
    if (e != cudaSuccess) direct_stop("the results", e);
    if (*what >= 3) direct_quiet();
  }

  // The state of the next step (Direct::sv), which the device has made with the step dt that the CPU found: ok=1 if it is on its way to the arrays of the CPU, which must not read or write them until
  // gpu_sph_state_wait_ says that they are there.  With ok=0 nothing has been done
  void gpu_sph_state_(int *n_, double *dt, int *ok)
  {
    *ok = 0;
    if (!g_dir.st_on || !g_dir.got || !g_dir.held || !g_it.pending || !g_it.early_started || g_it.n != *n_ || memcmp(dt, &g_it.early_dt, 8) != 0) return;
    const Dev &d = g_dev[0];
    const FDev &f = g_fdev[0];
    const double *a[11] = {d.x, d.y, d.z, f.vx, f.vy, f.vz, d.u, g_it.vxo, g_it.vyo, g_it.vzo, g_it.uo};
    cudaError_t e = cudaSetDevice(d.id);
    // When the CPU makes the tree of the gravity it waits for the positions, and they are sent at once.  When the device makes it (g_move) nobody waits for them, and they are sent after the sort of the
    // next step: that is some thirty short kernels, each of which has to be fetched from the memory of the CPU, and behind these copies on the same link they take up to 2.3 times longer
    if (e == cudaSuccess) e = cudaStreamWaitEvent(g_dir.st, g_move ? g_it.evB : g_it.evK, 0);
    for (int k = 0; k < 11 && e == cudaSuccess; k++)
    {
      e = cudaMemcpyAsync(g_dir.sv[k], a[k], (size_t)*n_ * 8, cudaMemcpyDeviceToHost, g_dir.st);
      if (k == 2 && e == cudaSuccess) e = cudaEventRecord(g_dir.evPos, g_dir.st);
    }
    if (e == cudaSuccess) e = cudaEventRecord(g_dir.evAll, g_dir.st);
    if (e != cudaSuccess) direct_stop("the state", e);
    g_dir.held = false;
    g_dir.st_got = true;
    g_dir.n_state++;
    *ok = 1;
  }

  // Waits for the state: what=1 the positions, 2 all of it
  void gpu_sph_state_wait_(int *what)
  {
    state_here(*what >= 2);
  }

  // nvpred=2 or 3: the accelerations that the predictor of the step nit was made with, a(nit-1) and a(nit-2) (vpax.. and vqax.. in velpred.f90), which only the device has when it has made
  // the predictor (gpu_sph_state_).  The kernel that makes the next one leaves these two alone
  void gpu_sph_vpget_(int *n_, int *nit, double *ax, double *ay, double *az, double *bx, double *by, double *bz)
  {
    double *o[6] = {ax, ay, az, bx, by, bz};
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    for (int q = 0; q < 2; q++)
    {
      int s = -1;
      for (int r = 2; r >= 0; r--) if (g_it.ptag[g_it.ps[r]] == *nit - 1 - q) s = g_it.ps[r];
      if (s < 0)
      {
        fprintf(stderr, "StarSmasher (SPH on the GPU): the accelerations of the step %d, for nvpred, are not on the device\n", *nit - 1 - q);
        fflush(stderr);
        exit(EXIT_FAILURE);
      }
      for (int a = 0; a < 3 && e == cudaSuccess; a++) e = cudaMemcpy(o[3 * q + a], g_it.pa[3 * s + a], (size_t)*n_ * 8, cudaMemcpyDeviceToHost);
    }
    if (e != cudaSuccess) direct_stop("the last accelerations", e);
  }

  // The gravity that the device used was not the final one: the sums of the pairs of this step, as gpu_sph_forces_ gives them, for the CPU to make the accelerations
  void gpu_sph_direct_undo_(int *n_, double *mvx, double *mvy, double *mvz, double *mgx, double *mgy, double *mgz)
  {
    cudaError_t e = direct_rest();      // (du/dt and uijmax are right)
    if (e != cudaSuccess) direct_stop("the results", e);
    direct_quiet();
    g_dir.n_undo++;
    double *o[6] = {mvx, mvy, mvz, mgx, mgy, mgz};
    e = cudaSetDevice(g_dev[0].id);
    for (int k = 0; k < 6 && e == cudaSuccess; k++) e = cudaMemcpy(o[k], g_dir.acc + (size_t)k * *n_, (size_t)*n_ * 8, cudaMemcpyDeviceToHost);
    if (e != cudaSuccess) direct_stop("the sums of the pairs", e);
  }

  // the particles that the last call of gpu_sph_rhoh_ left to the CPU (from 1, in increasing order), if they are known without looking at the flags (m=-1: they are not)
  void gpu_sph_left_(int *m, int *list)
  {
    *m = -1;
    if (!g_dir.on || !g_dir.leftok) return;
    *m = (int)g_dir.left.size();
    for (int j = 0; j < *m; j++) list[j] = g_dir.left[j] + 1;
  }

  // the steps whose results went straight to the arrays of the CPU, those among them of which the CPU made the accelerations, and those at whose end it took the state of the next step; the visits of
  // the tree of the gravity that were queued before the CPU asked for them (gravity_ahead), and those that it then asked for
  void gpu_sph_direct_stats_(long long *s)
  {
    s[0] = g_dir.n_step; s[1] = g_dir.n_undo; s[2] = g_dir.n_state;
    gpu_tree_ahead_stats_(s + 3);
  }

  // yes=1 if the results of the call of gpu_sph_rhoh_ that is running are in the memory of the host (asked by the construction of the tree of the gravity, which is the work of
  // that call: the CPUs leave the rest of it for later and give the device the forces first).  SPHGPU_TREESPLIT=0: never; =1: always (tests; the same bits)
  void gpu_sph_solved_(int *yes)
  {
    static const char *e = getenv("SPHGPU_TREESPLIT");
    *yes = 0;
    if (!g_ready || !g_rhoh_queued || g_dev.size() != 1) return;
    if (e) { *yes = atoi(e) != 0; return; }
    *yes = cudaEventQuery(g_dev[0].evC[0]) == cudaSuccess;      // (an error is found again, and reported, by the wait for the results)
  }

  // The tree of the gravity (gravtree.f90) asks whether the device can make the particles of the visit.  ok=2: it holds those of now (while gpu_sph_forces_ calls the gravity); 1: it will, if the forces of
  // this step go as they should; 0: no
  void gpu_sph_tree_src_(int *n, int *ok)
  {
    *ok = 0;
    if (!tsrc_enabled() || !g_ready || g_dev.size() != 1) return;
    *ok = tsrc_n == *n ? 2 : 1;
  }

  // The particles of the visit (gpu_tree_launch_), queued on the stream of the tree library, the default one
  void gpu_sph_tree_fill_(int n, const int *gind, const double *org, float4 *pa, float4 *pb)
  {
    try
    {
      if (tsrc_n != n) throw SphError(3, "the particles of the tree of the gravity are not on the device");
      if (tsrc_ev) CK(cudaStreamWaitEvent(0, tsrc_ev, 0));
      k_tree_fill<<<nblocks(n, 256), 256>>>(n, gind, g_fdev[0].pos, g_fdev[0].inv, g_dev[0].out, org[0], org[1], org[2], pa, pb);
      CK(cudaGetLastError());
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
  }

  // ngravdevtree=1, the tree of the gravity made on the device: ok=2 if the device holds the n particles in the order of the curve, with the positions that the last smoothing lengths were solved for;
  // 1 if it may after the call that is running; 0: no
  void gpu_sph_tree_held_(int *n, int *ok)
  {
    *ok = 0;
    if (!g_ready || g_dev.size() != 1) return;
    *ok = tsrc_n == *n || (g_bs.valid && g_bs.n == *n && g_bs.nlow == 0 && g_bs.nown == *n) ? 2 : 1;
  }

  // The number of the data (g_tid) that the tree is made from, if its smoothing lengths are the ones of the records; 0 if they are those of the CPU
  long long gpu_sph_tree_id_(int n) { return tsrc_n == n ? g_tid : 0; }

  // The particles of that tree and their order, queued on the stream of the tree library (the default one), where their keys are and the number of the order (see Order).  hp: the smoothing lengths of the CPU, read if the records of the
  // device may not be the final ones (when the gravity is not started from the forces: the CPU solves some of the particles)
  void gpu_sph_tree_curve_(int n, const double *hp, float4 *pa, float4 *pb, int *gind, const unsigned long long **key, long long *order)
  {
    static double *th = 0;
    static size_t thcap = 0;
    try
    {
      int ok = 0;
      gpu_sph_tree_held_(&n, &ok);
      if (ok != 2) throw SphError(3, "the particles of the tree of the gravity are not on the device");
      Dev &d = g_dev[0];
      const bool own = tsrc_n == n;
      if (own)
      {
        if (tsrc_ev) CK(cudaStreamWaitEvent(0, tsrc_ev, 0));
      }
      else
      {
        if ((size_t)n > thcap)
        {
          dfree(th);
          thcap = 0;
          dmalloc(th, (size_t)n + n / 8);
          thcap = (size_t)n + n / 8;
        }
        CK(cudaMemcpy(th, hp, (size_t)n * 8, cudaMemcpyHostToDevice));
      }
      k_tree_curve<<<nblocks(n, 256), 256>>>(n, d.idb, d.rec, d.frec, d.out, own ? 0 : th, d.bb, pa, pb, gind);
      CK(cudaGetLastError());
      *key = d.keyb;
      *order = g_order.id;
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
  }

  // The order of the tree of the gravity of this step: gind of gravtree.f90 (the particle, from 1, at each place of the tree).  Only the address is kept: the integration on the device copies
  // the array when it needs it (from the forces, while the CPU waits for them), and nothing writes it before the end of the step (the tree is made again in the next).
  void gpu_sph_int_gind_(int *gind, int *n_)
  {
    g_it.ginv_valid = false;
    int_env();
    if (!g_it.enabled) return;
    g_it.gind = gind;
    g_it.ginv_n = *n_;
    g_it.ginv_valid = true;
  }

  // ngravevery>1: every how many steps the gravity is calculated, the number of the last calculation (that of this step, if it makes one) and the two weights of the prediction (gravrate.f90)
  void gpu_sph_int_grav_(int *every, int *nev, double *a1, double *a2)
  {
    g_it.gevery = *every;
    g_it.gnev = *nev;
    g_it.ga1 = *a1;
    g_it.ga2 = *a2;
  }

  // on=1: the next forces make the pressure on the device if they can (see EosState); 2: they also have to start the gravity.  mu: the mean molecular weights; c: the constants in the order of EosPar; need, few, get, grav, after: see EosState
  void gpu_sph_eos_(int *on, double *mu, double *c, void (**need)(void), void (**few)(int *, int *, double *), void (**get)(double *, double *, int *, int *, int *), void (**grav)(void),
                    void (**after)(void))
  {
    g_eos.on = *on != 0;
    g_eos.mu = mu;
    memcpy(&g_eos.p, c, sizeof(EosPar));
    g_eos.need = *need;
    g_eos.few = *few;
    g_eos.get = *get;
    g_eos.late = *on == 2;
    g_eos.grav = *grav;
    g_eos.after = *after;
  }

  // nrelax=1: the drag of relax.f (on=0: none)
  void gpu_sph_int_drag_(int *on, double *ospin, double *tdrag)
  {
    g_it.drag = *on != 0;
    g_it.ospin = *ospin;
    g_it.tdrag = *tdrag;
  }

  // the numbers of steepfac (balAV3.f), for the forces made from now on
  void gpu_sph_steep_(double *sk, double *sc, double *sf) { g_steep[0] = *sk; g_steep[1] = *sc; g_steep[2] = *sf; }

  // on=1: the tree of the gravity is made of the cells of the curve (ngravdevtree=1), and their grid moves (k_bbox_final)
  void gpu_sph_tree_grid_(int *on) { g_move = *on != 0; }

  // Whether the smoothing lengths of this step (step) and those of the next (next) make the order of the curve (0) or may hold the one of before (1); step=-1: what comes is not a step (see Order)
  void gpu_sph_order_(int *step, int *next) { g_order.step = *step; g_order.next = *next; }

  // the steps that made the order and those that held it
  void gpu_sph_order_stats_(long long *s) { s[0] = g_order.made; s[1] = g_order.held; }

  // the smoothing-length solve (rho_and_h): how much longer than the tolerance the Newton step that ends it may be, and the longest step before the root is bracketed
  void gpu_sph_hnewton_(double *hnr, double *hdrift)
  {
    g_hnr = *hnr;
    g_hdrift = *hdrift;
  }

  // nvpred=2 or 3 (velpred.f90): nvpred, how many accelerations of the steps before there are, the length of the step before this one, and the CPU's arrays of them (nothing writes them until
  // the next predictor); nit: the step that is being made
  void gpu_sph_int_vpred_(int *np, int *kept, double *dt2, double *ax, double *ay, double *az, double *bx, double *by, double *bz, int *nit)
  {
    g_it.vtag = *nit;
    g_it.vp = *np;
    g_it.vkept = *kept;
    g_it.vdt2 = *dt2;
    double *a[6] = {ax, ay, az, bx, by, bz};
    for (int k = 0; k < 6; k++) g_it.hpa[k] = a[k];
  }

  // Before the forces of a step: what the device needs to go on by itself from them (see IntState).  cb: Fortran, the exact dt from the candidates (gi_dtcand_cb).  The arrays are the
  // CPU's, read only to give the device the old velocities when it does not hold them and, with SPHGPU_INTCHECK, to compare.  With armed=0 nothing is done in the middle of the step.
  void gpu_sph_int_arm_(int *armed, int *n_, int *nlow_, int *nup_, double *dth_, double *skin_, int *skiplist_, double *hfloor_, int *nnopt_, int *nselfg_, int *ngrav_, double *cn,
                        double *dtforce_, double *vxo, double *vyo, double *vzo, double *uo, double *vxdot, double *vydot, double *vzdot, double *udot, double *uijmax, double *divv,
                        void (**cb)(int *, double *, double *, int *))
  {
    int_env();
    IntArm &A = g_it.arm;
    A.armed = (*armed != 0) && g_it.enabled && !g_it.nodt;
    g_it.early_started = false;
    if (!A.armed) return;
    A.n = *n_; A.nlow = *nlow_ - 1; A.nup = *nup_; A.dth = *dth_; A.skin = *skin_; A.skiplist = *skiplist_; A.hfloor = *hfloor_; A.nnopt = *nnopt_; A.nselfg = *nselfg_; A.ngrav = *ngrav_;
    for (int k = 0; k < 4; k++) A.cn[k] = cn[k];
    A.dtforce = *dtforce_;
    A.vxo = vxo; A.vyo = vyo; A.vzo = vzo; A.uo = uo; A.vxdot = vxdot; A.vydot = vydot; A.vzdot = vzdot; A.udot = udot; A.uijmax = uijmax; A.divv = divv;
    A.cb = cb ? *cb : 0;
  }

  // The step is over (the forces, the gravity and tstep are done: dt is the step of the next one): the device goes on by itself (see IntState): accelerations, corrector of this step,
  // predictor of the next, build of the tree of boxes and the kernel of the smoothing lengths of the next step, and the copies of its results if the call that collects them
  // will want them.  If the device went on from the candidates of dt in the middle of the step, this only checks that the dt tstep found is the one it used.  The arrays after ngrav are the
  // CPU's (see gpu_sph_int_arm_).  status: 0 queued, else the reason why not (see gpu_sph_int_stats_); nothing has changed on the device or on the CPU then.
  void gpu_sph_int_go_(int *n_, int *nlow_, int *nup_, double *dt_, double *dth_, double *dthnew_, double *skin_, int *skiplist_, double *hfloor_, int *nnopt_, int *nselfg_,
                       int *ngrav_, double *vxo, double *vyo, double *vzo, double *uo, double *vxdot, double *vydot, double *vzdot, double *udot, double *uijmax, double *divv,
                       int *status)
  {
    *status = 0;
    int_env();
    try
    {
      if (g_it.pending && g_it.early_started)
      {
        g_it.early_started = false;
        if (memcmp(dt_, &g_it.early_dt, 8) == 0) return;      // the device is on its way with the right step
        g_it.n_dtmis++;
        int_discard();
        g_it.f_ok = false;      // (the arrays of the device have gone on)
      }
      if (g_it.pending) int_discard();
      g_it.adopt = false;
      IntArm &A = g_it.arm;
      A.n = *n_; A.nlow = *nlow_ - 1; A.nup = *nup_; A.dth = *dth_; A.skin = *skin_; A.skiplist = *skiplist_; A.hfloor = *hfloor_; A.nnopt = *nnopt_; A.nselfg = *nselfg_; A.ngrav = *ngrav_;
      A.vxo = vxo; A.vyo = vyo; A.vzo = vzo; A.uo = uo; A.vxdot = vxdot; A.vydot = vydot; A.vzdot = vzdot; A.udot = udot; A.uijmax = uijmax; A.divv = divv;
      const int why = int_prepare(false);
      if (why)
      {
        *status = why;
        g_it.n_ref[why]++;
        g_it.state_valid = false;
        return;
      }
      int_launch(*dt_, *dthnew_, 0);
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      *status = 9;
      g_it.n_ref[9]++;
      int_discard();
      g_it.pending = false;
      g_it.state_valid = false;
      if (e.code == 4) g_it.enabled = false;      // no room: the integration on the device is off for the rest of the run
      cudaGetLastError();
      if (!g_dev.empty()) cudaSetDevice(g_dev[0].id);
    }
  }

  // rho_and_h is done: a call that was made in advance and was not collected is dropped
  void gpu_sph_int_drop_()
  {
    int_discard();
  }

  // At the smoothing lengths of the next step: the sum of the CPU's data (made in its predictor loop) against the device's, and the arguments of the call that is about to be made
  // against what the call made in advance assumed.  adopt=1: the results already on their way are the ones the call is going to collect (gpu_sph_rhoh_ does it); else the call made in
  // advance is dropped (the device has finished with it) and the next call is the plain one.  The arrays: the CPU's, for SPHGPU_INTCHECK.  trust=1: the CPU has taken its data from the device
  // (gpu_sph_state_), and there is no sum of its own to compare
  void gpu_sph_int_check_(int *n_, int *nlow_, int *nup_, double *dt, double *skin, int *skiplist, double *hfloor, int *nnopt, int *nselfg, long long *hosthash, double *x,
                          double *y, double *z, double *vx, double *vy, double *vz, double *u, double *vxo, double *vyo, double *vzo, double *uo, double *hp, double *divv,
                          double *am, int *trust, int *adopt)
  {
    *adopt = 0;
    g_it.adopt = false;
    if (!g_it.pending) return;
    try
    {
      const int n = *n_, nlow = *nlow_ - 1, nup = *nup_;
      Dev &d = g_dev[0];
      FDev &f = g_fdev[0];
      CK(cudaSetDevice(d.id));
      unsigned long long hd = (unsigned long long)*hosthash;
      if (!*trust)
      {
        CK(cudaEventSynchronize(g_it.evX));
        hd = *g_it.hhash;
      }
      const bool same = n == g_it.n && nlow == g_it.nlow && nup == g_it.nup && memcmp(dt, &g_it.dt, 8) == 0 && memcmp(skin, &g_it.skin, 8) == 0 && *skiplist == g_it.skiplist &&
                        memcmp(hfloor, &g_it.hfloor, 8) == 0 && *nnopt == g_it.nnopt && *nselfg == g_it.nselfg && std::max(g_order.step, 0) == g_it.hold;
      if (g_it.check)
      {
        CK(cudaStreamSynchronize(d.st));
        if (!same) { fprintf(stderr, "StarSmasher (SPHGPU_INTCHECK): the call made in advance assumed other arguments than the call that collects it\n"); fflush(stderr); abort(); }
        const struct { const char *nm; const double *dv, *hv; } arr[] = {
          {"x", d.x, x}, {"y", d.y, y}, {"z", d.z, z}, {"vx", f.vx, vx}, {"vy", f.vy, vy}, {"vz", f.vz, vz}, {"u", d.u, u}, {"the old vx", g_it.vxo, vxo}, {"the old vy", g_it.vyo, vyo},
          {"the old vz", g_it.vzo, vzo}, {"the old u", g_it.uo, uo}, {"h", d.hp, hp}, {"div v", d.divv, divv}, {"the mass", d.am, am},
          {"the x acceleration", g_it.dax, g_it.arm.vxdot}, {"the y acceleration", g_it.day, g_it.arm.vydot}, {"the z acceleration", g_it.daz, g_it.arm.vzdot},
          {"du/dt", g_it.udot, g_it.arm.udot}, {"uijmax", g_it.uij, g_it.arm.uijmax}};
        for (size_t k = 0; k < sizeof arr / sizeof arr[0]; k++) int_cmp(arr[k].nm, arr[k].dv, arr[k].hv, n, 0);
        if ((long long)hd != *hosthash)
        {
          fprintf(stderr, "StarSmasher (SPHGPU_INTCHECK): the arrays are the same but the sums of the check differ: device %016llx, CPU %016llx\n", hd, (unsigned long long)*hosthash);
          fflush(stderr);
          abort();
        }
      }
      if (!same || (long long)hd != *hosthash)
      {
        if (!same) g_it.n_params++; else g_it.n_hash++;
        int_discard();
        if (++g_it.nbad >= 8)
        {
          g_it.enabled = false;
          fprintf(stderr, "StarSmasher (SPH on the GPU): the integration on the device is turned off: the data of the CPU were not what it went on from in 8 steps in a row\n");
        }
        return;
      }
      g_it.nbad = 0;
      g_it.adopt = true;
      *adopt = 1;
    }
    catch (const SphError &e)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): %s\n", e.what());
      g_it.n_other++;
      int_discard();
    }
  }
}
