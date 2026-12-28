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
// A particle with more than CAP candidates is left to a kernel of its own (k_many), which makes the same bits, and to the CPU (flag) if it has too many for that one too: a rule that depends on the
// particles only.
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
extern "C" int gpu_tree_again_();
extern "C" int gpu_tree_redo_();
extern "C" void gpu_tree_redone_();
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

constexpr int CAP = 128;      // most candidates of one particle on the GPU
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
// SPHGPU_LATEERROR=K (a test of the code): the K-th call of the forces ends with an error when the device has already gone on with the next step.  The lists of this one are lost then: the run stops
void late_error_asked()
{
  static const int k = getenv("SPHGPU_LATEERROR") ? atoi(getenv("SPHGPU_LATEERROR")) : 0;
  static int calls = 0;
  if (k > 0 && ++calls == k) throw SphError(4, "an error asked for with SPHGPU_LATEERROR");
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

// The tables of the kernel for the sums in single precision: cubic polynomials of r/h on NCUB intervals (4 KB for each function, which stay in the cache of the threads)
constexpr int NCUB = 256;

struct Rec;
// what the kernels read (by value)
int g_form[2] = {0, 0};      // the tables of gpu_sph_tables_ and those of gpu_sph_ftables_ are the ones of the formulas (form_same)
// are the formulas used?  (one smoothing length: hfloor 0.)  SPHGPU_NOFORM=1: the tables, for comparisons
bool forms_on(double hfloor)
{
  static const bool off = getenv("SPHGPU_NOFORM") != NULL;
  return g_form[0] && g_form[1] && hfloor == 0.0 && !off;
}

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
  // have been taken; lroom: the entries that the lists of the chunk have room for.  In single precision nmany[512] is not 0 if a group of k_solve_sg found no room (see more_room)
  int *manyq, *nmany;
  int mcap;           // (a test) the most candidates that k_many takes with the usual margin of the search (see many_cand)
  // the particles that have too many candidates for k_many too (0: they are left to the CPU): k_huge takes them; nmany[768]: how many, nmany[1024]: how many have been taken.  mhuge (a test): the most
  // candidates that k_many takes
  int *hugeq, mhuge;
  int lroom;
  // ngpusphprec=2 (k_solve_sg): what the rounding of frec left out, and the mass; the tables of the kernel as cubics of r/h
  const float4 *flo, *cubg, *cubw;
  // k_solve_sg: the lowest level of the tree of boxes with up to SG_TOP nodes; the velocities in the order of the curve, and the masses; sgc: the groups taken, the records made, the entries of ulist,
  // the records in recq
  int ltop;
  const float4 *v4;
  int *sgc;
  // All the particles are the rank's, on one device (lplace=1): the lists hold the place of a neighbour on the curve, from 1, instead of its number.  The records of the groups (Rec), their unions and
  // the places of the neighbours in them (one byte for each entry of the lists, at the same place); the records whose first loop of the forces is left to k_rown; the results of that loop, made here
  // if ownnow=1 (the velocities are there), with the table of the pressure (FView::cub) and its nav3
  int lplace, ownnow, nav3, ucap;      // (ucap: the entries of ulist for each particle of the chunk)
  Rec *recs;
  int *ulist, *recq;
  unsigned char *uidx;
  float4 *own;
  const float4 *cubf;
  float f_hfloor, f_hnr, f_dxfrac, f_nnopt;      // the same in single precision
  int samet;                       // hfloor is 0
};

// Numbers from one precision to the other by their bits (to single: rounded to the nearest; what is too small becomes 0): the device converts them with its units for double precision, of which most
// devices have few
__device__ __forceinline__ float flt_rn(double d)
{
  const unsigned long long b = (unsigned long long)__double_as_longlong(d), a = b & 0x7FFFFFFFFFFFFFFFULL;
  const unsigned f = (unsigned)(a >> 29) - 0xC0000000u, r = f + (((unsigned)a & 0x1FFFFFFFu) + (f & 1u) > 0x10000000u ? 1u : 0u), e = (unsigned)(a >> 52);
  return __uint_as_float(((unsigned)(b >> 32) & 0x80000000u) | (e <= 896u ? 0u : e >= 1151u ? 0x7f800000u : r));
}
// d >= 0 as the sum of two numbers in single precision, the nearest one and the rest: the bits of (float)d and of (float)(d - (double)(float)d)
__device__ __forceinline__ void flt_two(double d, float &f, float &g)
{
  const unsigned long long b = (unsigned long long)__double_as_longlong(d);
  const unsigned e = (unsigned)(b >> 52), l = (unsigned)b & 0x1FFFFFFFu;
  if (e > 948u && e < 1150u)
  {
    const unsigned t = (unsigned)(b >> 29) - 0xC0000000u, up = l + (t & 1u) > 0x10000000u ? 1u : 0u;
    f = __uint_as_float(t + up);
    g = (float)((int)l - (int)(up << 29)) * __uint_as_float((e - 948u) << 23);      // (its unit is that of the last bit of d)
  }
  else
  {
    f = (float)d;
    g = (float)(d - (double)f);
  }
}
__device__ __forceinline__ double dbl_of(float x)
{
  const unsigned b = __float_as_uint(x), e = (b >> 23) & 255u;
  const unsigned hi = e == 0u ? 0u : e == 255u ? ((b & 0x7fffffu) ? 0x7ff80000u : 0x7ff00000u) : ((b & 0x7fffffffu) >> 3) + (896u << 20);
  return __hiloint2double((int)((b & 0x80000000u) | hi), e == 0u || e == 255u ? 0 : (int)(b << 29));
}
// an integer in the order of the numbers (neg: of their opposites)
__device__ __forceinline__ long long en_key(double v, bool neg)
{
  long long b = __double_as_longlong(v);
  if (neg) b ^= (long long)0x8000000000000000ULL;
  if ((b & 0x7FFFFFFFFFFFFFFFLL) == 0) b = 0;
  return b ^ ((b >> 63) & 0x7FFFFFFFFFFFFFFFLL);
}
__device__ __forceinline__ double en_val(long long k) { return __longlong_as_double(k ^ ((k >> 63) & 0x7FFFFFFFFFFFFFFFLL)); }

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
// cells up to twice as large.  The error of the force of a tree depends on where its cells are.  With cells that stand still it has the same sign step after step, and the angular momentum of two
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

// what the single precision copy leaves out (ngpusphprec=2), and the mass
__global__ void k_gather_lo(int n, const int *perm, const double *x, const double *y, const double *z, const double *am, const double *bb, float4 *flo)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  const int j = perm[k];
  const double p[3] = {x[j] - bb[0], y[j] - bb[1], z[j] - bb[2]};
  flo[k] = make_float4((float)(p[0] - (double)(float)p[0]), (float)(p[1] - (double)(float)p[1]), (float)(p[2] - (double)(float)p[2]), (float)am[j]);
}

// the velocities (0: they are not there) in the order of the curve, and the mass
__global__ void k_gather_v(int n, const int *perm, const double *vx, const double *vy, const double *vz, const float4 *flo, float4 *v4)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  const int j = perm[k];
  v4[k] = vx ? make_float4((float)vx[j], (float)vy[j], (float)vz[j], flo[k].w) : make_float4(0.0f, 0.0f, 0.0f, flo[k].w);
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

// The particles in the order of the curve, when the device has just made them and all of them are the rank's: k_gather, k_gather_lo, k_gather_v (vel=1: the velocities are wanted), k_leafbox and k_upbox for
// three levels above the leaves in one kernel, with the same numbers.  A particle is read from two packed records (pos: x y z and the mass; vel: the velocity and u), not from eight arrays
struct BoxLev { int n, off[MAXLEV], cnt[MAXLEV]; };
enum { GAT = 512, GATL = 4 };       // the threads of a block, one for each particle: 64 leaves, so a node of the level GATL-1
__device__ __forceinline__ void box_join(float *lo, float *hi, int o)
{
#pragma unroll
  for (int q = 0; q < 3; q++)
  {
    lo[q] = fminf(lo[q], __shfl_xor_sync(0xffffffffu, lo[q], o));
    hi[q] = fmaxf(hi[q], __shfl_xor_sync(0xffffffffu, hi[q], o));
  }
}
__device__ __forceinline__ void box_put(const BoxLev &L, float4 *box, int l, int i, const float *lo, const float *hi)
{
  if (l >= L.n || i >= L.cnt[l]) return;
  box[2 * (L.off[l] + i)] = make_float4(lo[0], lo[1], lo[2], 0.0f);
  box[2 * (L.off[l] + i) + 1] = make_float4(hi[0], hi[1], hi[2], 0.0f);
}
__global__ void k_gather_all(int n, const int *perm, const D4 *pos, const D4 *vel, int wv, const double *bb, D4 *rec, float4 *frec, float4 *flo, float4 *v4, const BoxLev L, float4 *box)
{
  __shared__ float S[GAT / 32][6];
  const int t = threadIdx.x, b = blockIdx.x, k = b * GAT + t, w = t >> 5;
  float lo[3], hi[3];
#pragma unroll
  for (int q = 0; q < 3; q++) { lo[q] = 1.0e38f; hi[q] = -1.0e38f; }
  if (k < n)
  {
    const int j = perm[k];
    const D4 p = pos[j], v = vel[j];
    float g[3];
    flt_two(p.x - bb[0], lo[0], g[0]); flt_two(p.y - bb[1], lo[1], g[1]); flt_two(p.z - bb[2], lo[2], g[2]);
    const float m = flt_rn(p.w);
    rec[k] = p;
    frec[k] = make_float4(lo[0], lo[1], lo[2], __uint_as_float(((unsigned)j << 1) | ((__double_as_longlong(v.w) & 0x7FFFFFFFFFFFFFFFLL) != 0 ? 1u : 0u)));
    flo[k] = make_float4(g[0], g[1], g[2], m);
    v4[k] = wv ? make_float4(flt_rn(v.x), flt_rn(v.y), flt_rn(v.z), m) : make_float4(0.0f, 0.0f, 0.0f, m);
#pragma unroll
    for (int q = 0; q < 3; q++) hi[q] = lo[q];
  }
  for (int o = 1; o < LEAF; o <<= 1) box_join(lo, hi, o);
  if ((t & (LEAF - 1)) == 0) box_put(L, box, 0, k / LEAF, lo, hi);
  for (int o = LEAF; o < 32; o <<= 1) box_join(lo, hi, o);
  if ((t & 31) == 0)
  {
    box_put(L, box, 1, k / 32, lo, hi);
#pragma unroll
    for (int q = 0; q < 3; q++) { S[w][q] = lo[q]; S[w][3 + q] = hi[q]; }
  }
  __syncthreads();
  if (w == 0)
  {
    // (a thread for each warp)
#pragma unroll
    for (int q = 0; q < 3; q++) { lo[q] = t < GAT / 32 ? S[t % (GAT / 32)][q] : 1.0e38f; hi[q] = t < GAT / 32 ? S[t % (GAT / 32)][3 + q] : -1.0e38f; }
    box_join(lo, hi, 1); box_join(lo, hi, 2);
    if (t < GAT / 32 && (t & 3) == 0) box_put(L, box, 2, (k - t) / 128 + t / 4, lo, hi);
    box_join(lo, hi, 4); box_join(lo, hi, 8);
    if (t == 0) box_put(L, box, 3, b, lo, hi);
  }
}
static_assert(LEAF == 8 && BR == 4, "k_gather_all is written for leaves of 8 particles and nodes of 4");
// the levels from l0 on, in one block
__global__ void k_boxtop(int l0, const BoxLev L, float4 *box)
{
  for (int l = l0; l < L.n; l++)
  {
    for (int i = threadIdx.x; i < L.cnt[l]; i += blockDim.x)
    {
      const int c0 = BR * i, c1 = min(c0 + BR, L.cnt[l - 1]);
      float lo[3] = {1.0e38f, 1.0e38f, 1.0e38f}, hi[3] = {-1.0e38f, -1.0e38f, -1.0e38f};
      for (int c = c0; c < c1; c++)
      {
        const float4 a = box[2 * (L.off[l - 1] + c)], h = box[2 * (L.off[l - 1] + c) + 1];
        lo[0] = fminf(lo[0], a.x); lo[1] = fminf(lo[1], a.y); lo[2] = fminf(lo[2], a.z);
        hi[0] = fmaxf(hi[0], h.x); hi[1] = fmaxf(hi[1], h.y); hi[2] = fmaxf(hi[2], h.z);
      }
      box_put(L, box, l, i, lo, hi);
    }
    __syncthreads();
  }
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
static_assert(CAP <= 128, "the merge sort of collect has four passes (runs of 8 to 128)");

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

// The search as it was before: the test in double precision inside the visit and an insertion sort of the candidates.  It is the way of a search with more
// than CAP places through the single precision test, which finds out whether the candidates are more than CAP (a place that passes is not always a
// candidate) and gives them when they are not.
__device__ int collect_by_insertion(const View &V, double xi, double yi, double zi, double Rc2, unsigned *ck, double *cd, int st)
{
  if (!(Rc2 < 1e300)) return -1;
  const double R = sqrt(Rc2);
  // the single precision tests can only let too many through: the radius has a margin for the rounding of the positions
  // (relative to the largest side of the box) and of the arithmetic
  const float Rf = (float)(R * (1.0 + 2.0e-4) + 1.0e-6 * V.bb[6]);
  const float Rf2 = Rf * Rf;
  const float qx = (float)(xi - V.bb[0]), qy = (float)(yi - V.bb[1]), qz = (float)(zi - V.bb[2]);
  int stk[(BR - 1) * MAXLEV + 4];
  int sp = 0, m = 0;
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
          const D4 r = V.rec[p];
          const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
          const double d2 = (ex * ex + ey * ey) + ez * ez;
          if (d2 <= Rc2)
          {
            if (m == CAP) return -1;
            ck[m * st] = __float_as_uint(f.w);
            cd[m * st] = d2;
            m++;
          }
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
  // by index (insertion: this way is rare)
  for (int a = 1; a < m; a++)
  {
    const unsigned k = ck[a * st];
    const double d = cd[a * st];
    int b = a - 1;
    while (b >= 0 && ck[b * st] > k) { ck[(b + 1) * st] = ck[b * st]; cd[(b + 1) * st] = cd[b * st]; b--; }
    ck[(b + 1) * st] = k;
    cd[(b + 1) * st] = d;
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
          if (np == CAP) return V.manyq ? -1 : collect_by_insertion(V, xi, yi, zi, Rc2, ck, cd, st);      // (manyq: k_many solves it)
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
  if (np > CAP) return V.manyq ? -1 : collect_by_insertion(V, xi, yi, zi, Rc2, ck, cd, 1);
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
  unsigned char at[CAP];
  int c = 0;
  for (int k = 0; k < C.m; k++)
    if (dlt(C.cd[k * C.st], r2) && (C.ck[k * C.st] & 1u)) at[c++] = (unsigned char)k;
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
template <class T> struct SolveT
{
  T xl, xh, fl, dx, ezr, xacc, dxmax, h, hsol;
  int neval, j;
  int phase;     // 0: the next evaluation is the first one; 1: the loop of label 10; 2: the loop of label 12; 3: done (hsol is the smoothing length without the floor); 4: failed
};
typedef SolveT<double> SolveSt;

__device__ __forceinline__ double step_dt(const View &V) { return V.dtp ? *V.dtp : V.dt; }

template <class T> __device__ __forceinline__ void solve_begin(T h0, T divvi, T dt, T dxfrac, SolveT<T> &S)
{
  S.xacc = T(2.0e-6) * h0;
  const T a1 = h0 * (T(1.0) + (divvi * dt) / T(3.0));
  const T hpguess = a1 > S.xacc ? a1 : S.xacc;
  const T b1 = dxfrac * h0, b2 = fabs((h0 * divvi) * dt);
  const T b3 = b1 > b2 ? b1 : b2, b4 = T(0.5) * hpguess;
  const T dxm = b3 < b4 ? b3 : b4;
  S.xl = hpguess;
  S.dxmax = fabs(dxm);
  S.h = S.xl;
  S.xh = T(0.0); S.fl = T(0.0); S.dx = T(0.0); S.ezr = T(0.0); S.hsol = T(0.0);
  S.neval = 0; S.j = 0; S.phase = 0;
}
// the guess without the floor.  (A guess that is not above the floor was not made with it, as in a start file written without one: it is taken as it is)
__device__ __forceinline__ double no_floor(double h, double hfloor) { return h > hfloor ? h - hfloor : h; }
__device__ __forceinline__ void solve_init(const View &V, double hin, double divvi, SolveSt &S) { solve_begin<double>(no_floor(hin, V.hfloor), divvi, step_dt(V), V.dxfrac, S); }

// the start of an iteration of label 12 (the bisection when the Newton step leaves the bracket, the end of the solve when the step is small)
template <class T> __device__ __forceinline__ void solve_l12(SolveT<T> &S, T hnr)
{
  T xtol = hnr * S.xacc;
  if ((S.ezr - S.xh) * (S.ezr - S.xl) >= T(0.0))
  {
    S.dx = T(0.5) * (S.xh - S.xl);
    S.ezr = S.xl + S.dx;
    xtol = S.xacc;
  }
  if (fabs(S.dx) < xtol) { S.hsol = S.ezr; S.phase = 3; return; }
  S.h = S.ezr;
  S.phase = 2;
}

// what is done with the value f of the function and its derivative df at S.h; sets S.h to the next point, or the phase to 3 or 4
template <class T> __device__ __forceinline__ void solve_post(SolveT<T> &S, T f, T df, T hnr)
{
  if (S.phase == 0)
  {
    S.neval++;
    S.fl = f;
    S.dx = f / df;
    if (fabs(S.dx) < hnr * S.xacc) { S.hsol = S.xl - S.dx; S.phase = 3; return; }
    if (S.fl == T(0.0)) { S.hsol = S.xl; S.phase = 3; return; }
    {
      const T c1 = fabs(S.dx) < S.dxmax ? fabs(S.dx) : S.dxmax;
      const T c2 = fabs(T(0.5) * S.xl);
      S.dx = copysign(c1 < c2 ? c1 : c2, S.dx);
    }
    // label 10: the root is not yet bracketed, drift a little more
    S.xh = S.xl - S.dx;
    if (S.xh < T(5.0e4) * S.xacc) { S.phase = 4; return; }      // (less than a tenth of the guess, whose tolerance is then too wide: the CPU takes the particle)
    S.h = S.xh;
    S.phase = 1;
    return;
  }
  if (S.phase == 1)
  {
    if (++S.neval > MAXEVAL) { S.phase = 4; return; }
    S.dx = f / df;
    if (fabs(S.dx) < hnr * S.xacc) { S.hsol = S.xh - S.dx; S.phase = 3; return; }
    if (f == T(0.0)) { S.hsol = S.xh; S.phase = 3; return; }
    S.dx = copysign(fabs(S.dx) < S.dxmax ? fabs(S.dx) : S.dxmax, S.dx);
    S.ezr = S.xh - S.dx;
    if (S.fl * f > T(0.0))
    {
      S.dx = copysign(S.dx, f);
      if (S.dx >= S.xh) S.dx = T(0.5) * S.xh;      // (dxmax is made from the guess: a step down from a smaller h must not arrive at 0)
      S.xl = S.xh;
      S.xh = S.xl - S.dx;
      if (S.xh < T(5.0e4) * S.xacc) { S.phase = 4; return; }      // (as above)
      S.h = S.xh;
      return;
    }
    // the root is bracketed: xl must give a negative value
    if (S.fl > T(0.0)) { const T xtmp = S.xh; S.xh = S.xl; S.xl = xtmp; }
    S.j = 1;
    solve_l12(S, hnr);
    return;
  }
  // label 12
  if (++S.neval > MAXEVAL) { S.phase = 4; return; }
  if (f < T(0.0)) S.xl = S.ezr; else S.xh = S.ezr;
  S.dx = f / df;
  S.ezr = S.ezr - S.dx;
  if (++S.j > 50)
  {
    // the maximum number of iterations: the CPU code writes a warning and starts again from the middle of the bracket
    S.dx = T(0.5) * (S.xh - S.xl);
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
  unsigned char at[CAP];      // the neighbours among the candidates
  for (int a = 0; a < C.m; a++)
    if (dlt(cd[(a)], r2f)) at[nn++] = (unsigned char)a;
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

// ---------------------------------------------------------------------------------------------------- the solve in single precision, by groups of particles (ngpusphprec=2)
// The same smoothing lengths, densities and sums as k_solve, with the distances, the terms and the sums in single precision.  A position is the sum of two floats (frec and flo), so the difference of
// two positions is right to the last bit of a float.  The candidates come in the order of the curve, which does not depend on the chunks or on the number of devices.
// Most of the time of k_solve is the visit of the tree of boxes, one node after the other, each with a wait for the memory.  Here a warp does a group, SG_T particles that follow each other
// on the curve.  It visits the tree once for all of them, a level after the other, with 64 nodes at a time; it reads the particles of the leaves that the group can need, 64 at a time too; those that
// are near the box of the group are compared with the targets, and the ones that a target can need go in one table, the union (about 13 for each target, which has 38 candidates).  The threads of
// the warp are divided among the targets and share their candidates in the sums.
// A group that is not compact, or whose union has no room, is done in two halves; the radius of the search of a target whose smoothing length grows past it is made larger, and the group is done again.
// What does not fit even alone is left to k_many.
// Where all the particles are the rank's and there is one device (View::lplace) a group leaves a record (Rec) with its union and, for each target, which particles of the union are its neighbours: the
// forces read a particle once for a group (k_rsum).  If the velocities are there it makes the sums of div v and curl v too.
constexpr int SG_T = 8;            // the targets of a group
constexpr int SG_POOL = 512;       // the candidates that a warp has room for, in equal parts for its targets
constexpr int SG_PT = 96;          // the particles that wait to be compared with the targets
constexpr int SG_FR = 256;         // the nodes of two levels of the visit that follow each other
constexpr int SG_TOP = 64;         // the visit starts from the lowest level with no more nodes than these
constexpr int SG_UN = 160;         // the particles of a union (a multiple of 32; their number in it is kept in a byte)
constexpr int SG_ULIST = 48;       // the room for the unions, for each particle of a chunk
constexpr int SGTHR = 128;
constexpr int SG_BLK = 4;          // the blocks at work in a multiprocessor (see SgSh)
constexpr float SG_GROW = 1.01f;   // the radius of the search over the one of the first guess of the smoothing length
constexpr float SG_WIDE = 4.0f;    // a group is compact if half its largest side and its largest radius are together less than this many times its smallest radius

struct Rec
{
  float cx, cy, cz;                // the centre of its targets (from the corner of the box of the particles)
  int tl;                          // its first target (the place in the chunk)
  int nt, mask;                    // how many follow it, itself too: 8, 4, 2 or 1; the ones that are done, in bits
  int nu, uo;                      // the particles of its union, and where they start in ulist.  A target alone has none: its list is the union (uo=-1: it is one of k_huge)
};
// The room for the records, for each particle: a group whose lists do not fit leaves its record, with nobody in the mask, and then each of its particles has one for itself (k_many, k_rpatch)
constexpr int SG_RECS = 2;
// What a warp keeps in the shared memory: 5760 bytes.  A multiprocessor has 100 kB, of which a block takes 1 kB more than it asks for: with up to 6144 bytes for a warp there are four blocks of four
// warps at work in it, else three; most of the time of a warp is spent waiting for its own last operation, so more of them do more
struct SgSh
{
  union
  {
    struct
    {
      unsigned char cq[SG_POOL];   // which particle of the union a candidate is, and at the end the neighbours
      union
      {
        struct
        {
          float4 pt[SG_PT];        // x y z from the centre of the group and, as bits, twice the place on the curve, plus 1 if it is gas
          int fr[SG_FR];           // the nodes of the visit, and at its end the leaves
        } v;
        float4 uv[SG_UN];          // after the visit: the velocity and the mass of the particles of the union
      };
    };
    float cd[SG_POOL];             // (a target alone, which has no use for cq and pt) the squared distance of a candidate
  };
  union
  {
    float4 un[SG_UN];              // the particles of the union, as in pt
    int pl[SG_POOL];               // (a target alone) for each candidate the number that is in the last place of pt
  };
  float4 tg[SG_T];                 // the targets: the place from the centre and the squared radius of the search
};
static_assert(sizeof(SgSh) <= 6144 && offsetof(SgSh, v.fr) >= SG_POOL * sizeof(float), "the shared memory of k_solve_sg");
static_assert(LEAF == 8 && BR == 4 && SG_T == 8 && SG_UN % 32 == 0 && SG_UN <= 256, "k_solve_sg shares the threads of a warp among 8 particles and 4 nodes");

__device__ __forceinline__ float cubic_f(const float4 &c, float q) { return fmaf(fmaf(fmaf(c.w, q, c.z), q, c.y), q, c.x); }
__device__ __forceinline__ float sqrt_a(float x)
{
  float y;
  asm("sqrt.approx.ftz.f32 %0, %1;" : "=f"(y) : "f"(x));
  return y;
}
__device__ __forceinline__ float rsqrt_a(float x)
{
  float y;
  asm("rsqrt.approx.ftz.f32 %0, %1;" : "=f"(y) : "f"(x));
  return y;
}
__device__ __forceinline__ float rcp_a(float x)
{
  float y;
  asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(y) : "f"(x));
  return y;
}

// the two nodes q0 and q1 of the tree of boxes: is their squared distance from the box (lo,hi) up to R2?
__device__ __forceinline__ void sg_near(const View &V, int q0, int q1, const float3 &lo, const float3 &hi, float R2, bool &h0, bool &h1)
{
  const float4 a = V.box[2 * q0], b = V.box[2 * q0 + 1], c = V.box[2 * q1], d = V.box[2 * q1 + 1];
  const float ax = fmaxf(fmaxf(a.x - hi.x, lo.x - b.x), 0.0f), ay = fmaxf(fmaxf(a.y - hi.y, lo.y - b.y), 0.0f), az = fmaxf(fmaxf(a.z - hi.z, lo.z - b.z), 0.0f);
  const float cx = fmaxf(fmaxf(c.x - hi.x, lo.x - d.x), 0.0f), cy = fmaxf(fmaxf(c.y - hi.y, lo.y - d.y), 0.0f), cz = fmaxf(fmaxf(c.z - hi.z, lo.z - d.z), 0.0f);
  h0 = fmaf(ax, ax, fmaf(ay, ay, az * az)) <= R2;
  h1 = fmaf(cx, cx, fmaf(cy, cy, cz * cz)) <= R2;
}

// the particle at a place of the curve, from the centre of a group (as SgSh::pt)
__device__ __forceinline__ float4 from_centre(const float4 &f, const float4 &g, int p, float cx, float cy, float cz)
{
  return make_float4((f.x - cx) + g.x, (f.y - cy) + g.y, (f.z - cz) + g.z, __uint_as_float((unsigned)p << 1 | (__float_as_uint(f.w) & 1u)));
}

// The functions of the kernel by their formulas, in place of the tables (AN: template parameter of the kernels that go by groups): those of the Wendland C4 kernel (nkernel=2) and of the function g of
// kernels.f (gflag=1), both the default.  The tables that the CPU sent say if they are those (form_same).  A table is read from the memory by each pair, at a place of its own; the formulas take
// about as many operations as the interpolation, and leave the first cache to the particles.  q is r/(2h), from 0 to 1, and p is 1-q:
//   w h^3 = C4N p^6 (1 + 6 q + 35/3 q^2)        dw/dr h^5/r = C4D p^5 (1 + 5 q)        dw/dh h^4 = C4H p^5 (-9 - 45 q + 5 q^2 + 385 q^3)        dphi/dh = C4P p^7 (1 + 7 q + 19 q^2 + 21 q^3)
//   g = 1 - s^4 (1 - 4/5 s + s^2/6) + t^4 (1 - 8/5 t + 2/3 t^2)        dg/du u = -8 q (2-s)^2 (s^3 - 4 t^3)        with u = r/h = 2q, s = 8q-6 and t = 8q-7, each 0 if it is less
// (g is the integral of the cubic spline: 1 up to r = 1.5 h)
constexpr double C4N = 495.0 / (256.0 * 3.1415926535897932384626), C4D = -14.0 / 3.0 * C4N, C4H = C4N / 3.0, C4P = 55.0 / 32.0;
template <class T> __host__ __device__ __forceinline__ T fma_t(T a, T b, T c);
template <> __host__ __device__ __forceinline__ float fma_t<float>(float a, float b, float c) { return fmaf(a, b, c); }
template <> __host__ __device__ __forceinline__ double fma_t<double>(double a, double b, double c) { return fma(a, b, c); }
template <class T> __host__ __device__ __forceinline__ T pos_t(T a) { return a > (T)0 ? a : (T)0; }
template <> __host__ __device__ __forceinline__ float pos_t<float>(float a) { return fmaxf(a, 0.0f); }
template <class T> __host__ __device__ __forceinline__ T c4_w(T q) { return fma_t<T>(fma_t<T>((T)(35.0 / 3.0), q, (T)6), q, (T)1); }
template <class T> __host__ __device__ __forceinline__ T c4_h(T q) { return fma_t<T>(fma_t<T>(fma_t<T>((T)385, q, (T)5), q, (T)-45), q, (T)-9); }
template <class T> __host__ __device__ __forceinline__ T c4_p(T q) { return fma_t<T>(fma_t<T>(fma_t<T>((T)21, q, (T)19), q, (T)7), q, (T)1); }
// (2-s)^2 (s^3 - 4 t^3)
template <class T> __host__ __device__ __forceinline__ T g1_d(T s, T t)
{
  const T v = (T)2 - s;
  return (v * v) * fma_t<T>((T)-4 * t, t * t, (s * s) * s);
}
template <class T> __host__ __device__ __forceinline__ void g1_st(T q, T &s, T &t) { s = pos_t<T>(fma_t<T>((T)8, q, (T)-6)); t = pos_t<T>(fma_t<T>((T)8, q, (T)-7)); }
template <class T> __host__ __device__ __forceinline__ T g1_g(T s, T t)
{
  const T s2 = s * s, t2 = t * t;
  return fma_t<T>(t2 * t2, fma_t<T>(fma_t<T>((T)(2.0 / 3.0), t, (T)-1.6), t, (T)1), fma_t<T>(-(s2 * s2), fma_t<T>(fma_t<T>((T)(1.0 / 6.0), s, (T)-0.8), s, (T)1), (T)1));
}
// are the tables (functions of (r/h)^2, nt entries, the last one the guard) those of the formulas?  which: 0 g, 1 dg/du u, 2 w, 3 dw/dh, 4 dphi/dh, 5 dw/dr/r, 6 dg/du/u
bool form_same(const double *tab, size_t nt, int which)
{
  for (size_t k = 0; k + 1 < nt; k++)
  {
    const double u = sqrt(4.0 * (double)k / (double)(nt - 2)), q = 0.5 * u, p = 1.0 - q, p5 = p * p * p * p * p;
    double s, t;
    g1_st<double>(q, s, t);
    const double d = g1_d<double>(s, t);
    const double f = which == 0 ? g1_g<double>(s, t) : which == 1 ? -8.0 * q * d : which == 2 ? C4N * p5 * p * c4_w<double>(q) : which == 3 ? C4H * p5 * c4_h<double>(q) :
                     which == 4 ? C4P * p5 * p * p * c4_p<double>(q) : which == 5 ? C4D * p5 * (1.0 + 5.0 * q) : q > 0.0 ? -2.0 * d / q : 0.0;
    if (!(fabs(tab[k] - f) < 1.0e-12)) return false;
  }
  return true;
}

// the terms of curl v and of div v (but for the factor 1/(rho h^5)) that the target t with the velocity vt has from its neighbour x with the velocity and the mass v, and the least variable of the
// viscosity (but for the smoothing length; 0 if no neighbour comes nearer)
// (AN: xu is 1/(2h), else NCUB/(2h), and own_end has the factor of the formula)
template <bool AN>
__device__ __forceinline__ void own_pair(const float4 *cub, int nav3, const float4 &t, const float4 &vt, float xu, const float4 &x, const float4 &v, float *S, float &wm)
{
  const float dx = t.x - x.x, dy = t.y - x.y, dz = t.z - x.z, ux = vt.x - v.x, uy = vt.y - v.y, uz = vt.z - v.z;
  const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz)), dv = fmaf(dx, ux, fmaf(dy, uy, dz * uz)), r = sqrt_a(r2);
  if ((__float_as_uint(x.w) & 1u) == 0u) return;
  float m;
  if (AN)
  {
    const float q = r * xu, p = 1.0f - q, p2 = p * p;
    m = (v.w * ((p2 * p2) * p)) * fmaf(5.0f, q, 1.0f);
  }
  else
  {
    const float y = fminf(r * xu, NCUB - 0.00002f);
    const int it = (int)y;
    m = v.w * cubic_f(cub[2 * it], y - (float)it);
  }
  S[0] = fmaf(m, fmaf(dz, uy, -(dy * uz)), S[0]);
  S[1] = fmaf(m, fmaf(dx, uz, -(dz * ux)), S[1]);
  S[2] = fmaf(m, fmaf(dy, ux, -(dx * uy)), S[2]);
  S[3] = fmaf(-m, dv, S[3]);
  if (dv < 0.0f && r2 > 0.0f) wm = fminf(wm, dv * rcp_a(nav3 ? r : r2));
}
template <bool AN>
__device__ __forceinline__ float4 own_end(const float *S, float wm)
{
  const float c = sqrtf(fmaf(S[0], S[0], fmaf(S[1], S[1], S[2] * S[2])));
  return make_float4(AN ? (float)-C4D * c : c, AN ? (float)C4D * S[3] : S[3], wm, 0.0f);
}

// The particles that wait (all of them, 32 at a time) against the targets of a group: those that some target needs go in the union, and each target has the list of its candidates, in the order in
// which they come.  A thread has a particle and compares it with all the targets: the operations on bits, of which a device does few at a time, are one set for 32 particles.  NT: the targets of the
// group if they are known (0: they are nt)
template <int NT>
__device__ __forceinline__ void sg_test(SgSh &S, int all, int nt, int slotv, int lane, unsigned below, int *nc8, int &nu)
{
  const unsigned full = 0xffffffffu;
  const int slot = NT ? SG_POOL / (NT ? NT : 1) : slotv, m = NT ? NT : SG_T;
  for (int r = 0; r < all; r += 32)
  {
    const int z = r + lane;
    const float4 x = S.v.pt[min(z, SG_PT - 1)];
    const bool ok = z < all;
    bool in[SG_T], any = false;
#pragma unroll
    for (int k = 0; k < m; k++)
    {
      in[k] = false;
      if (!NT && k >= nt) continue;
      const float4 g = S.tg[k];
      const float dx = x.x - g.x, dy = x.y - g.y, dz = x.z - g.z;
      in[k] = ok && fmaf(dx, dx, fmaf(dy, dy, dz * dz)) <= g.w;
      any = any || in[k];
    }
    const unsigned um = __ballot_sync(full, any);
    const int q = nu + __popc(um & below);
    if (any && q < SG_UN) S.un[q] = x;
    nu += __popc(um);
#pragma unroll
    for (int k = 0; k < m; k++)
    {
      if (!NT && k >= nt) continue;
      const unsigned hb = __ballot_sync(full, in[k]);
      const int c = nc8[k] + __popc(hb & below);
      if (in[k] && c < slot) S.cq[k * slot + c] = (unsigned char)q;
      nc8[k] += __popc(hb);
    }
  }
}

// candidate number z of the target t (ok: there is one with this number; if not the result means nothing): its squared distance, which one of the union it is (alone: the number in pl), whether it is gas
__device__ __forceinline__ float sg_cand(const SgSh &S, bool alone, int at, int z, bool ok, const float4 &t, int &c, bool &gj)
{
  c = 0;
  if (alone)
  {
    float d = 0.0f;
    if (ok) { c = S.pl[z]; d = S.cd[z]; }
    gj = (c & 1) != 0;
    return d;
  }
  if (ok) c = S.cq[at + z];
  const float4 x = S.un[c];
  const float dx = x.x - t.x, dy = x.y - t.y, dz = x.z - t.z;
  gj = (__float_as_uint(x.w) & 1u) != 0u;
  return fmaf(dx, dx, fmaf(dy, dy, dz * dz));
}

template <bool AN>
__global__ void __launch_bounds__(SGTHR, SG_BLK) k_solve_sg(View V)
{
  __shared__ SgSh sh[SGTHR / 32];
  SgSh &S = sh[threadIdx.x >> 5];
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x & 31;
  const unsigned below = (1u << lane) - 1u;
  const int first = (int)(((long long)(*V.ntgt) * V.dev) / V.ndev) + V.tbase;
  // (the conversions between the two precisions are made by the bits, flt_rn and dbl_of: in most devices one instruction in double precision takes the time of tens of others, for the whole group)
  const float edge = 1.0e-6f * (float)V.bb[6], dt = (float)step_dt(V), hfl = V.f_hfloor, hnr = V.f_hnr, dxf = V.f_dxfrac, nno = V.f_nnopt;
  const bool samet = V.samet != 0;
  int w0 = 0, t0 = SG_T, nt = SG_T;      // the group, its targets from t0 on are to be done, nt at a time
  for (;;)
  {
    if (t0 >= SG_T || w0 + t0 >= V.cn)
    {
      w0 = lane == 0 ? atomicAdd(V.sgc, 1) : 0;
      w0 = __shfl_sync(full, w0, 0) * SG_T;
      if (w0 >= V.cn) return;
      t0 = 0; nt = SG_T;
    }
    // the target of the thread, and the threads that have the same one
    const bool alone = nt == 1;
    const int tb = 31 - __clz(nt), me = lane & (nt - 1), j0 = lane >> tb, npl = 32 >> tb, slot = SG_POOL >> tb, at = me * slot, tl = w0 + t0 + me;
    const unsigned one = nt == 8 ? 0x01010101u : nt == 4 ? 0x11111111u : nt == 2 ? 0x55555555u : full, mine = alone ? full : one << me;
    const bool valid = tl < V.cn;
    float4 a = make_float4(0.0f, 0.0f, 0.0f, 0.0f), b = a, vt = a;
    int i = -1;
    bool gas = false, on = false, left = false;
    double hin = 0.0;
    float divvi = 0.0f, R = 0.0f, hg = 0.0f;
    if (valid)
    {
      const int k = V.tgt[first + tl];
      a = V.frec[k];
      b = V.flo[k];
      if (V.ownnow) vt = V.v4[k];
      i = (int)(__float_as_uint(a.w) >> 1);
      gas = (__float_as_uint(a.w) & 1u) != 0u;
      hin = V.hp[i - V.nlow];
      left = V.flagmod > 0 && (i + 1) % V.flagmod == 0;
      float hs = flt_rn(hin);
      if (gas)
      {
        // (as load_start)
        divvi = flt_rn(V.divv[i - V.nlow]);
        hg = samet ? hs : flt_rn(no_floor(hin, V.hfloor));
        const float hguess0 = hg * (1.0f + (divvi * dt) / 3.0f);
        hs = (hguess0 > 2.0e-6f * hg ? hguess0 : 2.0e-6f * hg) + hfl;
      }
      R = 2.0f * hs * SG_GROW;
      on = !left && R * R < 1.0e30f;
    }
    bool good = false, done = false;       // the target has its smoothing length; the group is over (else it is done in halves)
    double hfin = hin;
    float r2f = 0.0f, cx = 0.0f, cy = 0.0f, cz = 0.0f;
    float4 t = a;            // the target from the centre
    int cnt = 0, nu = 0;     // its candidates; the particles of the union
    for (int again = 0; again < 12; again++)
    {
      // the box of the targets
      float3 lo = make_float3(1.0e30f, 1.0e30f, 1.0e30f), hi = make_float3(-1.0e30f, -1.0e30f, -1.0e30f);
      float Rm = 0.0f, Rl = 1.0e30f;
      if (on) { lo.x = hi.x = a.x; lo.y = hi.y = a.y; lo.z = hi.z = a.z; Rm = Rl = R; }
      for (int o = 1; o < nt; o <<= 1)
      {
        lo.x = fminf(lo.x, __shfl_xor_sync(full, lo.x, o)); lo.y = fminf(lo.y, __shfl_xor_sync(full, lo.y, o)); lo.z = fminf(lo.z, __shfl_xor_sync(full, lo.z, o));
        hi.x = fmaxf(hi.x, __shfl_xor_sync(full, hi.x, o)); hi.y = fmaxf(hi.y, __shfl_xor_sync(full, hi.y, o)); hi.z = fmaxf(hi.z, __shfl_xor_sync(full, hi.z, o));
        Rm = fmaxf(Rm, __shfl_xor_sync(full, Rm, o)); Rl = fminf(Rl, __shfl_xor_sync(full, Rl, o));
      }
      if (!(Rm > 0.0f)) { done = true; break; }      // (no target)
      cx = 0.5f * (lo.x + hi.x); cy = 0.5f * (lo.y + hi.y); cz = 0.5f * (lo.z + hi.z);
      const float ex = 0.5f * (hi.x - lo.x), ey = 0.5f * (hi.y - lo.y), ez = 0.5f * (hi.z - lo.z);
      if (!alone && fmaxf(fmaxf(ex, ey), ez) + Rm > SG_WIDE * Rl) break;
      // (the margins: the rounding of the corners of the boxes, of the centre and of the positions from it)
      const float Rw = Rm * (1.0f + 1.0e-5f) + edge, Rw2 = Rw * Rw;
      // the visit
      bool fits = true;
      int nc = 0, l = V.ltop, fb = 0, fs = 1;      // (the leaf number k that it finds is in fr[fb + fs * k])
      __syncwarp();
      {
        const int m = V.lcnt[l], n0 = lane, n1 = lane + 32;
        bool h0, h1;
        sg_near(V, V.loff[l] + min(n0, m - 1), V.loff[l] + min(n1, m - 1), lo, hi, Rw2, h0, h1);
        h0 = h0 && n0 < m; h1 = h1 && n1 < m;
        const unsigned m0 = __ballot_sync(full, h0), m1 = __ballot_sync(full, h1);
        const int k0 = __popc(m0);
        if (h0) S.v.fr[__popc(m0 & below)] = n0;
        if (h1) S.v.fr[k0 + __popc(m1 & below)] = n1;
        nc = k0 + __popc(m1);
      }
      while (l > 0 && fits)
      {
        l--;
        const int gb = SG_FR - 1 - fb, gs = -fs, m = V.lcnt[l], off = V.loff[l];      // (the nodes of the next level start from the other end)
        int nn = 0;
        __syncwarp();
        for (int p = 0; p < nc; p += 16)
        {
          const int p0 = p + (lane >> 2), p1 = p0 + 8;
          const int n0 = BR * S.v.fr[fb + fs * min(p0, nc - 1)] + (lane & 3), n1 = BR * S.v.fr[fb + fs * min(p1, nc - 1)] + (lane & 3);
          bool h0, h1;
          sg_near(V, off + min(n0, m - 1), off + min(n1, m - 1), lo, hi, Rw2, h0, h1);
          h0 = h0 && p0 < nc && n0 < m; h1 = h1 && p1 < nc && n1 < m;
          const unsigned m0 = __ballot_sync(full, h0), m1 = __ballot_sync(full, h1);
          const int k0 = __popc(m0), kk = k0 + __popc(m1);
          if (nc + nn + kk > SG_FR) { fits = false; break; }
          if (h0) S.v.fr[gb + gs * (nn + __popc(m0 & below))] = n0;
          if (h1) S.v.fr[gb + gs * (nn + k0 + __popc(m1 & below))] = n1;
          nn += kk;
        }
        nc = nn; fb = gb; fs = gs;
      }
      __syncwarp();
      if (!fits) break;
      // the candidates
      const float Rc2 = on ? R * R : -1.0f;
      t.x = (a.x - cx) + b.x; t.y = (a.y - cy) + b.y; t.z = (a.z - cz) + b.z;
      const float sx = alone ? t.x : 0.0f, sy = alone ? t.y : 0.0f, sz = alone ? t.z : 0.0f;      // (a target that is alone is not at the centre, which is its position rounded to a float)
      int np = 0;
      cnt = 0; nu = 0;
      int nc8[SG_T];      // (how many candidates each target has so far, for all the threads)
#pragma unroll
      for (int k = 0; k < SG_T; k++) nc8[k] = 0;
      if (j0 == 0) S.tg[me] = make_float4(t.x, t.y, t.z, Rc2);
      for (int p = 0; p < nc; p += 8)
      {
        const int q0 = p + (lane >> 3), q1 = q0 + 4;
        const int s0 = LEAF * S.v.fr[fb + fs * min(q0, nc - 1)] + (lane & 7), s1 = LEAF * S.v.fr[fb + fs * min(q1, nc - 1)] + (lane & 7);
        const float4 f0 = V.frec[min(s0, V.n - 1)], f1 = V.frec[min(s1, V.n - 1)], g0 = V.flo[min(s0, V.n - 1)], g1 = V.flo[min(s1, V.n - 1)];
        const float4 x0 = from_centre(f0, g0, s0, cx, cy, cz), x1 = from_centre(f1, g1, s1, cx, cy, cz);
        const float ax = fmaxf(fabsf(x0.x - sx) - ex, 0.0f), ay = fmaxf(fabsf(x0.y - sy) - ey, 0.0f), az = fmaxf(fabsf(x0.z - sz) - ez, 0.0f);
        const float bx = fmaxf(fabsf(x1.x - sx) - ex, 0.0f), by = fmaxf(fabsf(x1.y - sy) - ey, 0.0f), bz = fmaxf(fabsf(x1.z - sz) - ez, 0.0f);
        const float d0 = fmaf(ax, ax, fmaf(ay, ay, az * az)), d1 = fmaf(bx, bx, fmaf(by, by, bz * bz)), Rn = alone ? Rc2 : Rw2;
        const bool h0 = q0 < nc && s0 < V.n && d0 <= Rn, h1 = q1 < nc && s1 < V.n && d1 <= Rn;
        const unsigned m0 = __ballot_sync(full, h0), m1 = __ballot_sync(full, h1);
        const int k0 = __popc(m0);
        if (alone)
        {
          // (these are its candidates)
          const unsigned c0 = __float_as_uint(x0.w), c1 = __float_as_uint(x1.w);
          const int z0 = cnt + __popc(m0 & below), z1 = cnt + k0 + __popc(m1 & below);
          if (h0 && z0 < slot) { S.cd[z0] = d0; S.pl[z0] = (int)c0; }
          if (h1 && z1 < slot) { S.cd[z1] = d1; S.pl[z1] = (int)c1; }
          cnt += k0 + __popc(m1);
          continue;
        }
        if (h0) S.v.pt[np + __popc(m0 & below)] = x0;
        if (h1) S.v.pt[np + k0 + __popc(m1 & below)] = x1;
        np += k0 + __popc(m1);
        __syncwarp();
        // 32 of them at a time (the last time those that there are)
        const int all = p + 8 >= nc ? np : np & ~31;
        if (nt == SG_T) sg_test<SG_T>(S, all, nt, slot, lane, below, nc8, nu);
        else sg_test<0>(S, all, nt, slot, lane, below, nc8, nu);
        // (those that wait go to the start)
        if (all > 0 && lane < np - all) S.v.pt[lane] = S.v.pt[all + lane];
        np -= all;
        __syncwarp();
      }
      __syncwarp();
      if (!alone)
#pragma unroll
        for (int k = 0; k < SG_T; k++) if (me == k) cnt = nc8[k];
      if (nu > SG_UN || __any_sync(full, cnt > slot)) break;
      // the solve
      good = on;
      float wide = 0.0f;        // the squared radius that the search must reach, if it did not
      SolveT<float> T;
      T.phase = 3; T.hsol = 0.0f;
      if (good && gas) solve_begin<float>(hg, divvi, dt, dxf, T);
      for (;;)
      {
        const bool ev = good && T.phase < 3;
        if (!__any_sync(full, ev)) break;
        float wn = 0.0f, om = 0.0f;
        const float r2 = 4.0f * (T.h * T.h);
        if (ev && r2 > Rc2) { wide = r2; good = false; }
        else if (ev)
        {
          const float xu = (AN ? 0.5f : 0.5f * NCUB) / T.h;
          for (int k = j0; k < cnt; k += 4 * npl)
          {
            float d[4];
            bool gj[4];
#pragma unroll
            for (int u = 0; u < 4; u++) { int c; d[u] = sg_cand(S, alone, at, k + u * npl, k + u * npl < cnt, t, c, gj[u]); }
#pragma unroll
            for (int u = 0; u < 4; u++)
            {
              const bool in = k + u * npl < cnt && gj[u] && d[u] < r2;
              if (AN)
              {
                const float q = sqrt_a(in ? d[u] : 0.0f) * xu;
                float s, t1;
                g1_st<float>(q, s, t1);
                const float gg = g1_g<float>(s, t1), e = q * g1_d<float>(s, t1);
                if (in) { wn += gg; om += e; }      // (without the 8)
                continue;
              }
              const float x = fminf(sqrt_a(in ? d[u] : 0.0f) * xu, NCUB - 0.00002f);
              const int it = (int)x;
              const float q = x - (float)it;
              const float4 g = V.cubg[2 * it], e = V.cubg[2 * it + 1];
              if (in) { wn += cubic_f(g, q); om -= cubic_f(e, q); }
            }
          }
        }
        for (int o = nt; o < 32; o <<= 1) { wn += __shfl_xor_sync(full, wn, o); om += __shfl_xor_sync(full, om, o); }
        if (AN) om *= 8.0f;
        if (ev && good) solve_post<float>(T, wn - nno, om / T.h, hnr);
      }
      if (gas && T.phase != 3) good = false;
      if (good)
      {
        if (gas) hfin = samet ? dbl_of(T.hsol) : (double)T.hsol + V.hfloor;
        const float h = flt_rn(hfin);
        r2f = 4.0f * (h * h);
        if (r2f > Rc2) { wide = r2f; good = false; }
      }
      // (a radius was too short: the group again, with a larger one)
      const bool more = wide > 0.0f && wide < 1.0e30f;
      if (__any_sync(full, more)) { if (more) R = sqrtf(wide) * SG_GROW; hfin = hin; good = false; continue; }
      done = true;
      break;
    }
    if (!done && !alone) { nt >>= 1; continue; }
    if (!done) good = false;
    if (!good) { hfin = hin; r2f = 0.0f; }
    // the velocities and the masses of the union
    if (!alone)
    {
      float4 q[SG_UN / 32];
#pragma unroll
      for (int u = 0; u < SG_UN / 32; u++) { const int k = 32 * u + lane; q[u] = V.v4[k < nu ? __float_as_uint(S.un[k].w) >> 1 : 0u]; }
      __syncwarp();
#pragma unroll
      for (int u = 0; u < SG_UN / 32; u++) S.uv[32 * u + lane] = q[u];
      __syncwarp();
    }
    // the sums; the neighbours go to the start of cq (or of pl)
    float rho = 0.0f, omg = 0.0f, om0 = 0.0f, psi = 0.0f, wn = 0.0f;
    int nn = 0, most = good ? cnt : 0;
    for (int o = 1; o < nt; o <<= 1) most = max(most, __shfl_xor_sync(full, most, o));
    const float h = flt_rn(hfin), ht = samet ? h : flt_rn(hfin - V.hfloor), h2 = h * h, xu = (AN ? 0.5f : 0.5f * NCUB) / h, xut = (AN ? 0.5f : 0.5f * NCUB) / ht;
    for (int k = j0; k - j0 < most; k += 4 * npl)
    {
      float d[4], am[4];
      int c[4];
      bool in[4], gas_j[4];
#pragma unroll
      for (int u = 0; u < 4; u++)
      {
        const int z = k + u * npl;
        in[u] = good && z < cnt;
        d[u] = sg_cand(S, alone, at, z, in[u], t, c[u], gas_j[u]);
        in[u] = in[u] && d[u] < r2f;
        if (!in[u]) c[u] = 0;
      }
#pragma unroll
      for (int u = 0; u < 4; u++) am[u] = alone ? V.flo[c[u] >> 1].w : S.uv[c[u]].w;
#pragma unroll
      for (int u = 0; u < 4; u++)
      {
        const unsigned hm = __ballot_sync(full, in[u]) & mine;
        if (in[u])
        {
          const int z = nn + __popc(hm & below);
          if (alone) S.pl[z] = c[u];
          else S.cq[at + z] = (unsigned char)c[u];
        }
        nn += __popc(hm);
        const bool gj = gas_j[u];
        if (AN)
        {
          if (in[u] && (gas || gj))
          {
            const float q = sqrt_a(d[u]) * xu, p = 1.0f - q, p2 = p * p, m5 = am[u] * ((p2 * p2) * p), m6 = m5 * p;
            if (gj) rho = fmaf(m6, c4_w<float>(q), rho);
            if (gas)
            {
              if (gj) omg = fmaf(m5, c4_h<float>(q), omg);
              if (V.nselfg == 1 || !gj) psi = fmaf(m6 * p, c4_p<float>(q), psi);
              if (gj)
              {
                // (hfloor is 0: one smoothing length)
                float s, t1;
                g1_st<float>(q, s, t1);
                wn += g1_g<float>(s, t1);
                om0 += q * g1_d<float>(s, t1);
              }
            }
          }
          continue;
        }
        if (in[u] && (gas || gj))
        {
          const float r = sqrt_a(d[u]), x = fminf(r * xu, NCUB - 0.00002f);
          const int it = (int)x;
          const float q = x - (float)it;
          const float4 cw = V.cubw[3 * it], cd1 = V.cubw[3 * it + 1], cf = V.cubw[3 * it + 2];
          if (gj) rho += am[u] * cubic_f(cw, q);
          if (gas)
          {
            if (gj) omg += am[u] * cubic_f(cd1, q);
            if (V.nselfg == 1 || !gj) psi += am[u] * cubic_f(cf, q);
            const float xt = samet ? x : r * xut;
            if (gj && xt < (float)NCUB)
            {
              const int itt = (int)xt;
              const float qt = xt - (float)itt;
              wn += cubic_f(V.cubg[2 * itt], qt);
              om0 -= cubic_f(V.cubg[2 * itt + 1], qt);
            }
          }
        }
      }
    }
    for (int o = nt; o < 32; o <<= 1)
    {
      rho += __shfl_xor_sync(full, rho, o); omg += __shfl_xor_sync(full, omg, o); psi += __shfl_xor_sync(full, psi, o);
      wn += __shfl_xor_sync(full, wn, o); om0 += __shfl_xor_sync(full, om0, o);
    }
    if (AN) { rho *= (float)C4N; omg *= (float)C4H; psi *= (float)C4P; om0 *= 8.0f; }
    __syncwarp();
    // div v and curl v (the same loop as that of k_rown: the same bits)
    if (V.ownnow)
    {
      float W[4] = {0.0f, 0.0f, 0.0f, 0.0f}, wm = 0.0f;
      for (int k = j0; k < nn; k += npl)
      {
        if (alone)
        {
          const int p = S.pl[k] >> 1;
          own_pair<AN>(V.cubf, V.nav3, t, vt, xu, from_centre(V.frec[p], V.flo[p], p, cx, cy, cz), V.v4[p], W, wm);
        }
        else
        {
          const int c = S.cq[at + k];
          own_pair<AN>(V.cubf, V.nav3, t, vt, xu, S.un[c], S.uv[c], W, wm);
        }
      }
      for (int o = nt; o < 32; o <<= 1)
      {
#pragma unroll
        for (int q = 0; q < 4; q++) W[q] += __shfl_xor_sync(full, W[q], o);
        wm = fminf(wm, __shfl_xor_sync(full, wm, o));
      }
      if (j0 == 0 && valid) V.own[V.tbase + tl] = own_end<AN>(W, wm);
    }
    // the places of the lists (those of the targets of a group follow each other), of the union and of the record
    int off = 0, total = nn, mask = good ? 1 << me : 0;
    for (int o = 1; o < nt; o <<= 1)
    {
      const int y = __shfl_xor_sync(full, total, o);
      if (me & o) off += y;
      total += y;
      mask |= __shfl_xor_sync(full, mask, o);
    }
    int at3 = 0;
    if (lane < (V.recs ? 3 : 1) && total > 0) at3 = atomicAdd(lane == 0 ? V.ltot : lane == 1 ? V.sgc + 1 : V.sgc + 2, lane == 0 ? total : lane == 1 ? 1 : alone ? 0 : nu);
    const int base = __shfl_sync(full, at3, 0), ir = __shfl_sync(full, at3, 1), uo = __shfl_sync(full, at3, 2);
    const bool nou = V.recs && !alone && uo + nu > V.cn * V.ucap;
    if (base + total > V.lroom || nou)
    {
      // (the call is made again with more room: see more_room)
      good = false; nn = 0; mask = 0;
      if (lane == 0) atomicMax(V.nmany + 512, nou ? uo + nu : 1);
    }
    for (int k = j0; k < nn; k += npl)
    {
      const int c = alone ? S.pl[k] >> 1 : (int)(__float_as_uint(S.un[S.cq[at + k]].w) >> 1);
      V.list[base + off + k] = (V.lplace ? c : (int)(__float_as_uint(V.frec[c].w) >> 1)) + 1;
      if (V.recs && !alone) V.uidx[base + off + k] = S.cq[at + k];
    }
    if (V.recs && total > 0)
    {
      if (!alone && mask) for (int k = lane; k < nu; k += 32) V.ulist[uo + k] = (int)(__float_as_uint(S.un[k].w) >> 1);
      if (lane == 0)
      {
        Rec q;
        q.cx = cx; q.cy = cy; q.cz = cz; q.tl = w0 + t0; q.nt = nt; q.mask = mask; q.nu = mask ? nu : 0; q.uo = uo;      // (without room there is no union to read)
        V.recs[ir] = q;
      }
    }
    if (j0 == 0 && valid)
    {
      SphOut o;
      o.hp = good ? hfin : hin; o.rho = 0.0; o.omega = 0.0; o.om0 = 0.0; o.psi = 0.0; o.wn = 0.0;
      if (good)
      {
        o.rho = dbl_of(rho / (h * h2));
        o.om0 = 1.0e30;
        if (gas)
        {
          const float g = om0 / ht;
          o.omega = g == 0.0f ? 0.0 : dbl_of(omg / (h2 * h2)); o.psi = g == 0.0f ? 0.0 : dbl_of(psi / h2);
          o.om0 = dbl_of(g == 0.0f ? 1.0e-4f : g);
          o.wn = dbl_of(wn);
        }
      }
      o.idx = i; o.nn = nn; o.first = base + off; o.flag = good ? 0 : 1;
      V.out[V.tbase + tl] = o;
      if (!good && !left && V.manyq) V.manyq[atomicAdd(V.nmany, 1)] = tl;      // (k_many makes its record again)
    }
    __syncwarp();
    // the targets that follow, as many as there were before the last halving
    t0 += nt;
    nt = t0 >= SG_T ? SG_T : t0 & -t0;
  }
}

// ---------------------------------------------------------------------------------------------------- the particles with many candidates
// A particle with more than CAP candidates (a heated one with a large smoothing length beside a dense region: some tens of them in a step while two stars collide) was left to the CPU, and the whole
// step waited for it.  Here a block of 32 threads solves it, with the operations of k_solve in the same order: the threads make the terms of the sums at once, each for one candidate out of 32, and then
// one thread for each sum adds its terms in the order of the index.  So the results are the bits that the CPU gives.  The blocks take the particles that k_solve put in manyq until there are no more.
// What a block cannot do (more than MCAP candidates, no room left for the list, a solve that does not end) stays as k_solve left it, with flag=1 for the CPU.
// PL: the forces are made here from the places on the curve (View::lplace, in single precision), so no bits of the CPU are asked for.  The candidates come in the order of the curve and need not be put
// in that of the index, each thread adds its own terms, and there is room for twice as many.  The step waited for the longest of these particles.
constexpr int MTERM = 256;      // the terms of this many candidates are made, and then added
constexpr int MBLK = 256;       // the blocks for each chunk of particles
template <bool PL> struct ManySh
{
  static constexpr int MCAP = 2048;     // the most candidates of a particle, and the most nodes of a level of the tree that its search opens
  double cd[MCAP];              // the squared distances of the candidates, in the order of the index
  unsigned ck[MCAP];            // 2*index+1 if the candidate is gas, 2*index if not
  double w[8 * MTERM];          // the terms of the sums (the k-th sum from k*MTERM); in a search the points that it finds (ck and the place of the record in a word), to put them in order
};
template <> struct ManySh<true>
{
  static constexpr int MCAP = 4096;
  double cd[MCAP];
  unsigned ck[MCAP];
};
static_assert(ManySh<false>::MCAP * sizeof(unsigned long long) <= 8 * MTERM * sizeof(double) && (ManySh<false>::MCAP & (ManySh<false>::MCAP - 1)) == 0, "the room for a search");

// every particle at a squared distance up to Rc2, in S.cd and S.ck; returns their number, or -1 if there is no room for them
template <bool PL>
__device__ int many_search(const View &V, ManySh<PL> &S, int lane, double xi, double yi, double zi, double Rc2)
{
  constexpr int MCAP = ManySh<PL>::MCAP;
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
  // the points of the leaves (PL: they are in order already, because the leaves are)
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
        k = PL ? (unsigned)p << 1 | (__float_as_uint(f.w) & 1u) : __float_as_uint(f.w);
        hit = dle((ex * ex + ey * ey) + ez * ez, Rc2);
      }
    }
    const unsigned hm = __ballot_sync(full, hit);
    if (m + __popc(hm) > MCAP) return -1;
    if (hit)
    {
      const int a = m + __popc(hm & below);
      if constexpr (PL) S.ck[a] = k;
      else ((unsigned long long *)S.w)[a] = ((unsigned long long)k << 32) | (unsigned)p;
    }
    m += __popc(hm);
  }
  if constexpr (!PL)
  {
    // in the order of the index: a bitonic sort, the places up to the power of two filled with words larger than any
    unsigned long long *pq = (unsigned long long *)S.w;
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
  }
  // the distances, in the place of the nodes
  __syncthreads();
  for (int a = lane; a < m; a += 32)
  {
    int p;
    if constexpr (PL) p = (int)(S.ck[a] >> 1);
    else
    {
      const unsigned long long w = ((const unsigned long long *)S.w)[a];
      p = (int)(w & 0xffffffffULL);
      S.ck[a] = (unsigned)(w >> 32);
    }
    const D4 r = V.rec[p];
    const double ex = xi - r.x, ey = yi - r.y, ez = zi - r.z;
    S.cd[a] = (ex * ex + ey * ey) + ez * ez;
  }
  __syncthreads();
  return m;
}

// The candidates for the squared radius r2, with the margin of the other searches (Rc2: how far they reach).  A particle thrown out beside a star has the surface of its sphere in the dense gas, and the
// margin alone may hold more particles than the sphere (more than 4096 candidates for 1300 to 1700 neighbours): if there is no room for them, a margin that only covers the steps of the solve
constexpr double GROWM = 1.002;
template <bool PL>
__device__ __forceinline__ int many_cand(const View &V, ManySh<PL> &S, int lane, double xi, double yi, double zi, double r2, double &Rc2)
{
  Rc2 = r2 * (GROW * GROW);
  int m = many_search(V, S, lane, xi, yi, zi, Rc2);
  if (V.hugeq && (m < 0 || m > V.mhuge)) return -1;      // (k_huge has room for them)
  if (m >= 0 && m <= V.mcap) return m;
  Rc2 = r2 * (GROWM * GROWM);
  return many_search(V, S, lane, xi, yi, zi, Rc2);
}

// PL: the sum of the threads' sums, the same for all of them
__device__ __forceinline__ double many_sum(double v)
{
#pragma unroll
  for (int o = 16; o > 0; o >>= 1) v = v + __shfl_xor_sync(0xffffffffu, v, o);
  return v;
}

// bfun, by the block (m candidates in S, which are every particle at a squared distance up to Rc2)
template <bool PL>
__device__ bool many_fun(const View &V, ManySh<PL> &S, int lane, double xi, double yi, double zi, int &m, double &Rc2, double h, double &f, double &df)
{
  const double h2 = h * h, r2 = 4.0 * h2;
  if (r2 > Rc2)
  {
    m = many_cand(V, S, lane, xi, yi, zi, r2, Rc2);
    if (m < 0) return false;
  }
  const double ctoh2 = V.ctab / h2;
  if constexpr (PL)
  {
    double wn = 0.0, om0 = 0.0;
    for (int q = lane; q < m; q += 32)
    {
      const double d2 = S.cd[q];
      if (!dlt(d2, r2) || !(S.ck[q] & 1u)) continue;
      double xq = ctoh2 * d2;
      xq = dlt(xq, V.c4) ? xq : V.c4;
      double fq;
      const int it = tab_place(xq, fq);
      const D4 g = V.gd[it];
      wn = wn + (g.x + fq * g.y);
      om0 = om0 - (g.z + fq * g.w);
    }
    f = many_sum(wn) - V.nnopt;
    df = many_sum(om0) / h;
    return true;
  }
  else
  {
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
}

// the particle at place tl of the chunk has too many candidates for k_many: k_huge makes its record, or the CPU
__device__ __forceinline__ void many_leave(const View &V, int lane, int tl)
{
  if (V.hugeq && lane == 0) V.hugeq[atomicAdd(V.nmany + 768, 1)] = tl;
}

// the particle at place tl of the chunk: its record and its list, as k_solve makes them, if it can be done
template <bool PL>
__device__ __forceinline__ void many_particle(const View &V, ManySh<PL> &S, int lane, int tl)
{
  const unsigned full = 0xffffffffu, below = (1u << lane) - 1u;
  int i;
  D4 r;
  bool gas;
  double hin, divvi = 0.0, r2s, Rc2;
  load_start(V, tl, i, r, gas, hin, divvi, r2s);
  int m = many_cand(V, S, lane, r.x, r.y, r.z, r2s, Rc2);
  if (m < 0) { many_leave(V, lane, tl); return; }
  double hpi = hin;
  if (gas)
  {
    SolveSt T;
    solve_init(V, hin, divvi, T);
    while (T.phase < 3)
    {
      double f, df;
      if (!many_fun(V, S, lane, r.x, r.y, r.z, m, Rc2, T.h, f, df)) { many_leave(V, lane, tl); return; }
      solve_post(T, f, df, V.hnr);
    }
    if (T.phase != 3) return;
    hpi = T.hsol + V.hfloor;
  }
  const double r2f = 4.0 * (hpi * hpi);
  if (r2f > Rc2)
  {
    m = many_cand(V, S, lane, r.x, r.y, r.z, r2f, Rc2);
    if (m < 0) { many_leave(V, lane, tl); return; }
  }
  // the sums of finish_particle: rho, omega, psi, wn and 0mega, a thread for each
  const double h2 = hpi * hpi, ctoh2 = V.ctab / h2;
  const double hpt = hpi - V.hfloor, h2t = hpt * hpt, ctoh2t = V.ctab / h2t;
  const bool samet = V.hfloor == 0.0;
  double su = 0.0, sr = 0.0, sg = 0.0, sp = 0.0, sw = 0.0, so = 0.0;      // (PL: each thread has its part of them all; if not, su is the one that it adds)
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
        const double amj = PL ? V.rec[w >> 1].w : V.am[w >> 1];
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
    if constexpr (PL) { sr = sr + tr; sg = sg + tg; sp = sp + tp; sw = sw + tw; so = so - to; }
    else
    {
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
  }
  if constexpr (PL) { sr = many_sum(sr); sg = many_sum(sg); sp = many_sum(sp); sw = many_sum(sw); so = many_sum(so); }
  else { sr = __shfl_sync(full, su, 0); sg = __shfl_sync(full, su, 1); sp = __shfl_sync(full, su, 2); sw = __shfl_sync(full, su, 3); so = __shfl_sync(full, su, 4); }
  double rho = sr, omg = sg, psi = sp, om0 = so;
  const double wn = sw;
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
    if (V.recs)
    {
      const float4 f = V.frec[V.tbase + tl];
      Rec q;
      q.cx = f.x; q.cy = f.y; q.cz = f.z; q.tl = tl; q.nt = 1; q.mask = 1; q.nu = 0; q.uo = 0;
      const int k = atomicAdd(V.sgc + 1, 1);
      V.recs[k] = q;
      V.recq[atomicAdd(V.sgc + 3, 1)] = k;
    }
  }
}

template <bool PL> __global__ void k_many(View V)
{
  __shared__ ManySh<PL> S;
  const int lane = threadIdx.x;
  for (;;)
  {
    int q = lane == 0 ? atomicAdd(V.nmany + 256, 1) : 0;
    q = __shfl_sync(0xffffffffu, q, 0);
    if (q >= V.nmany[0] || (V.flo && V.nmany[512] != 0)) return;      // (the call is made again)
    many_particle(V, S, lane, V.manyq[q]);
  }
}

// ---------------------------------------------------------------------------------------------------- the particles with very many candidates
// The gas that a collision throws out thins until a particle far from everything has to reach as far as a star to find its neighbours: at the edge of its sphere, where they count for next to nothing,
// it then has thousands of them, in the end the whole star.  Such particles stay for the rest of the run.  With more candidates than k_many has room for they were left to the CPU, for which all the
// particles had to come back from the device, and a step took several times as long.  Where the lists hold places of the curve (View::lplace) a block of 256 threads solves them here, with the
// operations of k_many<true> and the candidates in the memory of the device, which has room for all the particles.  The memory is asked for when a run meets the first of them (see huge_room).
constexpr int HTHR = 256, HWARP = HTHR / 32;
// A star is small beside such a sphere: a margin of the search of a thousandth of the radius would take all of it in.  The guess of h is good to a millionth or so: the first search has a small margin,
// and each one that must be made again, because h has grown past it, a margin 8 times as large
constexpr double HUGE_M0 = 2.0e-5, HUGE_M1 = 0.04;
struct HugeSh
{
  int c[HWARP];                 // how many points each warp keeps
  double v[HWARP][5];           // the sums of each warp
};
struct HugeB { double *cd; unsigned *ck; int *nd; int ncap; };      // the candidates of a block, as in ManySh, and the nodes of two levels of the visit, ncap each
__host__ __device__ inline size_t huge_cap(int n) { return ((size_t)n + 7) / 8 * 8; }
__host__ __device__ inline size_t huge_bytes(int n) { return huge_cap(n) * (sizeof(double) + sizeof(unsigned)) + 2 * (huge_cap(n) / LEAF + 8) * sizeof(int); }

// The place of what a thread keeps (hit) behind the `to` points that are there, in the order of the threads; `to` becomes their number.  The same for every thread of the block
__device__ __forceinline__ int huge_place(HugeSh &S, int t, bool hit, int &to)
{
  const unsigned hm = __ballot_sync(0xffffffffu, hit);
  const int w = t >> 5, lane = t & 31;
  if (lane == 0) S.c[w] = __popc(hm);
  __syncthreads();
  int before = __popc(hm & ((1u << lane) - 1u)), all = 0;
#pragma unroll
  for (int q = 0; q < HWARP; q++)
  {
    if (q < w) before += S.c[q];
    all += S.c[q];
  }
  __syncthreads();
  const int a = to + before;
  to += all;
  return a;
}

// the sums of the threads' k numbers and of their nn, the same for all of them
__device__ __forceinline__ void huge_sum(HugeSh &S, int t, double *v, int k, int &nn)
{
  const int w = t >> 5;
  for (int q = 0; q < k; q++) v[q] = many_sum(v[q]);
  for (int o = 16; o > 0; o >>= 1) nn += __shfl_xor_sync(0xffffffffu, nn, o);
  if ((t & 31) == 0)
  {
    for (int q = 0; q < k; q++) S.v[w][q] = v[q];
    S.c[w] = nn;
  }
  __syncthreads();
  nn = 0;
  for (int q = 0; q < k; q++) v[q] = 0.0;
  for (int p = 0; p < HWARP; p++)
  {
    for (int q = 0; q < k; q++) v[q] = v[q] + S.v[p][q];
    nn += S.c[p];
  }
  __syncthreads();
}

// Every particle at a squared distance up to that of the radius squared r2 with the margin (Rc2), in B.cd and B.ck in the order of the curve; returns their number (-1: r2 is not a number).  The
// margin of the next search is made larger
__device__ int huge_search(const View &V, HugeSh &S, const HugeB &B, int t, const D4 &c, double r2, double &grow, double &Rc2)
{
  Rc2 = r2 * ((1.0 + grow) * (1.0 + grow));
  grow = 8.0 * grow < HUGE_M1 ? 8.0 * grow : HUGE_M1;
  if (!(Rc2 < 1e300)) return -1;
  // (the tests in single precision: a place is right to 6e-8 of the side of the box, a distance to 2e-7 of itself)
  const float Rf = (float)(sqrt(Rc2) * (1.0 + 2.0e-6) + 1.0e-6 * V.bb[6]);
  const float Rf2 = Rf * Rf;
  const float qx = (float)(c.x - V.bb[0]), qy = (float)(c.y - V.bb[1]), qz = (float)(c.z - V.bb[2]);
  __syncthreads();
  int *at = B.nd, *next = at + B.ncap;
  int l = V.nlev - 1;
  while (l > 0 && V.lcnt[l - 1] <= 16 * HTHR) l--;
  int nt = V.lcnt[l], na = 0;
  for (bool all = true;; all = false)
  {
    na = 0;
    for (int q = t; q < (nt + HTHR - 1) / HTHR * HTHR; q += HTHR)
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
      const int a = huge_place(S, t, hit, na);
      if (hit) next[a] = node;
    }
    __syncthreads();
    int *p = at; at = next; next = p;
    if (l == 0) break;
    l--;
    nt = BR * na;
  }
  int m = 0;
  nt = LEAF * na;
  for (int q = t; q < (nt + HTHR - 1) / HTHR * HTHR; q += HTHR)
  {
    bool hit = false, gas = false;
    double d2 = 0.0;
    const int p = q < nt ? LEAF * at[q / LEAF] + q % LEAF : V.n;
    if (p < V.n)
    {
      const float4 f = V.frec[p];
      const float dx = f.x - qx, dy = f.y - qy, dz = f.z - qz;
      if ((dx * dx + dy * dy) + dz * dz <= Rf2)
      {
        const D4 r = V.rec[p];
        const double ex = c.x - r.x, ey = c.y - r.y, ez = c.z - r.z;
        d2 = (ex * ex + ey * ey) + ez * ez;
        gas = (__float_as_uint(f.w) & 1u) != 0u;
        hit = dle(d2, Rc2);
      }
    }
    const int a = huge_place(S, t, hit, m);
    if (hit) { B.cd[a] = d2; B.ck[a] = (unsigned)p << 1 | (gas ? 1u : 0u); }
  }
  __syncthreads();
  return m;
}

// the particle at place tl of the chunk: its record and its list, as many_particle<true> makes them, and with View::ownnow what k_rown would make of it
template <bool AN>
__device__ __forceinline__ void huge_particle(const View &V, HugeSh &S, const HugeB &B, int t, int tl)
{
  int i, none = 0;
  D4 r;
  bool gas;
  double hin, divvi = 0.0, r2s, Rc2, grow = HUGE_M0;
  load_start(V, tl, i, r, gas, hin, divvi, r2s);
  double hpi = hin;
  int m = huge_search(V, S, B, t, r, r2s, grow, Rc2);
  if (m < 0) return;
  if (gas)
  {
    SolveSt T;
    solve_init(V, hin, divvi, T);
    while (T.phase < 3)
    {
      // (as many_fun)
      const double h2 = T.h * T.h, r2 = 4.0 * h2, ctoh2 = V.ctab / h2;
      if (r2 > Rc2)
      {
        m = huge_search(V, S, B, t, r, r2, grow, Rc2);
        if (m < 0) return;
      }
      double v[2] = {0.0, 0.0};
      for (int q = t; q < m; q += HTHR)
      {
        const double d2 = B.cd[q];
        if (!dlt(d2, r2) || !(B.ck[q] & 1u)) continue;
        double xq = ctoh2 * d2;
        xq = dlt(xq, V.c4) ? xq : V.c4;
        double fq;
        const int it = tab_place(xq, fq);
        const D4 g = V.gd[it];
        v[0] = v[0] + (g.x + fq * g.y);
        v[1] = v[1] - (g.z + fq * g.w);
      }
      huge_sum(S, t, v, 2, none);
      solve_post(T, v[0] - V.nnopt, v[1] / T.h, V.hnr);
    }
    if (T.phase != 3) return;
    hpi = T.hsol + V.hfloor;
  }
  const double r2f = 4.0 * (hpi * hpi);
  if (r2f > Rc2)
  {
    m = huge_search(V, S, B, t, r, r2f, grow, Rc2);
    if (m < 0) return;
  }
  // rho, omega, psi, wn and 0mega
  const double h2 = hpi * hpi, ctoh2 = V.ctab / h2;
  const double hpt = hpi - V.hfloor, h2t = hpt * hpt, ctoh2t = V.ctab / h2t;
  const bool samet = V.hfloor == 0.0;
  double v[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  int nn = 0;
  for (int q = t; q < m; q += HTHR)
  {
    const double r2p = B.cd[q];
    if (!dlt(r2p, r2f)) continue;
    nn++;
    const unsigned w = B.ck[q];
    const bool gj = (w & 1u) != 0u;
    if (!gas && !gj) continue;
    const double amj = V.rec[w >> 1].w, xqr = ctoh2 * r2p, xq = dlt(xqr, V.c4) ? xqr : V.c4;
    double fq;
    const int it = tab_place(xq, fq);
    if (gj)
    {
      const D4 a = V.wd[it];
      v[0] = v[0] + amj * (a.x + fq * a.y);
      v[1] = v[1] + amj * (a.z + fq * a.w);
    }
    if (gas && (V.nselfg == 1 || !gj))
    {
      const double2 p = V.pd[it];
      v[2] = v[2] + amj * (p.x + fq * p.y);
    }
    if (gas && gj && dlt(r2p, 4.0 * h2t))
    {
      int itt = it;
      double fqt = fq;
      if (!(samet && dle(xqr, V.c4))) itt = tab_place(ctoh2t * r2p, fqt);
      const D4 g = V.gd[itt];
      v[3] = v[3] + (g.x + fqt * g.y);
      v[4] = v[4] - (g.z + fqt * g.w);
    }
  }
  huge_sum(S, t, v, 5, nn);
  double rho = v[0], omg = v[1], psi = v[2], om0 = v[4];
  const double wn = v[3];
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
  if (t == 0) S.c[0] = atomicAdd(V.ltot, nn);
  __syncthreads();
  const int base = S.c[0];
  __syncthreads();
  if (base < 0 || nn > V.lroom || base > V.lroom - nn) return;      // (the call is made again with more room)
  int c = base;
  for (int q = t; q < (m + HTHR - 1) / HTHR * HTHR; q += HTHR)
  {
    const bool in = q < m && dlt(B.cd[q], r2f);
    const int a = huge_place(S, t, in, c);
    if (in) V.list[a] = (int)(B.ck[q] >> 1) + 1;
  }
  const int o = V.tbase + tl;
  const float4 f = V.frec[o];
  if (V.ownnow)
  {
    // div v and curl v, with the bits that k_rown gives such a record (own_huge): the sums go by the places in the list, not by those among the candidates
    const float4 x = from_centre(f, V.flo[o], o, f.x, f.y, f.z), vx = V.v4[o];
    const float xu = (AN ? 0.5f : 0.5f * NCUB) / flt_rn(hpi);
    float W[4] = {0.0f, 0.0f, 0.0f, 0.0f}, wm = 0.0f;
    __syncthreads();
    for (int q = t; q < nn; q += HTHR)
    {
      const int p = V.list[base + q] - 1;
      own_pair<AN>(V.cubf, V.nav3, x, vx, xu, from_centre(V.frec[p], V.flo[p], p, f.x, f.y, f.z), V.v4[p], W, wm);
    }
    double w[5] = {dbl_of(W[0]), dbl_of(W[1]), dbl_of(W[2]), dbl_of(W[3]), 0.0};
    huge_sum(S, t, w, 4, none);
    for (int q = 16; q > 0; q >>= 1) wm = fminf(wm, __shfl_xor_sync(0xffffffffu, wm, q));
    if ((t & 31) == 0) S.v[t >> 5][0] = dbl_of(wm);
    __syncthreads();
    if (t == 0)
    {
      for (int p = 0; p < HWARP; p++) wm = fminf(wm, (float)S.v[p][0]);
      for (int q = 0; q < 4; q++) W[q] = (float)w[q];
      V.own[o] = own_end<AN>(W, wm);
    }
    __syncthreads();
  }
  if (t == 0)
  {
    SphOut z;
    z.hp = hpi; z.rho = rho; z.omega = omg; z.om0 = om0; z.psi = psi; z.wn = wn;
    z.idx = i; z.nn = nn; z.first = base; z.flag = 0;
    V.out[o] = z;
    Rec q;
    q.cx = f.x; q.cy = f.y; q.cz = f.z; q.tl = tl; q.nt = 1; q.mask = 1; q.nu = 0; q.uo = -1;
    const int k = atomicAdd(V.sgc + 1, 1);
    V.recs[k] = q;
    if (!V.ownnow) V.recq[atomicAdd(V.sgc + 3, 1)] = k;
  }
}

// (mem: the room of all the blocks, see huge_room)
template <bool AN> __global__ void k_huge(View V, char *mem, int n)
{
  __shared__ HugeSh S;
  const int t = threadIdx.x;
  HugeB B;
  B.cd = (double *)(mem + blockIdx.x * huge_bytes(n));
  B.ck = (unsigned *)(B.cd + huge_cap(n));
  B.nd = (int *)(B.ck + huge_cap(n));
  B.ncap = (int)(huge_cap(n) / LEAF + 8);
  for (;;)
  {
    __syncthreads();
    if (t == 0) S.c[0] = atomicAdd(V.nmany + 1024, 1);
    __syncthreads();
    const int q = S.c[0];
    __syncthreads();
    if (q >= V.nmany[768] || V.nmany[512] != 0) return;      // (the call is made again)
    huge_particle<AN>(V, S, B, t, V.hugeq[q]);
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
  float4 *flo = 0, *cubg = 0, *cubw = 0;      // ngpusphprec=2 (see View)
  int flocap = 0;
  int *oflag = 0, *oscan = 0;
  int *tgt = 0, *cnt = 0;      // cnt[0]: number of particles of the rank
  int tgtn = 0;                // tgt holds 0, 1, 2... and cnt[0] this number (all the particles are the rank's)
  SphOut *out = 0;
  int *list = 0, *ccnt = 0;    // the lists of chunk c start at c*chunk*g_lcap, ccnt[c] entries; ccnt[256+c]: the particles of chunk c in manyq, ccnt[512+c]: those taken, ccnt[768+c]: no room (see View)
  int *manyq = 0;              // the places of the particles of chunk c with many candidates start at c*chunk
  int *hugeq = 0;              // the same of those with too many for k_many; ccnt[1024+c]: how many, ccnt[1280+c]: those taken
  char *hmem = 0;              // the room of the hblk blocks of k_huge, for hcap particles each (see huge_room)
  int hblk = 0, hcap = 0;
  int *sgc = 0;                // 4 counters of k_solve_sg for each chunk (see View)
  int nsm = 0;                 // the multiprocessors of the device
  bool lplace = false;         // the lists of the last call hold places of the curve, and it left the records of its groups (see View): those of chunk c start at c*chunk, its part of ulist at
                               // c*chunk*g_ucap, that of uidx where that of list does
  float4 *v4 = 0, *own = 0;
  Rec *recs = 0;
  int *ulist = 0, *recq = 0;
  unsigned char *uidx = 0;
  int rcap = 0, rchcap = 0, lplacen = 0;
  void *tmp = 0;
  size_t tmpbytes = 0;
  int nlev = 0, loff[MAXLEV], lcnt[MAXLEV], nbox = 0;
  SphOut *hout = 0;            // pinned
  int *hcc = 0;                // pinned: ccnt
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
int g_prec = 0;      // ngpusphprec: 2 the smoothing lengths, the densities and the lists in single precision too (k_solve_sg)
int g_lcap = CAP, g_ucap = SG_ULIST;      // the entries of Dev::list and of Dev::ulist for each particle of a chunk (see more_room)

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

// the particles with more than CAP candidates that k_many was given in the calls whose results were used, those of them that went to k_huge, and the particles left to the CPU (for log0.sph)
long long g_nmany = 0, g_nhuge = 0, g_nleft = 0;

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
  dfree(d.keya); dfree(d.keyb); dfree(d.ida); dfree(d.idb); dfree(d.rec); dfree(d.frec); dfree(d.box); dfree(d.flo); d.flocap = 0;
  dfree(d.oflag); dfree(d.oscan); dfree(d.tgt); dfree(d.cnt); dfree(d.out); dfree(d.list); dfree(d.ccnt); dfree(d.manyq); dfree(d.sgc); dfree(d.tmp);
  dfree(d.hugeq); dfree(d.hmem); d.hblk = d.hcap = 0;
  dfree(d.v4); dfree(d.own); dfree(d.recs); dfree(d.ulist); dfree(d.recq); dfree(d.uidx); d.rcap = d.rchcap = 0; d.lplace = false;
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
    dmalloc(d.bbpart, 12 * std::max((size_t)256, (size_t)ncap / 256 + 1)); dmalloc(d.bb, 11);
    dmalloc(d.keya, ncap); dmalloc(d.keyb, ncap); dmalloc(d.ida, ncap); dmalloc(d.idb, ncap);
    dmalloc(d.rec, ncap); dmalloc(d.frec, ncap);
    // the boxes: the levels sum to less than n/LEAF*(1+1/BR+...) + a few nodes per level
    dmalloc(d.box, 2 * ((size_t)ncap / LEAF * 4 / 3 + 4 * MAXLEV));
    dmalloc(d.oflag, ncap); dmalloc(d.oscan, ncap); dmalloc(d.tgt, ncap); dmalloc(d.cnt, 4); d.tgtn = 0;
    dmalloc(d.out, ocap);
    dmalloc(d.hrecd, ocap); dmalloc(d.fcntd, 4); dmalloc(d.flod, FLCAP);
    dmalloc(d.list, ((size_t)ocap + chcap) * g_lcap);
    dmalloc(d.ccnt, 6 * 256);
    dmalloc(d.manyq, ocap);
    dmalloc(d.hugeq, ocap);
    dmalloc(d.sgc, 4 * 256);
    CK(cudaDeviceGetAttribute(&d.nsm, cudaDevAttrMultiProcessorCount, d.id));
    size_t b1 = 0, b2 = 0;
    CK(cub::DeviceRadixSort::SortPairs(NULL, b1, (unsigned long long *)0, (unsigned long long *)0, (int *)0, (int *)0, ncap, 0, 63));
    CK(cub::DeviceScan::ExclusiveSum(NULL, b2, (int *)0, (int *)0, ncap));
    d.tmpbytes = std::max(b1, b2) + 256;
    CK(cudaMalloc(&d.tmp, d.tmpbytes));
    CK(cudaMallocHost((void **)&d.hout, (size_t)ocap * sizeof(SphOut)));
    CK(cudaMallocHost((void **)&d.hcc, 6 * 256 * sizeof(int)));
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

// the cubic of tab (a function of (r/h)^2, nt entries, the last one the guard) on interval q of NCUB of r/h, 0 to 2: through its values at the ends of the interval and at a third and two
// thirds of it
float4 table_cubic(const double *tab, size_t nt, int q)
{
  const double ct = (double)(nt - 2) / 4.0;
  double v[4];
  for (int m = 0; m < 4; m++)
  {
    const double u = (2.0 / NCUB) * ((double)q + (double)m / 3.0), x = ct * (u * u);
    const size_t ix = std::min((size_t)x, nt - 2);
    v[m] = tab[ix] + (x - (double)ix) * (tab[ix + 1] - tab[ix]);
  }
  return make_float4((float)v[0], (float)(-5.5 * v[0] + 9.0 * v[1] - 4.5 * v[2] + v[3]), (float)(9.0 * v[0] - 22.5 * v[1] + 18.0 * v[2] - 4.5 * v[3]),
                     (float)(-4.5 * v[0] + 13.5 * v[1] - 13.5 * v[2] + 4.5 * v[3]));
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
// (SPHGPU_MANYCAP=K, a test: k_many has room for K candidates in a search with the usual margin, and makes the others with the small one: see many_cand)
int many_cap()
{
  static const int c = getenv("SPHGPU_MANYCAP") ? atoi(getenv("SPHGPU_MANYCAP")) : 1 << 30;
  return c;
}
// SPHGPU_NOHUGE=1 leaves the particles that have too many candidates for k_many to the CPU; SPHGPU_HUGE=K, a test: k_huge makes those with more than K
bool g_hugeoff = false;      // (there is no memory for it)
bool huge_enabled()
{
  static const bool e = getenv("SPHGPU_NOHUGE") == NULL;
  return e && !g_hugeoff;
}
int huge_from()
{
  static const int c = getenv("SPHGPU_HUGE") ? atoi(getenv("SPHGPU_HUGE")) : 1 << 30;
  return c;
}
// the entries that the lists of a chunk of cn particles have room for: CAP for each, and most need less than half of it, so the long lists of k_many have room too.  What does not fit goes to the CPU
// (SPHGPU_MANYROOM, a test: k_many finds this much for each particle; in single precision it is what the room begins with)
inline int list_room(int cn) { return cn * g_lcap; }
int many_room(int cn)
{
  static const int r = getenv("SPHGPU_MANYROOM") ? std::min(CAP, std::max(0, atoi(getenv("SPHGPU_MANYROOM")))) : CAP;
  return g_prec >= 2 ? list_room(cn) : cn * r;
}
// In single precision (ngpusphprec=2) a particle that finds no room for its list cannot go to the CPU: the CPU solves it in double precision, and which particles are the last to ask for room is
// not the same in two runs, so the bits would change from one to the other.  So a call in which some found none is made again (gpusph_rhoh in gpusph.f90) with room for all: the places for each
// particle only grow, and the results do not depend on them.  It happens with more than CAP neighbours on average (nnopt=45, or hfloor larger than most of the smoothing lengths).
int g_lneed = 0, g_uneed = 0;      // the entries for each particle that the last call asked for, if it did not find them
bool g_hneed = false;              // the last call had a particle for k_huge, which had no room for its candidates yet
bool room_short(const int *hcc, int c, int cn)
{
  if (g_prec < 2) return false;
  const bool h = hcc[1024 + c] > 0 && !g_dev[0].hmem;
  if (h) g_hneed = true;
  const long long want = (unsigned)hcc[c];      // (the lists of a few thousand particles of k_huge can be more than an int counts)
  if (want <= list_room(cn) && hcc[768 + c] == 0) return h;
  g_lneed = std::max(g_lneed, (int)((want + cn - 1) / cn));
  g_uneed = std::max(g_uneed, (int)(((long long)hcc[768 + c] + cn - 1) / cn));
  return true;
}
// The room for the candidates of k_huge, all the particles for each of its blocks: as many blocks as HUGEMEM bytes hold, up to HUGEBLK.  Without memory for one block the CPU makes those particles
constexpr int HUGEBLK = 64;
constexpr size_t HUGEMEM = (size_t)128 << 20;
void huge_room(Dev &d)
{
  CK(cudaSetDevice(d.id));
  const size_t one = huge_bytes(d.ncap);
  for (int b = (int)std::min((size_t)HUGEBLK, std::max((size_t)1, HUGEMEM / one)); b > 0; b /= 2)
  {
    try
    {
      dmalloc(d.hmem, (size_t)b * one);
      d.hblk = b; d.hcap = d.ncap;
      return;
    }
    catch (const SphError &)
    {
      cudaGetLastError();
    }
  }
  g_hugeoff = true;
}
// room for the velocities in the order of the curve, and (recs) for the records of the groups
void rec_room(Dev &d, bool recs)
{
  if (!d.v4) dmalloc(d.v4, d.ncap);
  if (!recs || (d.recs && d.rcap >= d.nowncap && d.rchcap >= d.chcap)) return;
  dfree(d.own); dfree(d.recs); dfree(d.ulist); dfree(d.recq); dfree(d.uidx);
  const size_t c = (size_t)d.nowncap + d.chcap;
  dmalloc(d.own, d.ncap); dmalloc(d.recs, c * SG_RECS); dmalloc(d.recq, c * SG_RECS); dmalloc(d.ulist, c * g_ucap); dmalloc(d.uidx, c * g_lcap);
  d.rcap = d.nowncap; d.rchcap = d.chcap;
}
// The lists of k_huge hold up to a whole star each: if they need more room than there is the CPU makes those particles for the rest of the run, and their lists, as it does without memory for the
// candidates.  false: it was not k_huge that wanted the room
bool huge_giveup()
{
  Dev &d = g_dev[0];
  if (!d.hmem) return false;
  CK(cudaSetDevice(d.id));
  CK(cudaDeviceSynchronize());
  dfree(d.hmem);
  d.hblk = d.hcap = 0;
  g_hugeoff = true;
  fprintf(stderr, "StarSmasher (SPH on the GPU): there is no room for the lists of the particles with thousands of neighbours: the CPUs make them from now on\n");
  return true;
}
// (SPHGPU_LISTMAX=K, a test: there is no room for more than K entries for each particle)
bool lists_fit(int l)
{
  static const int most = getenv("SPHGPU_LISTMAX") ? atoi(getenv("SPHGPU_LISTMAX")) : 1 << 30;
  for (size_t k = 0; k < g_dev.size(); k++)
    if (l > most || ((size_t)g_dev[k].nowncap + g_dev[k].chcap) * (size_t)l > 2000000000ULL) return false;
  return true;
}
void lists_free()
{
  for (size_t k = 0; k < g_dev.size(); k++)
  {
    Dev &d = g_dev[k];
    CK(cudaSetDevice(d.id));
    CK(cudaDeviceSynchronize());
    dfree(d.list); dfree(d.own); dfree(d.recs); dfree(d.ulist); dfree(d.recq); dfree(d.uidx);
    d.rcap = d.rchcap = 0;
    d.lplace = false;
  }
}
// (with those of the records: they need as much, and it must be known here whether it is there)
void lists_make(bool recs)
{
  for (size_t k = 0; k < g_dev.size(); k++)
  {
    Dev &d = g_dev[k];
    CK(cudaSetDevice(d.id));
    dmalloc(d.list, ((size_t)d.nowncap + d.chcap) * g_lcap);
    if (recs) rec_room(d, true);
  }
}
void more_room()
{
  if (g_hneed)
  {
    g_hneed = false;
    huge_room(g_dev[0]);
    if (g_lneed == 0 && g_uneed == 0) return;
  }
  const int l0 = g_lcap, u0 = g_ucap;
  const int l = g_lneed > g_lcap ? (g_lneed + g_lneed / 4 + 7) / 8 * 8 : g_lcap, u = g_uneed > g_ucap ? (g_uneed + g_uneed / 4 + 7) / 8 * 8 : g_ucap;
  g_lneed = g_uneed = 0;
  if (!lists_fit(std::max(l, u)))
  {
    if (huge_giveup()) return;
    throw SphError(4, "the neighbour lists are too long for the room that their places can count");
  }
  const bool recs = g_dev[0].recs != 0;
  lists_free();
  g_lcap = l;
  g_ucap = u;
  try
  {
    lists_make(recs);
  }
  catch (const SphError &)
  {
    cudaGetLastError();
    if (!huge_giveup()) throw;
    lists_free();
    g_lcap = l0;
    g_ucap = u0;
    lists_make(recs);
    CK(cudaSetDevice(g_dev[0].id));
    return;
  }
  fprintf(stderr, "StarSmasher (SPH on the GPU): the neighbour lists did not fit: they are made again, with %d places for each particle and %d for the unions of the groups\n", g_lcap, g_ucap);
  CK(cudaSetDevice(g_dev[0].id));
}

// The number of the data that the tree of the gravity is made from (the particles on the device in the order of the curve, and their records): another one whenever something writes them
long long g_tid = 0;

// Copies the particles to the device and builds the tree of boxes there, up to the places of the rank's particles in the
// order of the curve (d.tgt, d.cnt[0]): asynchronous.  hp: the smoothing lengths of the rank's particles (nown of them).
// S (resident): the integration has packed the particles (pos, vel) and left the boxes of its blocks in d.bbpart; velocities=true: they are wanted in the order of the curve
// hold: as Order::step
struct Start { const D4 *pos, *vel; bool velocities; int more; };      // (more: boxes behind those of the blocks)
void upload_and_build(Dev &d, int n, int nlow, int nup, const double *x, const double *y, const double *z, const double *am,
                      const double *u, const double *hp, const double *divv, int hold, bool resident = false, const Start *S = 0)
{
  CK(cudaSetDevice(d.id));
  const int nown = nup - nlow;
  const bool mk = (&d == &g_dev[0]);
  if (mk) mark("start", d.st);
  g_tid++;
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
  const int nbb = S ? nblocks(n, 256) + S->more : std::min(256, nblocks(n, 256));
  if (!S) k_bbox<<<nbb, 256, 0, d.st>>>(n, d.x, d.y, d.z, d.bbpart);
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
  if (!S)
  {
    k_gather<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.idb, d.x, d.y, d.z, d.am, d.u, d.bb, d.rec, d.frec);
    if (g_prec >= 2)
    {
      if (d.flocap < d.ncap) { dfree(d.flo); d.flocap = 0; dmalloc(d.flo, d.ncap); d.flocap = d.ncap; }
      k_gather_lo<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.idb, d.x, d.y, d.z, d.am, d.bb, d.flo);
    }
  }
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
  if (S)
  {
    BoxLev L;
    L.n = d.nlev;
    memcpy(L.off, d.loff, sizeof L.off); memcpy(L.cnt, d.lcnt, sizeof L.cnt);
    k_gather_all<<<nblocks(n, GAT), GAT, 0, d.st>>>(n, d.idb, S->pos, S->vel, S->velocities ? 1 : 0, d.bb, d.rec, d.frec, d.flo, d.v4, L, d.box);
    int l = GATL;
    for (; l < d.nlev && d.lcnt[l] > 2048; l++) k_upbox<<<nblocks(d.lcnt[l], 128), 128, 0, d.st>>>(d.lcnt[l], d.lcnt[l - 1], d.loff[l - 1], d.loff[l], d.box);
    if (l < d.nlev) k_boxtop<<<1, 256, 0, d.st>>>(l, L, d.box);
  }
  else
  {
    k_leafbox<<<nblocks(nl, 128), 128, 0, d.st>>>(n, nl, d.frec, d.box);
    for (int l = 1; l < d.nlev; l++)
      k_upbox<<<nblocks(d.lcnt[l], 128), 128, 0, d.st>>>(d.lcnt[l], d.lcnt[l - 1], d.loff[l - 1], d.loff[l], d.box);
  }
  if (mk) mark("boxes", d.st);
  // the particles of the rank, in the order of the curve (if all are the rank's the list is the one of the last call)
  if (nown != n || d.tgtn != n)
  {
    CK(cudaMemsetAsync(d.cnt, 0, 4 * sizeof(int), d.st));
    k_ownflag<<<nblocks(n, 256), 256, 0, d.st>>>(n, nlow, nup, d.idb, d.oflag);
    bytes = d.tmpbytes;
    CK(cub::DeviceScan::ExclusiveSum(d.tmp, bytes, d.oflag, d.oscan, n, d.st));
    k_ownlist<<<nblocks(n, 256), 256, 0, d.st>>>(n, d.oflag, d.oscan, d.tgt, d.cnt);
    d.tgtn = nown == n ? n : 0;
  }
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
  V.f_hfloor = (float)V.hfloor; V.f_hnr = (float)V.hnr; V.f_dxfrac = (float)V.dxfrac; V.f_nnopt = (float)ph.nnopt; V.samet = V.hfloor == 0.0 ? 1 : 0;
  V.tgt = d.tgt; V.ntgt = d.cnt; V.bb = d.bb;
  V.flagmod = getenv("SPHGPU_FLAGMOD") ? atoi(getenv("SPHGPU_FLAGMOD")) : 0;
  V.dev = idev; V.ndev = ndev;
  V.out = d.out;
  if (g_prec >= 2) V.flo = d.flo;
  V.ltop = d.nlev - 1;
  while (V.ltop > 0 && d.lcnt[V.ltop - 1] <= SG_TOP) V.ltop--;
  V.cubg = d.cubg; V.cubw = d.cubw;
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

// what the call of the smoothing lengths being launched is to do for the forces: here (the lists stay on the device), and the velocities that are there already (0: none), with the table of the
// pressure and nav3 (see View::ownnow)
struct ForF { bool here; const double *vx, *vy, *vz; const float4 *cub; int nav3; };
ForF g_forf = {false, 0, 0, 0, 0, 0};
bool g_start = false;               // the kernels of the call that is being launched find the velocities in the order of the curve (k_gather_all)

// Launches the work of one device: for each chunk of its particles the kernel (on one of four streams, so that the tail of one chunk is
// filled by the next), then an event.  Asynchronous.  ev: with SPHGPU_PROF=2 on the first device, the events between the kernels.
void launch_chunks(Dev &d, const View &V0, int slice, int ch, std::vector<cudaEvent_t> *ev)
{
  CK(cudaSetDevice(d.id));
  const int nch = (slice + ch - 1) / ch;
  if (nch > 250) throw SphError(3, "too many chunks");
  CK(cudaMemsetAsync(d.ccnt, 0, 6 * 256 * sizeof(int), d.st));
  CK(cudaMemsetAsync(d.sgc, 0, 4 * 256 * sizeof(int), d.st));
  d.lplace = g_forf.here && V0.flo && V0.ndev == 1 && V0.nlow == 0 && V0.nup == V0.n && slice == V0.n;
  d.lplacen = V0.n;
  // (SPHGPU_NOROOM=K, a test: the K-th solve in single precision finds room for one neighbour of each particle, and is made again: see more_room)
  static const int noroom = getenv("SPHGPU_NOROOM") ? atoi(getenv("SPHGPU_NOROOM")) : 0;
  static int solves = 0;
  const bool one = noroom > 0 && V0.flo && ++solves == noroom;
  const ForF vs = g_forf;
  if (V0.flo)
  {
    rec_room(d, d.lplace);
    if (!g_start) k_gather_v<<<nblocks(V0.n, 256), 256, 0, d.st>>>(V0.n, d.idb, vs.vx, vs.vy, vs.vz, d.flo, d.v4);
  }
  CK(cudaEventRecord(d.evB, d.st));
  for (int c = 0; c < nch; c++)
  {
    cudaStream_t sc = d.sc[c % 4];
    CK(cudaStreamWaitEvent(sc, d.evB, 0));
    View V = V0;
    V.tbase = c * ch;
    V.cn = std::min(ch, slice - c * ch);
    V.list = d.list + (size_t)c * ch * g_lcap;
    V.ltot = d.ccnt + c;
    V.manyq = many_enabled() ? d.manyq + (size_t)c * ch : 0;
    V.nmany = d.ccnt + 256 + c;
    V.mcap = many_cap();
    V.hugeq = d.lplace && huge_enabled() ? d.hugeq + (size_t)c * ch : 0;
    V.mhuge = huge_from();
    V.lroom = one ? V.cn : many_room(V.cn);
    if (ev)
    {
      cudaEvent_t e;
      cudaEventCreate(&e); cudaEventRecord(e, sc); ev->push_back(e);
    }
    V.lplace = d.lplace ? 1 : 0;
    V.sgc = d.sgc + 4 * c;
    V.v4 = d.v4;
    if (V.lplace)
    {
      const size_t b = (size_t)c * ch;
      V.recs = d.recs + b * SG_RECS; V.recq = d.recq + b * SG_RECS; V.ulist = d.ulist + b * g_ucap; V.uidx = d.uidx + b * g_lcap; V.own = d.own; V.ucap = g_ucap;
      V.ownnow = vs.vx && vs.cub ? 1 : 0; V.cubf = vs.cub; V.nav3 = vs.nav3;
    }
    if (V.flo)
    {
      const int nb = std::min(SG_BLK * d.nsm, nblocks(V.cn, SG_T * SGTHR / 32));
      if (forms_on(V.hfloor)) k_solve_sg<true><<<nb, SGTHR, 0, sc>>>(V);
      else k_solve_sg<false><<<nb, SGTHR, 0, sc>>>(V);
    }
    else k_solve<<<nblocks(V.cn, NTHR), NTHR, 0, sc>>>(V);
    if (V.manyq && V.lplace) k_many<true><<<std::min(MBLK, nblocks(V.cn, 32)), 32, 0, sc>>>(V);
    else if (V.manyq) k_many<false><<<std::min(MBLK, nblocks(V.cn, 32)), 32, 0, sc>>>(V);
    CK(cudaGetLastError());
    if (V.manyq && V.hugeq && d.hmem)
    {
      if (c > 0) CK(cudaStreamWaitEvent(sc, d.evS[c - 1], 0));      // (the chunks share the room of the candidates)
      if (forms_on(V.hfloor)) k_huge<true><<<d.hblk, HTHR, 0, sc>>>(V, d.hmem, d.hcap);
      else k_huge<false><<<d.hblk, HTHR, 0, sc>>>(V, d.hmem, d.hcap);
      CK(cudaGetLastError());
    }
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
  if (g_prec >= 2) return 0;      // (k_solve_sg does not read them)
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
  bool full = false, more = false;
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
      if (g_prec >= 2) CK(cudaMemcpyAsync(&d.hcc[768 + c], d.ccnt + 768 + c, sizeof(int), cudaMemcpyDeviceToHost, d.st2));
      if (g_prec >= 2) CK(cudaMemcpyAsync(&d.hcc[1024 + c], d.ccnt + 1024 + c, sizeof(int), cudaMemcpyDeviceToHost, d.st2));
      CK(cudaStreamSynchronize(d.st2));
      const int o0 = c * ch, o1 = std::min(slice[k], (c + 1) * ch);
      if (room_short(d.hcc, c, o1 - o0)) more = true;
      const int tot = std::min(d.hcc[c], list_room(o1 - o0));      // (more: what was asked for by k_many and did not fit)
      base[k][c] = hb;
      if ((size_t)(hb + tot) > H.listcap || more) full = true;
      if (!full)
      {
        CK(cudaMemcpyAsync(d.hout + o0, d.out + o0, (size_t)(o1 - o0) * sizeof(SphOut), cudaMemcpyDeviceToHost, d.st2));
        if (!H.skiplist) CK(cudaMemcpyAsync(H.list + hb, d.list + (size_t)c * ch * g_lcap, (size_t)tot * 4, cudaMemcpyDeviceToHost, d.st2));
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
  if (full) { *ierr = more ? 5 : 2; return; }
  g_ls.valid = true; g_ls.ch = ch; g_ls.base = base; g_ls.tot = tots;
  if (nchmax > 0) spread(nchmax - 1);
  *ltot = (int)hb;
  if (nflagged) *nflagged = nfl;
  g_nleft += nfl;
  for (int k = 0; k < ndev && many_enabled(); k++)
    for (int c = 0; c < nch[k]; c++) { g_nmany += g_dev[k].hcc[256 + c]; if (g_prec >= 2) g_nhuge += g_dev[k].hcc[1024 + c]; }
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
  cudaEvent_t evD = 0;                  // div v of this step is on the CPU, if it was sent (dsent)
  bool dsent = false;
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

// The step that stays on the device (one device, Direct with the state, the forces made in advance and the tree of the gravity made on the device).  When the device goes on by itself and nothing on
// the CPU reads the particles, the CPU needs from a step only the numbers that it writes in the log and in the energy file: the device makes the sums (k_enout), and the arrays of the CPU are
// left as they were, step after step.  What is not copied is said here: the state (Direct::sv), the results of the smoothing lengths (hp, rho, nn), the pressures and temperatures, and what the forces
// give (div v and the potential; Direct::held for the rest).
// The CPU may still want them at the end of a step (a snapshot, a checkpoint, the end of the run) or in the middle of one (particles that it has to solve, a visit of the gravity to be made again, a step
// that is not the one the device went on with): keep_bring gives it all of them.  By then the device may have made the next step, which has other arrays for what it writes: the ones of
// this step are those that were changed for them, here (gone_*), until the next step is launched.
// SPHGPU_NOKEEP=1 turns it off (the energies in the files are then the sums of the CPU: the last digit of one of them can differ).  Two tests: SPHGPU_KEEPCHECK=1 fills with NaN the arrays that
// the CPU is not to read, and with 2 the CPU makes the sums of enout too and compares them with those of the device (gi_enout in gpusph.f90)
struct Keep
{
  bool want = false;                    // the CPU says that it can do without (gpu_sph_keep_)
  bool state = false, res = false, eos = false, frc = false;      // on the device only
  bool gone_st = false, gone_h = false, gone_eos = false;         // the arrays of this step are the ones here
  size_t cap = 0;
  double *st[11] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  HRec *hrec = 0;
  double *por2 = 0, *temp = 0;
  double *hp = 0, *rho = 0;             // the arrays of the CPU that Direct has not
  int *nn = 0;
  int n = 0;
  int nroom = 0;                        // the particles for which there is room in all of them, also in those that have taken the place of a longer one
  bool off = false;                     // no memory
  long n_step = 0, n_bring = 0;
  long stay = 0;                        // the number of the stay: the steps that follow one another without the CPU having the particles in between have the same
};
Keep g_kp;
// true if the particles have not left the device since the last call with this stay (-1 to begin with, and to forget): nothing on the CPU can have changed them, so what was found by looking at all
// of them still holds.  The threads of the CPU are then not called at all in a step that stays on the device: they need not be awake for it, and it does not wait for the last of them to have its turn where other programs run on the same processors
bool stayed(long *stay)
{
  const long now = g_kp.state ? g_kp.stay : -1;
  const bool same = now >= 0 && now == *stay;
  *stay = now;
  return same;
}
bool keep_enabled()
{
  static const bool e = getenv("SPHGPU_NOKEEP") == NULL;
  return e && !g_kp.off;
}
void keep_bring();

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
  cudaEvent_t *e[] = {&g_dir.evP, &g_dir.evA, &g_dir.evD, &g_dir.evV, &g_dir.evW, &g_dir.evG};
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
  if (g_kp.state) keep_bring();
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
  g_kp.frc = false;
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
  CK(cudaMemcpyAsync(d.hcc, d.ccnt, (size_t)((g_prec >= 2 ? 1024 : 256) + nch) * sizeof(int), cudaMemcpyDeviceToHost, d.st2));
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
  bool full = false, more = false;
  for (int c = 0; c < nch; c++)
  {
    if (room_short(d.hcc, c, std::min(ch, nown - c * ch))) more = true;
    const long long tot = std::min(d.hcc[c], list_room(std::min(ch, nown - c * ch)));
    base[0][c] = hb;
    if ((size_t)(hb + tot) > H.listcap) full = true;
    tots[0][c] = tot;
    hb += tot;
  }
  // (evC is behind everything that this call has queued on st2 and on the streams of the solve.  With the forces queued on st, see FAhead, nothing else is waited for: a stream can share its place in the
  // queues of the device with others, and to synchronise it is then to wait for them too, here the gravity made in advance)
  if (!ahead)
  {
    CK(cudaStreamSynchronize(d.st2));
    CK(cudaStreamSynchronize(d.st));
    for (int q = 0; q < 4; q++) CK(cudaStreamSynchronize(d.sc[q]));
  }
  g_ls.valid = false;
  g_lazy.pending = false;
  if (full || more) { *ierr = more ? 5 : 2; return; }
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
  for (int c = 0; c < nch; c++) { g_nmany += d.hcc[256 + c]; if (g_prec >= 2) g_nhuge += d.hcc[1024 + c]; }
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
// soon as the pair terms are done, and the six sums of the particles in FSLICES slices of the particles, each slice when the scatter kernel of that slice is done (the
// sum of a particle is made by one thread, so a slice is final when its kernel is): only the copy of the last slice is left to wait for, which takes a few per cent of
// the time of the copy of all of them (0.6 ms on an L40S at the collision of two stars, 0.1 ms after).  It changes no number.
constexpr int PBCHUNK = 512;   // pb_chunk of pairbuf.f90
constexpr int FSLICES = 4;     // the sums on the neighbours are made and brought back to the host in this many slices of the particles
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
__device__ __forceinline__ float steep2f(const FPar &P, float h, float om, float rho)
{
  if (!((float)P.sf > 0.0f) || !(rho > 0.0f)) return 1.0f;
  const float s = 3.0f + h * om / rho, k = (float)P.sk + s;
  return s > 3.0f ? fmaxf(1.0f, k * k * ((float)P.sc - 0.5f / s) * (float)P.sf) : 1.0f;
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
  int *inv;                        // with the records of the smoothing-length kernel: the record of each place of the work (-1: not done by this device)
  const SphOut *sout;              // those records
  int sch;                         // and the places of a chunk of its lists
  int lcap, ucap;                  // the entries of list and of ulist for each of them (g_lcap, g_ucap)
  const int *list;
  const int *act;
  const int *tp, *tiw;             // the particle (from 1) and its place in the work of the rank (from 1), for all targets
  int contig, p0;                  // contig=1: the target t (from 0) is the particle p0+t (from 1), and its place in the work is t+1 (tp and tiw hold the same)
  const int *eoff;                 // where the entries of the targets of this device start (nts+1 of them)
  const double2 *dw, *dg;          // the tables of the kernel: each entry with the next one less it
  // ngpusphprec=1 (see SPlace): the tables, the particles as k_fpack_sp makes them, and what is kept of every entry, in the room of c and at the same places: csij and csijgc, and what the second is made from
  const float4 *cub, *pf, *vf;
  float2 *cs, *ct;
  int prec;                        // 1: the terms of the pairs and their sums in single precision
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
  // both=1: each particle makes both terms of its pairs (k_rown, k_rsum): what they read of a particle (see k_rpack), 1 if hfloor is 0 (samet), the sums of what is given to others
  int both, samet;
  float4 *pq;
  long long *fix;
  // the records of the groups and what goes with them, on the curve as pq and fix are (see View and Rec); nch: the chunks
  const float4 *frec, *flo;
  float4 *v4, *own;
  Rec *recs;
  int *sgc, *recq;
  const int *ulist;
  const unsigned char *uidx;
  int nch;
  float4 *raw;      // (both) the results of k_rsum, two for each place: the sum and its correction (KSum) of x and y, and of z and du/dt
  int an;           // (both) the functions of the kernel by formulas (see form_same)
  float4 *wb;       // (nfew>0) the boxes of each 32 places of the curve (4 each, see few_box), or 0
  // (nfew>0) for each place of the curve the sum of the squares of what curv_r gives for its neighbours (see k_few_lim): of those in its own list, and of the others, in units of 1/(4096 stt^2); 0: not made.
  // stt: the square of a step; of what a particle gives to one that does not have it in its list, less than STLEAST/stt is left out
  float *stf;
  unsigned long long *stu;
  float stt;
};

// (ahead) The entries set aside for a particle that the CPU solves (FView::res): at least FLRES, and more than the longest list of the step before (see ahead_usable), so a place with this many is one of
// those.  If a list of the device turns out to be as long, nothing that was queued is used.
constexpr int FLRES = 255;
constexpr long long PORLATER = 0x7ff80a11ead00001LL;     // (ahead) in por2: the CPU makes the pressure of this particle (the bits of a NaN that no operation gives)
static_assert(FLRES > CAP, "the entries set aside for a particle that the CPU solves");
constexpr int NFLARGE = 7;                             // (with both: [5] is 1 if a term did not fit in the sums in fixed point; [4] and [6] the places that k_blong has taken in each loop)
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
  q.p = s.idx; q.nn = s.nn; q.off = (o / V.sch) * V.sch * V.lcap + s.first; q.valid = 1;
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

// The forces in single precision (ngpusphprec=1).
// A position is the sum of two floats (k_fpack_sp), so the difference of two positions is right to the last bit of a float however far from the origin they are.  One loop over the neighbours makes the
// sums of div v, curl v and of the forces: the viscosity of a pair is a polynomial of second degree in the factor of Balsara over the speed of sound, which is known only when the loop is over, so its
// sums are made for each power of it (NTS sums in all), and what a pair gives to its other particle is completed by a second loop over the numbers that the first one left (cs).  The sums of the
// pressure and of the gravity keep what each addition loses (Kahan).  The kernel functions are cubic polynomials in r/h on NCUB intervals (tables of 4 KB, which stay in the cache of the threads).
constexpr int NTS = 19;       // 0-2 the pressure, 3-5 the gravity correction, 6-8 and 9-11 the viscosity (first and second power), 12-14 curl v, 15 div v, 16-18 du/dt (pressure, viscosity)
// The correction for the smoothing length divides dg/dh of a pair by the sum of dg/dh over the neighbours (bonet_0mega; times h it is the sum of -dg/du u, about 80 with nnopt=23).  Only the neighbours
// between 1.5h and 2h count.  A particle can have one alone there, just inside the edge (often with nnopt=15; with nnopt=23 a few times in a whole run of a million particles): the sum and its only term
// are then two numbers near zero, their ratio is 1, and in single precision it could be -10000.  Below this limit the correction is left out, as rho_and_h does where the sum is zero: there the
// neighbours do not say what the smoothing length is.  Above it the ratio is right to half a part in a hundred, and to a part in a million where the sum is of the usual size
constexpr double OM0_LEAST = 1.0e-4;
struct KSum
{
  float s, c;
};
__device__ __forceinline__ void kadd(KSum &k, float v)
{
  const float y = v - k.c, t = k.s + y;
  k.c = (t - k.s) - y;
  k.s = t;
}
__device__ __forceinline__ double kval(const KSum &k) { return (double)k.s - (double)k.c; }
__device__ __forceinline__ void sadd(int a, KSum &k, float v)
{
  if (a < 6 || a == 16) kadd(k, v);
  else k.s = k.s + v;
}

__global__ void k_fpack_sp(int n, const D4 *pos, const D4 *vel, float4 *pf, float4 *vf)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const D4 p = pos[i], v = vel[i];
  const float x = (float)p.x, y = (float)p.y, z = (float)p.z;
  pf[2 * i] = make_float4(x, y, z, (float)p.w);
  pf[2 * i + 1] = make_float4((float)(p.x - (double)x), (float)(p.y - (double)y), (float)(p.z - (double)z), v.w != 0.0 ? (float)(1.0 / p.w) : 0.0f);      // (0: not gas)
  vf[i] = make_float4((float)v.x, (float)v.y, (float)v.z, 0.0f);
}

// a particle whose pairs are made
struct SPlace
{
  int p, nn, fo;
  float4 a, b, v;
  float xu, xut, ih5, h, por2, omr, psr;
  double rho, por2d, st;      // (st: steep2)
  bool gas, act;
};
struct STerm
{
  float t[NTS];
  float2 c;       // the coefficients of the pressure and of the gravity correction
  float2 v;       // the variable of the viscosity (0: the particles do not approach each other), dw/dh
};

__device__ __forceinline__ bool place_sp(const FView &V, int tl, const double *por2v, SPlace &L)
{
  TPar tq;
  if (!load_place(V, tl, tq))
  {
    FOut o;
    o.udot = 0.0; o.uij = 0.0; o.divv = 0.0; o.p = -1; o.pad = 0;
    V.out[tl] = o;
    return false;
  }
  L.p = tq.p; L.nn = tq.nn; L.fo = tq.off;
  L.a = V.pf[2 * L.p]; L.b = V.pf[2 * L.p + 1]; L.v = V.vf[L.p];
  const double h = tq.hp, ht = h - V.P.hfloor, h2 = h * h, iht2 = 1.0 / (ht * ht), q = fabs(tq.om0 * ht) < OM0_LEAST ? 0.0 : 1.0 / tq.om0 * iht2;
  L.rho = tq.rho; L.por2d = por2v ? *por2v : V.por2[L.p]; L.st = steep2(V.P, h, tq.om, tq.rho);
  L.h = (float)h; L.por2 = (float)L.por2d;
  L.xu = (float)(0.5 * NCUB / h); L.xut = (float)(0.5 * NCUB / ht); L.ih5 = (float)(1.0 / (h * (h2 * h2)));
  L.omr = (float)(tq.om * q * L.por2d); L.psr = V.P.ngr ? (float)(0.5 * tq.psi * q) : 0.0f;      // (the factors of dg/dh, over the mass of the neighbour)
  L.gas = L.b.w != 0.0f;
  L.act = V.P.blocks ? V.act[L.p] != 0 : true;
  return true;
}

// the terms of the pair of L with the particle j (from 0); false if there is no term of the forces
__device__ __forceinline__ bool term_sp(const FView &V, const SPlace &L, int j, STerm &T)
{
  const float4 a = V.pf[2 * j], b = V.pf[2 * j + 1], v = V.vf[j];
  const float dx = (L.a.x - a.x) + (L.b.x - b.x), dy = (L.a.y - a.y) + (L.b.y - b.y), dz = (L.a.z - a.z) + (L.b.z - b.z);
  const float dvx = L.v.x - v.x, dvy = L.v.y - v.y, dvz = L.v.z - v.z;
  const float r2 = dx * dx + dy * dy + dz * dz, r = sqrtf(r2);
  const float divin = dx * dvx + dy * dvy + dz * dvz;
  const float x = fminf(r * L.xu, NCUB - 0.00002f), xt = r * L.xut;
  const int it = (int)x, itt = min((int)xt, NCUB - 1);
  const float q = x - (float)it, qt = xt - (float)itt;
  const float4 w = V.cub[2 * it], g = V.cub[2 * itt + 1];
  const float dw = b.w != 0.0f ? (((w.w * q + w.z) * q + w.y) * q + w.x) * L.ih5 : 0.0f;
  const float mdw = a.w * dw;
  T.t[12] = mdw * (dz * dvy - dy * dvz);
  T.t[13] = mdw * (dx * dvz - dz * dvx);
  T.t[14] = mdw * (dy * dvx - dx * dvy);
  T.t[15] = -(mdw * divin);
  const bool term = L.gas && b.w != 0.0f && (L.act || V.act[j] != 0);
  float cp = 0.0f, cg = 0.0f, u = 0.0f;
  if (term)
  {
    const float dg = xt < (float)NCUB ? (((g.w * qt + g.z) * qt + g.y) * qt + g.x) * b.w : 0.0f;
    cp = L.por2 * dw - L.omr * dg;
    cg = -(L.psr * dg);
    if (divin < 0.0f && r2 > 0.0f) u = V.P.nav3 ? divin / r : (L.h * divin) / r2;
  }
  const float ep = -(a.w * cp), eg = -(a.w * cg), u1 = mdw * u, u2 = u1 * u;
  T.t[0] = ep * dx; T.t[1] = ep * dy; T.t[2] = ep * dz;
  T.t[3] = eg * dx; T.t[4] = eg * dy; T.t[5] = eg * dz;
  T.t[6] = u1 * dx; T.t[7] = u1 * dy; T.t[8] = u1 * dz;
  T.t[9] = u2 * dx; T.t[10] = u2 * dy; T.t[11] = u2 * dz;
  T.t[16] = -(ep * divin); T.t[17] = u1 * divin; T.t[18] = u2 * divin;
  T.c = make_float2(cp, cg);
  T.v = make_float2(u, dw);
  return term;
}

// the results of the particle from its sums (written if wr); f1 and f2: what the first and the second power of the viscosity are multiplied by.  umin: the least of its u, some: it has a term
__device__ __forceinline__ void place_end_sp(const FView &V, const SPlace &L, int tl, const KSum *S, float umin, bool some, bool wr, float &f1, float &f2)
{
  const float ir = L.rho > 0.0 ? (float)(1.0 / L.rho) : 0.0f;
  const float cx = S[12].s * ir, cy = S[13].s * ir, cz = S[14].s * ir, dvv = S[15].s * ir;
  f1 = f2 = 0.0f;
  if (umin < 0.0f)
  {
    const float ci = sqrtf(((float)V.P.gam * L.por2) * (float)L.rho);
    const float fc = fabsf(dvv) / ((fabsf(dvv) + sqrtf(cx * cx + cy * cy + cz * cz)) + (0.00001f * ci) / L.h) / ci;
    f1 = (0.5f * L.por2) * ((float)V.P.alpha1 * fc);
    f2 = (0.5f * L.por2) * ((float)V.P.beta1 * (fc * fc));
    if (wr && fabsf(umin * fc) > 1.0e8f) atomicAdd(V.nlarge, 1);
  }
  if (!wr) return;
  const size_t n = (size_t)V.n;
  for (int a = 0; a < 3; a++) V.acc[a * n + L.p] = kval(S[a]);
  for (int a = 3; a < 6; a++) V.acc[a * n + L.p] = kval(S[a]) - (double)(f1 * S[a + 3].s + f2 * S[a + 6].s);
  const double v = (double)(f1 * S[17].s + f2 * S[18].s);
  FOut o;
  o.udot = V.P.nintvar2 ? kval(S[16]) + (V.P.relaxnoheat ? 0.0 : v) : V.P.udotother ? 2.0 * v : 0.0;
  const double uv = some && L.act ? (L.por2d + (double)(f1 * umin + f2 * (umin * umin))) * L.rho : 0.0;
  o.uij = uv > 0.0 ? uv * L.st : 0.0;
  o.divv = (double)dvv; o.p = L.p; o.pad = 0;
  V.out[tl] = o;
}

// where the k-th entry of the place tl is in cs: at the first of these + k * the second
__device__ __forceinline__ void place_cs(const FView &V, int tl, int &cb, int &cst)
{
  cb = V.cil ? V.wbase[tl >> 5] + (tl & 31) : V.eoff[tl];
  cst = V.cil ? 32 : 1;
}
__device__ __forceinline__ void entry_key(const FView &V, int t, int e0, int k, int key)
{
  V.key[e0 + k] = key;
  if (V.vpack) V.val[e0 + k] = (t << V.kshift) | k;
  else
  {
    V.et[e0 + k] = t;
    V.val[e0 + k] = e0 + k;
  }
}
__device__ __forceinline__ void entry_visc(const FView &V, int e, float f1, float f2)
{
  const float2 v = V.ct[e];
  if (v.x < 0.0f) V.cs[e].y = V.cs[e].y + v.y * (f1 * v.x + f2 * (v.x * v.x));
}

__device__ __forceinline__ void pair_terms_sp(const FView &V, int tl)
{
  SPlace L;
  if (!place_sp(V, tl, 0, L)) return;
  const int t = V.t0 + tl, e0 = V.eoff[tl];
  int cb, cst;
  place_cs(V, tl, cb, cst);
  KSum S[NTS];
#pragma unroll
  for (int a = 0; a < NTS; a++) S[a].s = S[a].c = 0.0f;
  float umin = 0.0f;
  bool some = false;
  for (int k = 0; k < L.nn; k++)
  {
    const int j = V.list[L.fo + k] - 1;
    STerm T;
    const bool term = term_sp(V, L, j, T);
#pragma unroll
    for (int a = 0; a < NTS; a++) sadd(a, S[a], T.t[a]);
    umin = fminf(umin, T.v.x);
    some = some || term;
    V.cs[cb + k * cst] = T.c;
    V.ct[cb + k * cst] = T.v;
    if (V.wkeys) entry_key(V, t, e0, k, term && (!V.P.blocks || V.act[j] != 0) ? j : V.n);
  }
  float f1, f2;
  place_end_sp(V, L, tl, S, umin, some, true, f1, f2);
  if (umin < 0.0f) for (int k = 0; k < L.nn; k++) entry_visc(V, cb + k * cst, f1, f2);
}

__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fpair_sp(FView V)
{
  const int tl = blockIdx.x * FTHR + threadIdx.x;
  if (tl >= V.nts) return;
  if (V.ahead && (!ahead_fits(V) || ahead_later(V, tl, V.por2[tl]))) return;
  if (V.longq && V.eoff[tl + 1] - V.eoff[tl] > CAP) return;      // (k_fpair_long)
  pair_terms_sp(V, tl);
}

// The same made by the 32 threads of a block together (see pair_terms_block): the same operations in the same order for each sum, so the same bits.
struct PairShF
{
  float t[32][NTS];
  int on[32];
};
__device__ void pair_terms_block_sp(const FView &V, PairShF &H, int l, int tl, const double *por2v)
{
  SPlace L;
  if (!place_sp(V, tl, por2v, L)) return;
  const int t = V.t0 + tl, e0 = V.eoff[tl];
  int cb, cst;
  place_cs(V, tl, cb, cst);
  KSum m = {0.0f, 0.0f};
  float umin = 0.0f;
  int some = 0;
  for (int k0 = 0; k0 < L.nn; k0 += 32)
  {
    const int k = k0 + l;
    __syncthreads();
    H.on[l] = k < L.nn ? 1 : 0;
    if (k < L.nn)
    {
      const int j = V.list[L.fo + k] - 1;
      STerm T;
      const bool term = term_sp(V, L, j, T);
#pragma unroll
      for (int a = 0; a < NTS; a++) H.t[l][a] = T.t[a];
      umin = fminf(umin, T.v.x);
      some |= term ? 1 : 0;
      V.cs[cb + k * cst] = T.c;
      V.ct[cb + k * cst] = T.v;
      if (V.wkeys) entry_key(V, t, e0, k, term && (!V.P.blocks || V.act[j] != 0) ? j : V.n);
    }
    __syncthreads();
    if (l < NTS) for (int q = 0; q < 32; q++) if (H.on[q]) sadd(l, m, H.t[q][l]);
  }
  KSum S[NTS];
  for (int a = 0; a < NTS; a++) { S[a].s = __shfl_sync(0xffffffffu, m.s, a); S[a].c = __shfl_sync(0xffffffffu, m.c, a); }
  for (int o = 16; o > 0; o >>= 1)
  {
    umin = fminf(umin, __shfl_xor_sync(0xffffffffu, umin, o));
    some |= __shfl_xor_sync(0xffffffffu, some, o);
  }
  float f1, f2;
  place_end_sp(V, L, tl, S, umin, some != 0, l == 0, f1, f2);
  if (umin < 0.0f) for (int k = l; k < L.nn; k += 32) entry_visc(V, cb + k * cst, f1, f2);
}

__global__ void k_fpair_long_sp(FView V)
{
  __shared__ PairShF H;
  if (V.ahead && !ahead_fits(V)) return;
  for (;;)
  {
    int q = threadIdx.x == 0 ? atomicAdd(V.nlarge + 4, 1) : 0;
    q = __shfl_sync(0xffffffffu, q, 0);
    if (q >= V.nlarge[3]) return;
    const int tl = V.longq[q];
    if (V.ahead && ahead_later(V, tl, V.por2[tl])) continue;
    pair_terms_block_sp(V, H, threadIdx.x, tl, 0);
  }
}

__global__ void k_fpair_some_sp(FView V, int m, const int *idx, const double *val)
{
  __shared__ PairShF H;
  const int j = blockIdx.x;
  if (j < m) pair_terms_block_sp(V, H, threadIdx.x, idx[j], val + j);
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

// k_fscat in single precision (ngpusphprec=1): the scatter terms of a particle in one sum, added to what it gathered
__global__ void __launch_bounds__(FTHR, SPH_FMINB) k_fscat_sp(FView V)
{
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
  KSum b[6];
  for (int a = 0; a < 6; a++) b[a].s = b[a].c = 0.0f;
  const float4 qh = V.pf[2 * q], ql = V.pf[2 * q + 1];
  for (int s = lo; s < hi; s += SB)
  {
    int t[SB], e[SB];
    float2 c[SB];
    float4 ph[SB], pl[SB];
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
      const int p = (V.contig ? V.p0 + t[u] : V.tp[t[u]]) - 1;
      c[u] = V.cs[e[u]];
      ph[u] = V.pf[2 * p];
      pl[u] = V.pf[2 * p + 1];
    }
#pragma unroll
    for (int u = 0; u < SB; u++)
    {
      if (s + u >= hi) break;
      const float dx = (ph[u].x - qh.x) + (pl[u].x - ql.x), dy = (ph[u].y - qh.y) + (pl[u].y - ql.y), dz = (ph[u].z - qh.z) + (pl[u].z - ql.z);
      const float a = ph[u].w * c[u].x, g = ph[u].w * c[u].y;
      kadd(b[0], a * dx); kadd(b[1], a * dy); kadd(b[2], a * dz);
      kadd(b[3], g * dx); kadd(b[4], g * dy); kadd(b[5], g * dz);
    }
  }
  for (int a = 0; a < 6; a++) V.acc[a * n + q] += kval(b[a]);
}

// ---------------------------------------------------------------------------------------------------- both terms of every pair made by each particle
// The forces in single precision with one device and without block steps (FView::both).  In single precision the terms of a pair cost less than the way that the reaction on the other particle took:
// written for every entry of the lists, sorted by the particle, read again and added.  So each particle makes for itself also the term that the other one has in the pair (its pressure and its
// viscosity, at its smoothing length), and nothing is written for the entries.  It takes two loops over the neighbours: the first makes div v and curl v, from which the factor of Balsara comes, the
// second the forces.
// The loops go by the records that k_solve_sg left (Rec): a warp reads once the particles that up to 8 targets have among their neighbours, and its threads are divided among the targets.  The first
// loop is made by k_solve_sg itself when the velocities are there; k_rown makes it otherwise, with the same operations in the same order.
// What is left to send are the pairs that only one of the two has in its list (at a distance between 2h of the one and 2h of the other: 2 to 12 in a hundred).  The particle that has it adds the
// reaction to sums in fixed point, which do not depend on the order in which the terms arrive: one of multiples of 2^-24 for the terms from 1/2 on, one of multiples of 2^-52 for those below it.  So
// a term is added once, those between 4e-9 and 3e10 (an acceleration in the units of the code) do not lose a bit, and a smaller one loses less than 3e-16.  Who has the pair is told by the distance;
// within the rounding of the edge the list of the other particle is read (in_list_r): the term
// that is lost or made twice otherwise is the one with the larger of the two smoothing lengths, which is not small there.
constexpr int NBS = 5;         // the sums of the second loop: 0-2 the acceleration (all of it: the other sums, of the gravity correction and the viscosity, are zeros), 3 and 4 du/dt of the pressure and of the viscosity
constexpr double BHI = 16777216.0, BLO = 4503599627370496.0;

// an entry of a list: a place of the curve, from 1, or minus the number of a particle, from 1 (the lists that the CPU made)
__device__ __forceinline__ int entry_r(const FView &V, int e) { return e > 0 ? e - 1 : V.inv[-e - 1]; }

// is the particle at the place o in the list of the one at the place j?
__device__ __forceinline__ bool in_list_r(const FView &V, int j, int o)
{
  const int fo = V.sout[j].first + j / V.sch * V.sch * V.lcap, nn = V.sout[j].nn;
  for (int k = 0; k < nn; k++) if (entry_r(V, V.list[fo + k]) == o) return true;
  return false;
}

// record number q of all the chunks (what=1), or number q of those whose first loop has not been made (what=3); -1: there are no more
__device__ __forceinline__ int rec_number(const FView &V, int q, int what)
{
  for (int c = 0; c < V.nch; c++)
  {
    const int m = V.sgc[4 * c + what], r = c * V.sch * SG_RECS;
    if (q < m) return r + (what == 3 ? V.recq[r + q] : q);
    q -= m;
  }
  return -1;
}

// record number q of all the chunks from the last one.  Those of k_many and k_huge, with the longest lists, come behind the others in their chunk: a kernel that begins with them does not have to wait
// for them at its end
__device__ __forceinline__ int rec_back(const FView &V, int q)
{
  for (int c = V.nch - 1; c >= 0; c--)
  {
    const int m = V.sgc[4 * c + 1];
    if (q < m) return c * V.sch * SG_RECS + m - 1 - q;
    q -= m;
  }
  return -1;
}

// the velocities in the order of the curve, with the mass, as k_gather_v makes them
__global__ void k_rvel(FView V)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= V.n) return;
  const D4 v = V.vel[V.sout[o].idx];
  V.v4[o] = make_float4((float)v.x, (float)v.y, (float)v.z, V.flo[o].w);
}

// the records of the particles that the CPU solved (each alone, with its list)
__global__ void k_rpatch(FView V, int np, const int *pidx)
{
  const int j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= np) return;
  const int o = pidx[j], c = o / V.sch;
  const float4 f = V.frec[o];
  Rec q;
  q.cx = f.x; q.cy = f.y; q.cz = f.z; q.tl = o - c * V.sch; q.nt = 1; q.mask = 1; q.nu = 0; q.uo = 0;
  V.recs[c * V.sch * SG_RECS + atomicAdd(V.sgc + 4 * c + 1, 1)] = q;
}

// the sums of a record of k_huge, whose 256 threads are here the 32 of a warp, eight times over: the same terms in the same order
template <bool AN>
__device__ __forceinline__ void own_huge(const FView &V, const Rec &R, const float4 &t, const float4 &vt, float xu, int fo, int nn, float *W, float &wm)
{
  double w[4] = {0.0, 0.0, 0.0, 0.0};
  for (int g = threadIdx.x; g < HTHR; g += 32)
  {
    float H[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    for (int k = g; k < nn; k += HTHR)
    {
      const int p = entry_r(V, V.list[fo + k]);
      own_pair<AN>(V.cub, V.P.nav3, t, vt, xu, from_centre(V.frec[p], V.flo[p], p, R.cx, R.cy, R.cz), V.v4[p], H, wm);
    }
    for (int a = 0; a < 4; a++) w[a] = w[a] + many_sum(dbl_of(H[a]));
  }
  for (int a = 0; a < 4; a++) W[a] = (float)w[a];
}

// the first loop: all=1 every record, 0 those that wait for it
struct RoSh { float4 un[SG_UN], uv[SG_UN]; };
template <bool AN>
__global__ void k_rown(FView V, int all)
{
  __shared__ RoSh S;
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x;
  for (;;)
  {
    int q = lane == 0 ? atomicAdd(V.nlarge + 4, 1) : 0;
    q = rec_number(V, __shfl_sync(full, q, 0), all ? 1 : 3);
    if (q < 0) return;
    const Rec R = V.recs[q];
    const int nt = R.nt, tb = 31 - __clz(nt), me = lane & (nt - 1), j0 = lane >> tb, npl = 32 >> tb, cb = q / (V.sch * SG_RECS) * V.sch, o = cb + R.tl + me;
    const bool alone = nt == 1, mine = (R.mask >> me & 1) != 0;
    if (!alone)
    {
      for (int k = lane; k < R.nu; k += 32)
      {
        const int p = V.ulist[(size_t)cb * V.ucap + R.uo + k];
        S.un[k] = from_centre(V.frec[p], V.flo[p], p, R.cx, R.cy, R.cz);
        S.uv[k] = V.v4[p];
      }
      __syncthreads();
    }
    if (mine)
    {
      const SphOut s = V.sout[o];
      const float4 t = from_centre(V.frec[o], V.flo[o], o, R.cx, R.cy, R.cz), vt = V.v4[o];
      const float xu = (AN ? 0.5f : 0.5f * NCUB) / flt_rn(s.hp);
      const int fo = cb * V.lcap + s.first;
      float W[4] = {0.0f, 0.0f, 0.0f, 0.0f}, wm = 0.0f;
      const bool huge = alone && R.uo < 0;
      if (huge) own_huge<AN>(V, R, t, vt, xu, fo, s.nn, W, wm);
      else for (int k = j0; k < s.nn; k += npl)
      {
        if (alone)
        {
          const int p = entry_r(V, V.list[fo + k]);
          own_pair<AN>(V.cub, V.P.nav3, t, vt, xu, from_centre(V.frec[p], V.flo[p], p, R.cx, R.cy, R.cz), V.v4[p], W, wm);
        }
        else
        {
          const int c = V.uidx[fo + k];
          own_pair<AN>(V.cub, V.P.nav3, t, vt, xu, S.un[c], S.uv[c], W, wm);
        }
      }
      // (the threads of a target: those of the others are not in the shuffles of these)
      const unsigned gm = alone ? full : (nt == 8 ? 0x01010101u : nt == 4 ? 0x11111111u : 0x55555555u) << me;
      for (int p = nt; p < 32; p <<= 1)
      {
        if (!huge) for (int a = 0; a < 4; a++) W[a] += __shfl_xor_sync(gm, W[a], p);
        wm = fminf(wm, __shfl_xor_sync(gm, wm, p));
      }
      if (j0 == 0) V.own[o] = own_end<AN>(W, wm);
    }
    __syncthreads();
  }
}

struct EosPar { double g, munit, runit, runit3, qconst, boltz, arad, punit, cq, cr, ct; };      // (the last three: eos_quick_const in getTemperature.f)
// The equation of state with ngpusphprec>0 (see EosState): root_quick and eos_quick of getTemperature.f, operation by operation, so the bits are the CPU's and nothing is left to it.  Most devices make double precision many times
// more slowly than single: Newton's method is in single precision, and only the numerator of its last step is not
__device__ __forceinline__ double root_quick(double q, double s)
{
  const float fq = (float)q, fs = (float)s;
  if (fs > 1.0e-30f && fs < 1.0e37f && fq >= 0.0f && fq < 1.0e37f)
  {
    float x = sqrtf(sqrtf(fs));
    if (fq > 0.0f) x = fminf(x, fs / fq);
    for (int k = 0; k < 8; k++)
    {
      const float x2 = x * x, x3 = x2 * x, x4 = x2 * x2;
      const float d = ((x4 + fq * x) - fs) / (4.0f * x3 + fq);
      x = x - d;
      if (fabsf(d) <= 1.0e-5f * x) break;
    }
    const double t = (double)x, t2 = t * t, t4 = t2 * t2, dx = (t4 + q * t) - s;
    const float x3 = (x * x) * x;
    return t - (double)((float)dx / (4.0f * x3 + fq));
  }
  double t = sqrt(sqrt(s));
  if (q > 0.0) t = fmin(t, s / q);
  for (int k = 0; k < 50; k++)
  {
    const double t2 = t * t, dx = (t2 * t2 + q * t - s) / (4.0 * (t2 * t) + q);
    t = t - dx;
    if (fabs(dx) <= 1.0e-15 * t) break;
  }
  return t;
}
__device__ __forceinline__ void eos_quick(const EosPar &e, double rho, double u, double rmu, double &p, double &t)
{
  const double q = (e.cq * rho) * rmu, s = (e.cr * u) * rho;
  p = t = 0.0;
  if (__double_as_longlong(s) <= 0) return;      // (s <= 0: the comparison of the integers)
  t = root_quick(q, s);
  p = (u * (1.0 / 3.0) + e.ct * (t * rmu)) / rho;
}

// (nfew>0) the box of the 32 particles of a warp: the corners, the largest smoothing length, the corners of the box of their velocities
__device__ __forceinline__ void few_box(float x, float y, float z, float h, float u, float v, float w, float4 *o, float x1, float y1, float z1, float u1, float v1, float w1)
{
  const unsigned full = 0xffffffffu;
#pragma unroll
  for (int s = 16; s > 0; s >>= 1)
  {
    x = fminf(x, __shfl_xor_sync(full, x, s)); y = fminf(y, __shfl_xor_sync(full, y, s)); z = fminf(z, __shfl_xor_sync(full, z, s));
    x1 = fmaxf(x1, __shfl_xor_sync(full, x1, s)); y1 = fmaxf(y1, __shfl_xor_sync(full, y1, s)); z1 = fmaxf(z1, __shfl_xor_sync(full, z1, s));
    h = fmaxf(h, __shfl_xor_sync(full, h, s));
    u = fminf(u, __shfl_xor_sync(full, u, s)); v = fminf(v, __shfl_xor_sync(full, v, s)); w = fminf(w, __shfl_xor_sync(full, w, s));
    u1 = fmaxf(u1, __shfl_xor_sync(full, u1, s)); v1 = fmaxf(v1, __shfl_xor_sync(full, v1, s)); w1 = fmaxf(w1, __shfl_xor_sync(full, w1, s));
  }
  if ((threadIdx.x & 31) != 0) return;
  o[0] = make_float4(x, y, z, h); o[1] = make_float4(x1, y1, z1, 0.0f); o[2] = make_float4(u, v, w, 0.0f); o[3] = make_float4(u1, v1, w1, 0.0f);
}
__device__ __forceinline__ void few_box(float x, float y, float z, float h, float u, float v, float w, float4 *o) { few_box(x, y, z, h, u, v, w, o, x, y, z, u, v, w); }

// what k_rpack needs to make the pressures too (on=0: they are there)
struct RpEos { int on; EosPar e; const double *u, *rmu; double *por2, *temp; };

// What the second loop reads of a particle, 16 floats at pq + 4 * (its place on the curve): x y z from the corner of the box and the mass (0 if it is not gas); what the rounding of x y z left, and
// NCUB/2h; the velocity and p/(rho^2 h^5); the factors of dg/dh in the pressure and in the gravity correction, those of the first and of the second power of the viscosity.  And its results that do not
// need the second loop, the place of each particle, which the tree of the gravity reads if the CPUs made it (k_tree_fill), the zeros of the sums in fixed point and, if E.on, the pressures
__global__ void k_rpack(FView V, RpEos E)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= V.n && !(V.wb && (o & ~31) < V.n)) return;
  float bl[7] = {1e30f, 1e30f, 1e30f, 0.0f, 1e30f, 1e30f, 1e30f}, bh[6] = {-1e30f, -1e30f, -1e30f, -1e30f, -1e30f, -1e30f};
  if (o < V.n)
  {
  longlong2 *fix = (longlong2 *)V.fix + 3 * (size_t)o;
#pragma unroll
  for (int q = 0; q < 3; q++) fix[q] = make_longlong2(0, 0);
  const SphOut s = V.sout[o];
  const float4 f = V.frec[o], g = V.flo[o], v = V.v4[o], w = V.own[o];
  const int i = s.idx;
  const bool gas = (__float_as_uint(f.w) & 1u) != 0u;
  double p2;
  if (E.on)
  {
    double t = 0.0;
    p2 = 0.0;
    // (a particle that the CPU has to solve has no density: the forces are made again then)
    if (gas && !s.flag) eos_quick(E.e, s.rho, E.u[i], E.rmu[i], p2, t);
    E.por2[i] = p2;
    E.temp[i] = t;
  }
  else p2 = V.por2[i];
  const float h = flt_rn(s.hp), por2 = flt_rn(p2), rho = flt_rn(s.rho), ht = V.samet ? h : flt_rn(s.hp - V.P.hfloor), hs = V.P.nav3 ? 1.0f : h;
  const float om0 = flt_rn(s.om0), ih = 1.0f / h, ih5 = ((ih * ih) * (ih * ih)) * ih, qd = fabsf(om0 * ht) < (float)OM0_LEAST ? 0.0f : 1.0f / (om0 * (ht * ht)), ir = rho > 0.0f ? ih5 / rho : 0.0f;
  const float curl = w.x * ir, dvv = w.y * ir, umin = gas ? hs * w.z : 0.0f;
  float f1 = 0.0f, f2 = 0.0f;
  if (umin < 0.0f)
  {
    const float ci = sqrtf(((float)V.P.gam * por2) * rho);
    const float fc = fabsf(dvv) / ((fabsf(dvv) + curl) + (0.00001f * ci) * ih) / ci;
    f1 = (0.5f * por2) * ((float)V.P.alpha1 * fc);
    f2 = (0.5f * por2) * ((float)V.P.beta1 * (fc * fc));
    if (fabsf(umin * fc) > 1.0e8f) atomicAdd(V.nlarge, 1);
  }
  V.pq[4 * o] = make_float4(f.x, f.y, f.z, gas ? g.w : 0.0f);
  // (with the formulas: the factor of dw/dr/r, and that of dg/du/u, -4 h/r, but for the 1/r)
  const float cd = V.an ? (float)C4D : 1.0f, cg = V.an ? -4.0f * h : 1.0f;
  V.pq[4 * o + 1] = make_float4(g.x, g.y, g.z, (V.an ? 0.5f : 0.5f * NCUB) * ih);
  V.pq[4 * o + 2] = make_float4(v.x, v.y, v.z, gas ? cd * (por2 * ih5) : 0.0f);
  V.pq[4 * o + 3] = make_float4(gas ? cg * ((flt_rn(s.omega) * qd) * por2) : 0.0f, gas && V.P.ngr ? cg * ((0.5f * flt_rn(s.psi)) * qd) : 0.0f, cd * ((f1 * hs) * ih5), cd * ((f2 * (hs * hs)) * ih5));
  FOut r;
  const float uv = gas ? (por2 + (f1 * umin + f2 * (umin * umin))) * rho : 0.0f;
  r.udot = 0.0;
  r.uij = uv > 0.0f ? dbl_of(uv * steep2f(V.P, h, flt_rn(s.omega), rho)) : 0.0;
  r.divv = dbl_of(dvv); r.p = i; r.pad = 0;
  V.out[i] = r;
  V.inv[i] = o;
  bl[0] = bh[0] = f.x; bl[1] = bh[1] = f.y; bl[2] = bh[2] = f.z; bl[3] = h; bl[4] = bh[3] = v.x; bl[5] = bh[4] = v.y; bl[6] = bh[5] = v.z;
  }
  if (V.wb) few_box(bl[0], bl[1], bl[2], bl[3], bl[4], bl[5], bl[6], V.wb + 4 * (o >> 5), bh[0], bh[1], bh[2], bh[3], bh[4], bh[5]);
}

// The coefficients of a particle in a pair at the distance r, with its xu, xt, p5 and c: those of the mass of the other particle (pm of the pressure, vm of the viscosity) and those without it (pg, vg)
// (AN: ir is 1/r, and the constants of the formulas are in the factors: see k_rpack)
template <bool AN>
__device__ __forceinline__ void coef_r(const FView &V, float r, float ir, float w, float xu, float p5, const float4 &c, float &pm, float &pg, float &vm, float &vg)
{
  if (AN)
  {
    const float q = r * xu, p = fmaxf(1.0f - q, 0.0f), p2 = p * p, cw = ((p2 * p2) * p) * fmaf(5.0f, q, 1.0f);
    float s, t;
    g1_st<float>(q, s, t);
    const float dg = g1_d<float>(s, t) * ir;
    pm = p5 * cw; pg = c.x * dg;
    vm = cw * (fmaf(c.w, w, c.z) * w); vg = c.y * dg;
    return;
  }
  const float x = fminf(r * xu, NCUB - 0.00002f);
  const int it = (int)x;
  const float q = x - (float)it, cw = cubic_f(V.cub[2 * it], q);
  float dg;
  if (V.samet) dg = cubic_f(V.cub[2 * it + 1], q);
  else
  {
    // (the number density has the smoothing length without hfloor)
    const float y = r * ((0.5f * NCUB) / ((0.5f * NCUB) / xu - (float)V.P.hfloor));
    const int iy = min((int)y, NCUB - 1);
    dg = y < (float)NCUB ? cubic_f(V.cub[2 * iy + 1], y - (float)iy) : 0.0f;
  }
  pm = p5 * cw; pg = c.x * dg;
  vm = cw * (fmaf(c.w, w, c.z) * w); vg = c.y * dg;
}

// Adds v to the sums in fixed point of a component.  By operations between integers: the conversions of the device go through its few units in double precision, and these terms are few but scattered,
// so that most of the threads of a warp would wait for one of them
__device__ __forceinline__ void give1_r(const FView &V, long long *f, float v)
{
  const unsigned b = __float_as_uint(v);
  const int e = (int)(b >> 23 & 255u), big = e >= 126 ? 1 : 0, k = e - (big ? 126 : 98);      // (|v| = m 2^(e-150))
  if (e >= 162) { V.nlarge[5] = 1; return; }                                                  // (2^35 or more, or not a number)
  if (k <= -24) return;                                                                       // (less than 2^-52)
  const unsigned m = (b & 0x7fffffu) | 0x800000u;
  const unsigned long long q = k >= 0 ? (unsigned long long)m << k : (unsigned long long)(m >> -k), g = (b >> 31) != 0u ? ~0ULL : 0ULL;
  atomicAdd((unsigned long long *)f + (1 - big), (q ^ g) - g);
}

// How strongly the pressure of a particle (its own term) holds another one at the distance r in its place along the line of the two: -d(r f)/dr of the pressure part of coef_r, for the mass 1 of the
// particle and the inverse im of that of the other.  A light particle among heavier ones, whose smoothing lengths change as it comes and goes, is held by the ratio of the masses more than they are
constexpr float STLEAST = 0.05f;
template <bool AN>
__device__ __forceinline__ float curv_r(const FView &V, float r, float xu, float p5, const float4 &c, float im)
{
  float a, b;
  if (AN)
  {
    const float q = r * xu, p = fmaxf(1.0f - q, 0.0f), p2 = p * p;
    float s, t;
    g1_st<float>(q, s, t);
    const float v = fmaxf(2.0f - s, 0.0f), s2 = s * s, t2 = t * t;
    a = (p2 * p2) * fmaf(fmaf(-35.0f, q, 4.0f), q, 1.0f);
    b = (8.0f * xu) * ((v * v) * (3.0f * s2 - 12.0f * t2) - (2.0f * v) * (s2 * s - 4.0f * (t2 * t)));
  }
  else
  {
    const float x = fminf(r * xu, NCUB - 0.00002f);
    const int it = (int)x;
    const float q = x - (float)it;
    const float4 w = V.cub[2 * it], g = V.cub[2 * it + 1];
    a = cubic_f(w, q) + x * fmaf(fmaf(3.0f * w.w, q, 2.0f * w.z), q, w.y);
    b = cubic_f(g, q) + x * fmaf(fmaf(3.0f * g.w, q, 2.0f * g.z), q, g.y);
  }
  return fmaf(p5, a, -((c.x + c.y) * im) * b);
}

struct RsSh { float4 a[SG_UN], v[SG_UN], c[SG_UN]; float h[SG_UN]; };      // of the particles of a union: x y z from the centre and the mass; the velocity and p/(rho^2 h^5); the factors; NCUB/2h
struct RsT { float4 a, v, c; float xu, im; int o, fo; size_t ub; bool alone; };      // the target: the same, its NCUB/2h, the inverse of its mass, its place, where its list and the union are

// The second loop: the terms of the pair of the target with entry k of its list, added to T, and the reaction, if that particle has not the target in its own list.  Who has the pair is told by the
// distance.  Within the rounding of the edge the list has to be read: those pairs are left to a loop of their own (EDGE), so that the one that makes all the others has nothing in it that is not
// needed (a search of the list there, even one that is hardly ever made, took as long as the rest); returns true if the pair was left
// (ST: stf and stu are made too)
template <bool EDGE, bool AN, bool ST>
__device__ __forceinline__ bool rsum_pair(const FView &V, const RsSh &S, const Rec &R, const RsT &A, int k, KSum *T, float &sq)
{
  float4 aj, vj, cj;
  float xj;
  int e;
  if (A.alone)
  {
    e = entry_r(V, V.list[A.fo + k]);
    const float4 f = V.pq[4 * e], g = V.pq[4 * e + 1];
    aj = make_float4((f.x - R.cx) + g.x, (f.y - R.cy) + g.y, (f.z - R.cz) + g.z, f.w);
    vj = V.pq[4 * e + 2]; cj = V.pq[4 * e + 3]; xj = g.w;
  }
  else
  {
    e = V.uidx[A.fo + k];
    aj = S.a[e]; vj = S.v[e]; cj = S.c[e]; xj = S.h[e];
  }
  if (aj.w == 0.0f) return false;
  const float dx = A.a.x - aj.x, dy = A.a.y - aj.y, dz = A.a.z - aj.z;
  constexpr float YE = AN ? 1.0f : (float)NCUB;      // (r xu at the distance 2h)
  const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz)), ir = AN ? rsqrt_a(fmaxf(r2, 1.0e-30f)) : 0.0f, r = AN ? r2 * ir : sqrt_a(r2), y = r * xj;
  const bool edge = fabsf(y - YE) < 2.0e-5f * YE;
  if (edge != EDGE) return edge;
  const int j = A.alone ? e : V.ulist[A.ub + e];
  const bool both = EDGE ? in_list_r(V, j, A.o) : y < YE;
  const float ux = A.v.x - vj.x, uy = A.v.y - vj.y, uz = A.v.z - vj.z, dv = fmaf(dx, ux, fmaf(dy, uy, dz * uz));
  const float w = dv < 0.0f && r2 > 0.0f ? (AN ? dv * (V.P.nav3 ? ir : ir * ir) : dv * rcp_a(V.P.nav3 ? r : r2)) : 0.0f;
  float pm, pg, vm, vg;
  coef_r<AN>(V, r, ir, w, A.xu, A.v.w, A.c, pm, pg, vm, vg);
  const float fp = fmaf(-aj.w, pm, pg);
  kadd(T[3], -(fp * dv));
  T[4].s += (aj.w * vm) * dv;
  float fa = fp + fmaf(-aj.w, vm, vg);
  if (both)
  {
    coef_r<AN>(V, r, ir, w, xj, vj.w, cj, pm, pg, vm, vg);
    fa = fmaf(aj.w, fmaf(pg + vg, A.im, -(pm + vm)), fa);
    if (ST)
    {
      const float s = aj.w * curv_r<AN>(V, r, xj, vj.w, cj, A.im);
      sq = fmaf(s, s, sq);
    }
  }
  else
  {
    const float ga = A.a.w * fmaf(-(pg + vg), 1.0f / aj.w, pm + vm);
    long long *f = V.fix + 6 * (size_t)j;
    give1_r(V, f, ga * dx); give1_r(V, f + 2, ga * dy); give1_r(V, f + 4, ga * dz);
    if (ST)
    {
      const float s = fabsf(A.a.w * curv_r<AN>(V, r, A.xu, A.v.w, A.c, 1.0f / aj.w)) * V.stt;
      if (s > STLEAST) atomicAdd(V.stu + j, (unsigned long long)(fminf(s * s, 1.0e4f) * 4096.0f));
    }
  }
  kadd(T[0], fa * dx); kadd(T[1], fa * dy); kadd(T[2], fa * dz);
  return false;
}

template <bool AN, bool ST>
__global__ void k_rsum(FView V)
{
  __shared__ RsSh S;
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x;
  for (;;)
  {
    int q = lane == 0 ? atomicAdd(V.nlarge + 6, 1) : 0;
    q = rec_back(V, __shfl_sync(full, q, 0));
    if (q < 0) return;
    const Rec R = V.recs[q];
    const int nt = R.nt, tb = 31 - __clz(nt), me = lane & (nt - 1), j0 = lane >> tb, npl = 32 >> tb, cb = q / (V.sch * SG_RECS) * V.sch, o = cb + R.tl + me;
    const bool alone = nt == 1, mine = (R.mask >> me & 1) != 0;
    const size_t ub = (size_t)cb * V.ucap + R.uo;
    if (!alone)
    {
      for (int k = lane; k < R.nu; k += 64)
      {
        const int k1 = k + 32, p0 = V.ulist[ub + k], p1 = k1 < R.nu ? V.ulist[ub + k1] : p0;
        const float4 a0 = V.pq[4 * p0], b0 = V.pq[4 * p0 + 1], v0 = V.pq[4 * p0 + 2], c0 = V.pq[4 * p0 + 3];
        const float4 a1 = V.pq[4 * p1], b1 = V.pq[4 * p1 + 1], v1 = V.pq[4 * p1 + 2], c1 = V.pq[4 * p1 + 3];
        S.a[k] = make_float4((a0.x - R.cx) + b0.x, (a0.y - R.cy) + b0.y, (a0.z - R.cz) + b0.z, a0.w);
        S.v[k] = v0; S.c[k] = c0; S.h[k] = b0.w;
        if (k1 < SG_UN)
        {
          S.a[k1] = make_float4((a1.x - R.cx) + b1.x, (a1.y - R.cy) + b1.y, (a1.z - R.cz) + b1.z, a1.w);
          S.v[k1] = v1; S.c[k1] = c1; S.h[k1] = b1.w;
        }
      }
      __syncthreads();
    }
    KSum T[NBS];
#pragma unroll
    for (int u = 0; u < NBS; u++) T[u].s = T[u].c = 0.0f;
    float sq = 0.0f;
    const float4 a0 = V.pq[4 * o], b = V.pq[4 * o + 1], v = V.pq[4 * o + 2], c = V.pq[4 * o + 3];
    const SphOut s = V.sout[o];
    if (mine && a0.w != 0.0f)
    {
      const RsT A = {make_float4((a0.x - R.cx) + b.x, (a0.y - R.cy) + b.y, (a0.z - R.cz) + b.z, a0.w), v, c, b.w, 1.0f / a0.w, o, cb * V.lcap + s.first, ub, alone};
      bool left = false;
      for (int k = j0; k < s.nn; k += npl) if (rsum_pair<false, AN, ST>(V, S, R, A, k, T, sq)) left = true;
      if (left)
        for (int k = j0; k < s.nn; k += npl) rsum_pair<true, AN, ST>(V, S, R, A, k, T, sq);
    }
    // the sums of the threads of a target
    for (int p = nt; p < 32; p <<= 1)
    {
#pragma unroll
      for (int u = 0; u < NBS; u++)
      {
        const float x = __shfl_xor_sync(full, T[u].s, p), y = __shfl_xor_sync(full, T[u].c, p);
        // (the thread with the lower number has its sum first: both have the same result)
        KSum L = {lane & p ? x : T[u].s, lane & p ? y : T[u].c};
        const float z = lane & p ? T[u].s : x, w = lane & p ? T[u].c : y;
        kadd(L, z);
        L.c += w;
        T[u] = L;
      }
      if (ST) sq += __shfl_xor_sync(full, sq, p);
    }
    if (mine && j0 == 0)
    {
      // (k_rend makes them double)
      if (!V.P.nintvar2) { T[3].s = V.P.udotother ? 2.0f * T[4].s : 0.0f; T[3].c = 0.0f; }
      else if (!V.P.relaxnoheat) kadd(T[3], T[4].s);
      V.raw[2 * o] = make_float4(T[0].s, T[0].c, T[1].s, T[1].c);
      V.raw[2 * o + 1] = make_float4(T[2].s, T[2].c, T[3].s, T[3].c);
      if (ST) V.stf[o] = sq;
    }
    __syncthreads();
  }
}

// the results of k_rsum in double precision, with what the other particles gave
__device__ __forceinline__ double raw_d(float s, float c) { return dbl_of(s) - dbl_of(c); }
__global__ void k_rend(FView V)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= V.n) return;
  const size_t n = (size_t)V.n;
  const int i = V.sout[o].idx;
  const float4 a = V.raw[2 * o], b = V.raw[2 * o + 1];
  double r[3] = {raw_d(a.x, a.y), raw_d(a.z, a.w), raw_d(b.x, b.y)};
  const bool bad = V.nlarge[5] != 0;      // (a term out of the range of the sums in fixed point)
#pragma unroll
  for (int q = 0; q < 3; q++)
  {
    const longlong2 f = ((const longlong2 *)V.fix)[3 * (size_t)o + q];
    if (f.x != 0) r[q] += (double)f.x * (1.0 / BHI);
    if (f.y != 0) r[q] += (double)f.y * (1.0 / BLO);
    V.acc[q * n + i] = bad ? __longlong_as_double(0x7ff8000000000000LL) : r[q];
  }
  V.out[i].udot = raw_d(b.z, b.w);
}

// The lists of the last call with the places of the curve (View::lplace) made lists of the numbers of the particles, for the kernels of the entries
__global__ void k_plain(int n, int ch, int lcap, const SphOut *out, int *list)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= n) return;
  int *l = list + (size_t)(o / ch) * ch * lcap + out[o].first;
  for (int k = 0; k < out[o].nn; k++) l[k] = l[k] > 0 ? out[l[k] - 1].idx + 1 : -l[k];
}
void plain_lists(Dev &d, int ch, cudaStream_t st)
{
  if (!d.lplace) return;
  k_plain<<<nblocks(d.lplacen, 256), 256, 0, st>>>(d.lplacen, ch, g_lcap, d.out, d.list);
  CK(cudaGetLastError());
  d.lplace = false;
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
// lcap entries): the place of the work of a particle is its index minus the first of the rank
__global__ void k_ftpar_r(int sl, int nlow, int ch, int lcap, const SphOut *out, TPar *tpar)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= sl) return;
  const SphOut s = out[o];
  TPar q;
  q.hp = s.hp; q.rho = s.rho; q.om = s.omega; q.om0 = s.om0; q.psi = s.psi;
  q.p = s.idx; q.nn = s.nn; q.off = (o / ch) * ch * lcap + s.first; q.valid = 1;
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
  float4 *cub = 0, *pf = 0;    // (ngpusphprec=1) the tables; the particles: 2 * ncap for pf and ncap for vf of FView, or 4 * ncap for pq
  long long *fix = 0;          // (both_view) the sums in fixed point: 12 numbers for each particle
  size_t fixcap = 0;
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
  const double *gz[2] = {0, 0};      // the buffers of the sums (acc, acc2) whose second half holds zeros, for so many particles (see acc_zero)
  int gzn[2] = {0, 0};
  int nfreed = 0;                    // how often entries_free gave the arrays of the entries back
};
std::vector<FDev> g_fdev;
// are the last three sums of acc zeros, for n particles? (see acc_zero)
bool acc_iszero(const FDev &f, int n) { return (f.gz[0] == f.acc && f.gzn[0] == n) || (f.gz[1] == f.acc && f.gzn[1] == n); }

void ffree(FDev &f)
{
  double **dd[] = {&f.x, &f.y, &f.z, &f.vx, &f.vy, &f.vz, &f.am, &f.u, &f.hp, &f.rho, &f.por2, &f.om, &f.om0, &f.psi, &f.acc, &f.acc2};
  for (size_t k = 0; k < sizeof dd / sizeof dd[0]; k++) dfree(*dd[k]);
  dfree(f.tpar); dfree(f.inv); if (f.hE) { cudaFreeHost(f.hE); f.hE = 0; }
  dfree(f.fix); f.fixcap = 0;
  dfree(f.pf); dfree(f.pos); dfree(f.vel); dfree(f.nn); dfree(f.first); dfree(f.act); dfree(f.tp); dfree(f.tiw); dfree(f.eoff); dfree(f.cnt); dfree(f.out);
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
#pragma omp parallel for schedule(static) if (tasks.size() > 1)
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
  double *dmu = 0, *drmu = 0;           // the copy of the device, and what it was made from; one over it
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

// quick (ngpusphprec>0): the above
// later (see FAhead): the particles that the CPU solves have no density yet, and those of the list get PORLATER instead of the first guess, so that the pair kernel leaves both
__global__ void k_eos(int nown, const SphOut *out, const double *u, const double *mu, const double *rmu, EosPar e, double *por2, double *temp, int *list, int later, int quick)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nown) return;
  const int i = out[o].idx;
  if (later && out[o].flag) { por2[i] = __longlong_as_double(PORLATER); temp[i] = 0.0; return; }
  bool few = false;
  const double rho = out[o].rho, ui = u[i];
  if (ui == 0.0) { por2[i] = 0.0; temp[i] = 0.0; return; }
  if (quick) { eos_quick(e, rho, ui, rmu[i], por2[i], temp[i]); return; }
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
  dfree(g_eos.dmu); dfree(g_eos.drmu); dfree(g_eos.dlist); dfree(g_eos.dval); dfree(g_eos.dtemp);
  if (g_eos.hback) { cudaFreeHost(g_eos.hback); g_eos.hback = 0; }
  if (g_eos.hlist) { cudaFreeHost(g_eos.hlist); g_eos.hlist = 0; }
  if (g_eos.hval) { cudaFreeHost(g_eos.hval); g_eos.hval = 0; }
  g_eos.hmu.clear();
  g_eos.cap = 0;
  const size_t cap = (size_t)n + n / 8 + 1024;
  dmalloc(g_eos.dmu, cap); dmalloc(g_eos.drmu, cap); dmalloc(g_eos.dlist, cap + EOSHEAD); dmalloc(g_eos.dval, cap); dmalloc(g_eos.dtemp, cap);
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

// the mean molecular weights on the device: sent when they are not the ones it has (they change when particles are removed, or in a relaxation with tresplintmuoff).  They are compared once for each
// stay of the particles on the device (Keep), and at every step with SPHGPU_KEEPCHECK, which stops the run if they have changed in the meantime
bool eos_mu_same(int n)
{
  static const bool check = getenv("SPHGPU_KEEPCHECK") != NULL;
  static long stay = -1;
  if (g_eos.hmu.size() != (size_t)n) return false;
  const bool still = stayed(&stay);
  if (still && !check) return true;
  int bad = 0;
#pragma omp parallel for schedule(static) reduction(+ : bad)
  for (int b = 0; b < n; b += 4096)
    if (memcmp(&g_eos.hmu[b], g_eos.mu + b, (size_t)std::min(4096, n - b) * 8) != 0) bad++;
  if (still && bad)
  {
    fprintf(stderr, "StarSmasher (SPHGPU_KEEPCHECK): the molecular weights have changed while the particles were on the device\n");
    fflush(stderr);
    exit(EXIT_FAILURE);
  }
  if (bad) stay = -1;
  return bad == 0;
}
void eos_mu(Dev &d, int n)
{
  if (eos_mu_same(n)) return;
  cudaStreamSynchronize(d.st);
  g_eos.hmu.assign(g_eos.mu, g_eos.mu + n);
  copy_in(g_eos.dmu, g_eos.hmu.data(), (size_t)n * 8);
  std::vector<double> r(n);
#pragma omp parallel for schedule(static)
  for (int i = 0; i < n; i++) r[i] = 1.0 / g_eos.hmu[i];
  copy_in(g_eos.drmu, r.data(), (size_t)n * 8);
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
        if (tot > 0) CK(cudaMemcpyAsync(list + g_ls.base[k][c], d.list + (size_t)c * g_ls.ch * g_lcap, (size_t)tot * 4, cudaMemcpyDeviceToHost, d.st2));
      }
    }
    for (int k = 0; k < ndev; k++)
    {
      CK(cudaSetDevice(g_dev[k].id));
      CK(cudaStreamSynchronize(g_dev[k].st2));
    }
    CK(cudaSetDevice(g_dev[0].id));
    if (g_dev[0].lplace)
    {
      // (they hold places of the curve: see View::lplace.  Between them there can be room that was taken and not used, with anything in it)
      const SphOut *o = g_dev[0].hout;
      const int m = g_dev[0].lplacen;
#pragma omp parallel for schedule(static)
      for (int k = 0; k < m; k++)
      {
        if (o[k].flag || o[k].wn == PATCHED) continue;      // (the CPU solved it: its list is there)
        int *l = list + g_ls.base[0][k / g_ls.ch] + o[k].first;
        for (int e = 0; e < o[k].nn; e++) l[e] = o[l[e] - 1].idx + 1;
      }
    }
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
  // ntie>0 (tie.f90, see TieArg): the most particles that are looked at (0: off), and what a light one is; tcb: Fortran, the step that the device goes on with and how many are tied (gi_tie_cb)
  int tie = 0;
  double tielight = 0.0;
  void (*tcb)(double *, int *) = 0;
  // nfew>0: about how many particles make short steps (0: off), the longest step of the others over the shortest limit, the short steps over the shortest limit of now; fewold: there were some in the
  // interval that ends; fcb: Fortran, may the device go on with that long step (gi_few_cb)?
  int few = 0, fewold = 0;
  double fratio = 8.0, fcour = 0.5;
  void (*fcb)(double *, int *, int *) = 0;
  // file: a snapshot may be due at the end of this step (gpu_sph_int_file_; 1: a light one, 2: a whole one): the time of its positions, and the one from which the snapshot is due
  int file = 0;
  double ft = 0.0, ftw = 0.0;
};
constexpr int NCAND = 64;      // the most candidates for dt that are sent to the CPU
constexpr int NLIM = 5;        // the numbers whose minima they are: the step of a particle and its four limits
enum { ENK = 8, ENB = 64 };     // the blocks of the kernels that end a step (k_enout, k_end): their threads, and the particles that each of these takes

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
  float *dfm = 0;                      // the minima of the blocks of k_end
  bool one = false;                    // the end of this step is made by k_end and k_end_last
  int heat = 0;                        // nheatbal=1: du/dt pays for the work of the pairs with the velocity in the middle of the change (k_int_step); 2: see gpu_sph_int_heat_
  bool balon = false;                  // ngravbal=1: no net force and no net torque from the gravity (k_gbal); its sums by blocks, the correction, and the places of the particles in the tree of the CPU
  float *bpart = 0, *bfield = 0;
  int *binv = 0, *bdone = 0;
  size_t bcap = 0, bicap = 0;
  cudaEvent_t evL = 0;                 // (they are there)
  double *ddt = 0;                     // on the device: the step it made of the candidates (also in hcand[12*NCAND])
  bool dtdev = true;                   // not SPHGPU_NODTDEV: the device goes on with it before the CPU has seen the candidates
  bool dt_trust = false;               // the last step made so was the CPU's: the next call may be queued without waiting
  bool launched = false;               // the call is queued with the step of the device, which the CPU has not checked yet
  bool moved = false;                  // the arrays of the device are not those of this step any more
  bool arm_used = false;               // the early part was made in this step (moved is of it)
  bool tieq = false;                   // ntie>0: the particles that go with their neighbours in this step are queued (tie_queue)
  int dtwrong = 0;                     // SPHGPU_DTWRONG=k, a test of the code: every k-th step made by the device is wrong by its last bit
  int refuse = 0;                      // SPHGPU_INTREFUSE=k, a test of the code: the device does not go on by itself in every k-th step, as when something that it needs is missing; k<0: it is found late, when the kernels of the end of the step have been queued
  long n_dtdev = 0, n_dtwrong = 0;
  unsigned long long *dmin = 0;
  int *dflag = 0, *hflag = 0, *hflagd = 0;   // the flags of the kernels of the candidates and their count (on the device); the candidates are written to host memory the device can reach (hcand, hflag; hcandd, hflagd: the device's addresses)
  cudaEvent_t evF = 0, evC = 0;        // the forces of this step are done / the candidates are on the host
  bool early_queued = false;           // gpu_sph_forces_ has queued work after the forces: it must not wait for the whole stream
  long n_early = 0, n_dtmis = 0, n_eref = 0;
  // ngravevery>1 (gravrate.f90): in the steps between two calculations of the gravity the CPU predicts it from the last two, and so does the device, from its own copy of them: gh[] (the acceleration
  // and the potential of each particle), each with the number of the calculation it holds (-1: none).  There are three of them, so that the last two are still there when a
  // calculation has been written that turns out not to be the final one.  gnev is the number of the last calculation (of this step's, if it makes one).  gline: there are two calculations (before
  // this step's), and ga1, ga2 are their weights at the time of the step in the line through them, for the prediction, or in a step that makes a calculation for the comparison with it; gw: how many
  // times the difference from the line is added to the acceleration of such a step.
  // ghok: the CPU has said that the calculation is final (gr_note, gr_give): it stays when a call made in advance is dropped.
  int gevery = 1, gnev = 0;
  bool gline = false;
  double ga1 = 1.0, ga2 = 0.0, gw = 0.0;
  float4 *gh[3] = {0, 0, 0};
  int ghid[3] = {-1, -1, -1};
  bool ghok[3] = {false, false, false};
  size_t ghcap = 0;
  int gslot(int id) const { return id < 0 ? -1 : ghid[0] == id ? 0 : ghid[1] == id ? 1 : ghid[2] == id ? 2 : -1; }
  // (the oldest gives way)
  int gfree() const { return ghid[0] <= ghid[1] && ghid[0] <= ghid[2] ? 0 : ghid[1] <= ghid[2] ? 1 : 2; }
  // the sums of that comparison (k_int_gerr), two for each block of GEB particles, written by the device to memory of the host
  double *ge = 0, *ged = 0;
  size_t gecap = 0;
  int gen = 0;                         // the blocks (0: no comparison was made)
  cudaEvent_t evE = 0;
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
  // ff: what a snapshot holds of the step that ends (k_int_file, ffnum arrays of ffcap), made if ffok, for a next step of the length ffdt (below 0: that of the step that the device goes on with)
  double *ff = 0;
  size_t ffcap = 0;
  int ffnum = 0;
  bool ffok = false, ffoff = false;    // ffoff: no memory
  double ffdt = 0.0;
  cudaEvent_t evM = 0, evMh = 0;       // they are made / on the CPU
  // The particles that the CPU has solved in this step, with their h and rho: the device has the guesses in the record of its results (dev_unperm3)
  struct Left { int i; double h, rho; };
  std::vector<Left> ffleft;
  long n_file = 0;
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
  g_it.refuse = getenv("SPHGPU_INTREFUSE") ? atoi(getenv("SPHGPU_INTREFUSE")) : 0;
}

// (a test, see IntState::refuse; when: 1 before anything is queued, -1 after it)
bool refused(int when)
{
  static long ncall = 0;
  return g_it.refuse * when > 0 && ++ncall % (g_it.refuse * when) == 0;
}

// a call made in advance that is not used: wait for everything it queued (its kernels write buffers that the next call writes too), put back the state of the Verlet lists and forget the
// state of the old velocities (the CPU's step is the one that goes on).  held: the calculation of the gravity of this step (IntState::gh) is right all the same, and stays
void ahead_drop();
void int_discard(bool held = false)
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
  if (!held) for (int k = 0; k < 3; k++) if (!g_it.ghok[k]) g_it.ghid[k] = -1;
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
  const float4 *g1, *g2;                             // ngravevery>1: the last two calculations before this step (by particle), and the line through them, ga1 * g1 + ga2 * g2; or 0
  float4 *gs;                                        // grav=1: where the gravity of this step is kept, or 0
  double *gd;                                        // the gravity and the potential by particle for the CPU (Direct), 4 arrays of gdn, or 0
  size_t gdn;
  double ga1, ga2, gw;                               // (gw, grav=1: how many times the difference from the line is added to the acceleration)
  int drag;                                          // nrelax=1: the drag of relax.f
  double ospin, tdrag;
  const double *udot, *am, *hp, *divv;
  double *ax, *ay, *az;                              // the accelerations as uvdots adds them up
  const double *x, *y, *z, *u, *vx, *vy, *vz, *vxo, *vyo, *vzo, *uo;
  double *fu, *o[11];                                // where the state of the next step goes: x y z vx vy vz u vxo vyo vzo uo (the same arrays, or those of Keep)
  double dth, dthnew, dt;
  const double *dtp;                                 // if not 0, where dt is on the device (dthnew is half of it)
  double *pa[6];                                     // nvpred=2 or 3: the accelerations of the last two predictors (0: nvpred=1)
  double *pw[3];                                     // where those of this one go
  int vp, vkept;
  double vdt2;
  D4 *pos, *vel;                                     // the particles of the next step packed as k_fpack does, or 0
  double *box;                                       // the smallest and the largest x y z of each block of 256 of them (6 numbers), or 0
  unsigned long long *hash;
  int heat;                                          // nheatbal=1; 2 while a relaxation takes the heat of the viscosity away
  const float *bal;                                  // ngravbal=1: the field that takes away the net force and the net torque of the gravity (see k_gbal_end), or 0
  // ntie>0 (TieArg), or 0: for each particle 0, or (below 0) the place in tr of one that goes with its neighbours, or (above) the place in rs of what it gets from such ones, in units of rscal
  const int *sl;
  const double *tr, *rscal;
  const long long *rs;
  const int *fs;                                     // (nfew>0) or 0: for each particle 0, or the place in fc (from 1) of what is added to its acceleration and to du/dt for this change of the velocity and of u (k_few_corr)
  int froom;                                         // the numbers of fs up to this one are of particles whose places at the end of the step the short steps make (k_few_end adds them to the box)
  const double *fc;
  double *wax, *way, *waz, *wud;                     // (SPHGPU_INTCHECK) where the accelerations and du/dt go that the corrector and the predictor were made with, as the CPU leaves them, or 0
};
enum { TIEW = 11, TIER = 4 };                        // the numbers of a tied particle in tr: its acceleration, the one that the next prediction uses; and see k_tie_sum.  Those of a neighbour in rs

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
// (relax.f, nrelax=1: each operation as it is written there)
__device__ __forceinline__ void int_drag(const IntK &K, double x, double y, double vx, double vy, double vz, double *a)
{
  a[0] = __dadd_rn(a[0], -__ddiv_rn(__dadd_rn(vx, __dmul_rn(K.ospin, y)), K.tdrag));
  a[1] = __dadd_rn(a[1], -__ddiv_rn(__dadd_rn(vy, -__dmul_rn(K.ospin, x)), K.tdrag));
  a[2] = __dadd_rn(a[2], -__ddiv_rn(vz, K.tdrag));
}
// ngravevery>1: the line through the last two calculations of the gravity at the time of this step, each operation as in gravrate.f90
__device__ __forceinline__ void int_line(const IntK &K, int i, double *g)
{
  const float4 a = K.g1[i], b = K.g2[i];
  const float p[4] = {a.x, a.y, a.z, a.w}, q[4] = {b.x, b.y, b.z, b.w};
#pragma unroll
  for (int k = 0; k < 4; k++) g[k] = __dadd_rn(__dmul_rn(K.ga1, dbl_of(p[k])), __dmul_rn(K.ga2, dbl_of(q[k])));
}
// what the predicted steps before this one have lost, given back (gr_w in gravrate.f90).  f: the gravity as it is kept
__device__ __forceinline__ void int_back(const IntK &K, int i, const float *f, double *g)
{
  double c[4];
  int_line(K, i, c);
#pragma unroll
  for (int k = 0; k < 3; k++) g[k] = __dadd_rn(g[k], __dmul_rn(K.gw, __dadd_rn(dbl_of(f[k]), -c[k])));
}
// the gravity of the particle i (grav=1: at the place o of the tree), kept if it is wanted for the predictions: g[0..2], and the potential in g[3]
__device__ __forceinline__ void int_grav(const IntK &K, int i, int o, double *g)
{
  if (K.grav == 2) int_line(K, i, g);      // (gr_predict)
  else
  {
    const double2 a = ((const double2 *)K.gout)[2 * (size_t)o], b = ((const double2 *)K.gout)[2 * (size_t)o + 1];
    g[0] = a.x; g[1] = a.y; g[2] = b.x; g[3] = b.y;
    if (K.gs)
    {
      // (gr_keep)
      const float f[4] = {flt_rn(g[0]), flt_rn(g[1]), flt_rn(g[2]), flt_rn(g[3])};
      K.gs[i] = make_float4(f[0], f[1], f[2], f[3]);
      if (K.gw != 0.0) int_back(K, i, f, g);
    }
  }
}
// ngravbal=1 (gravbal.f90, where the reasons are; the same operations in the same order, and the same bits): the correction c + w x r of the gravity of a particle
__device__ __forceinline__ void int_bal(const float *c, double x, double y, double z, double *g)
{
  const float fx = flt_rn(x), fy = flt_rn(y), fz = flt_rn(z);
  g[0] = __dadd_rn(g[0], dbl_of(c[0] + (c[4] * fz - c[5] * fy)));
  g[1] = __dadd_rn(g[1], dbl_of(c[1] + (c[5] * fx - c[3] * fz)));
  g[2] = __dadd_rn(g[2], dbl_of(c[2] + (c[3] * fy - c[4] * fx)));
}
// (Direct) the gravity as the CPU wants it
__device__ __forceinline__ void int_gd(const IntK &K, int i, const double *g)
{
#pragma unroll
  for (int k = 0; k < 4; k++) if (K.gd) K.gd[i + k * K.gdn] = g[k];
}
// the sums over the particles, by blocks: m, m r (3), m g (3), m (r x g) (3), m (xx yy zz xy yz zx).  A warp makes 32 sums side by side over 8 rows of particles; inv: the place of a particle in the tree.
// The block that ends last (ndone counts them, and is 0 again at the end) makes the correction out from the sums of all the blocks
enum { GBS = 16, GBR = 8, GBW = 4, GBV = 16 };
__device__ void gbal_end(int nb, const volatile float *part, float *out);
__global__ void k_gbal(IntK K, const int *inv, const double *am, float *part, int *ndone, float *out)
{
  __shared__ float S[GBW][GBS];
  const int w = threadIdx.x >> 5, l = threadIdx.x & 31, i0 = (blockIdx.x * GBW + w) * (32 * GBR) + l;
  float m[GBR], r[GBR][3], g[GBR][3], s[GBS];
#pragma unroll
  for (int j = 0; j < GBR; j++)
  {
    const int i = min(i0 + 32 * j, K.n - 1);      // (past the end: a particle without mass)
    double a[4];
    if (K.grav == 2) int_line(K, i, a);
    else
    {
      const double2 p = ((const double2 *)K.gout)[2 * (size_t)inv[i]];
      a[0] = p.x; a[1] = p.y; a[2] = K.gout[4 * (size_t)inv[i] + 2];
      if (K.gw != 0.0)
      {
        const float f[3] = {flt_rn(a[0]), flt_rn(a[1]), flt_rn(a[2])};
        int_back(K, i, f, a);
      }
    }
    m[j] = i0 + 32 * j < K.n ? flt_rn(am[i]) : 0.0f;
    r[j][0] = flt_rn(K.x[i]); r[j][1] = flt_rn(K.y[i]); r[j][2] = flt_rn(K.z[i]);
#pragma unroll
    for (int k = 0; k < 3; k++) g[j][k] = flt_rn(a[k]);
  }
#pragma unroll
  for (int q = 0; q < GBS; q++) s[q] = 0.0f;
#pragma unroll
  for (int j = 0; j < GBR; j++)
  {
    const float x = r[j][0], y = r[j][1], z = r[j][2], ax = g[j][0], ay = g[j][1], az = g[j][2], mx = m[j] * x, my = m[j] * y, mz = m[j] * z;
    s[0] += m[j]; s[1] += mx; s[2] += my; s[3] += mz;
    s[4] += m[j] * ax; s[5] += m[j] * ay; s[6] += m[j] * az;
    s[7] += my * az - mz * ay; s[8] += mz * ax - mx * az; s[9] += mx * ay - my * ax;
    s[10] += mx * x; s[11] += my * y; s[12] += mz * z; s[13] += mx * y; s[14] += my * z; s[15] += mz * x;
  }
#pragma unroll
  for (int o = 16; o > 0; o >>= 1)
#pragma unroll
    for (int q = 0; q < GBS; q++) s[q] += __shfl_down_sync(0xffffffffu, s[q], o);
  if (l == 0)
#pragma unroll
    for (int q = 0; q < GBS; q++) S[w][q] = s[q];
  __syncthreads();
  if (threadIdx.x < GBS)
  {
    const int q = threadIdx.x;
    float p = S[0][q];
    for (int v = 1; v < GBW; v++) p += S[v][q];
    part[(size_t)blockIdx.x * GBS + q] = p;
    __threadfence();
  }
  __syncthreads();
  __shared__ int last;
  if (threadIdx.x == 0)
  {
    last = atomicAdd(ndone, 1) == (int)gridDim.x - 1;
    if (last) *ndone = 0;
  }
  __syncthreads();
  if (last) gbal_end(gridDim.x, part, out);
}
// (all the threads of a block) from the sums of the nb blocks to the correction: c (3), w (3).  Those of a sixteenth of the blocks are added by one thread, two of them for each
__device__ void gbal_end(int nb, const volatile float *part, float *out)
{
  __shared__ double S[GBV][GBS];
  __shared__ float F[GBS];
  const int t = threadIdx.x, q = t % GBS;
  for (int v = t / GBS; v < GBV; v += 32 * GBW / GBS)
  {
    double a = 0.0;
    for (int b = (int)((long long)nb * v / GBV); b < (int)((long long)nb * (v + 1) / GBV); b++) a += dbl_of(part[(size_t)b * GBS + q]);
    S[v][q] = a;
  }
  __syncthreads();
  if (t < GBS)
  {
    double a = S[0][q];
    for (int u = 1; u < GBV; u++) a += S[u][q];
    F[q] = flt_rn(a);
  }
  __syncthreads();
  if (t) return;
  float c[3] = {0.0f, 0.0f, 0.0f}, w[3] = {0.0f, 0.0f, 0.0f};
  if (F[0] > 0.0f)
  {
    float rm = 1.0f / F[0], r[3], A[3], T[3];
    for (int k = 0; k < 3; k++) { r[k] = F[1 + k] * rm; A[k] = F[4 + k] * rm; }
    T[0] = F[7] - (r[1] * F[6] - r[2] * F[5]);
    T[1] = F[8] - (r[2] * F[4] - r[0] * F[6]);
    T[2] = F[9] - (r[0] * F[5] - r[1] * F[4]);
    const float xx = F[10] - F[1] * r[0], yy = F[11] - F[2] * r[1], zz = F[12] - F[3] * r[2], xy = F[13] - F[1] * r[1], yz = F[14] - F[2] * r[2], zx = F[15] - F[3] * r[0];
    const float I0 = yy + zz, I1 = zz + xx, I2 = xx + yy, J0 = -yz, J1 = -zx, J2 = -xy;
    const float C00 = I1 * I2 - J0 * J0, C11 = I2 * I0 - J1 * J1, C22 = I0 * I1 - J2 * J2, C01 = J0 * J1 - J2 * I2, C02 = J2 * J0 - I1 * J1, C12 = J2 * J1 - I0 * J0;
    const float det = (I0 * C00 + J2 * C01) + J1 * C02, tr = ((I0 + I1) + I2) / 3.0f;
    if (det > ((1.0e-5f * tr) * tr) * tr)
    {
      rm = 1.0f / det;
      w[0] = -(((C00 * T[0] + C01 * T[1]) + C02 * T[2]) * rm);
      w[1] = -(((C01 * T[0] + C11 * T[1]) + C12 * T[2]) * rm);
      w[2] = -(((C02 * T[0] + C12 * T[1]) + C22 * T[2]) * rm);
    }
    c[0] = -A[0] - (w[1] * r[2] - w[2] * r[1]);
    c[1] = -A[1] - (w[2] * r[0] - w[0] * r[2]);
    c[2] = -A[2] - (w[0] * r[1] - w[1] * r[0]);
  }
  for (int k = 0; k < 3; k++) { out[k] = c[k]; out[3 + k] = w[k]; }
}
// the place of each particle in the tree, from the particle (from 1) at each place
__global__ void k_binv(int n, const int *ginv, int *inv)
{
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t < n) inv[ginv[t] - 1] = t;
}
__device__ __forceinline__ void int_sum(const IntK &K, int i, const double *g, double *a)
{
  // (mgx=0: those sums are zeros, see acc_zero)
  a[0] = __dadd_rn(__dadd_rn(K.mvx[i], g[0]), K.mgx ? K.mgx[i] : 0.0);
  a[1] = __dadd_rn(__dadd_rn(K.mvy[i], g[1]), K.mgx ? K.mgy[i] : 0.0);
  a[2] = __dadd_rn(__dadd_rn(K.mvz[i], g[2]), K.mgx ? K.mgz[i] : 0.0);
}

__global__ void k_int_acc(IntK K)
{
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= K.n) return;
  // (grav=1: a thread for each place of the tree of the gravity, which holds the particle gind(t) from 1: the places are a permutation of the particles, each is written once)
  const int i = K.grav == 1 ? K.ginv[t] - 1 : t;
  double a[3], g[4];
  if (K.grav)
  {
    int_grav(K, i, t, g);
    if (K.bal) int_bal(K.bal, K.x[i], K.y[i], K.z[i], g);
    int_gd(K, i, g);
    int_sum(K, i, g, a);
  }
  else
  {
    a[0] = __dadd_rn(K.mvx[i], K.mgx ? K.mgx[i] : 0.0);
    a[1] = __dadd_rn(K.mvy[i], K.mgx ? K.mgy[i] : 0.0);
    a[2] = __dadd_rn(K.mvz[i], K.mgx ? K.mgz[i] : 0.0);
  }
  if (K.drag) int_drag(K, K.x[i], K.y[i], K.vx[i], K.vy[i], K.vz[i], a);
  K.ax[i] = a[0]; K.ay[i] = a[1]; K.az[i] = a[2];
}

// ngravevery>1: a calculation of the gravity (gs) against the line through the two before it (int_line): the sums over the particles of the squared differences and of the squared
// accelerations.  A warp takes GEB particles and adds them as gr_keep does (gravrate.f90): 32 sums side by side, then two by two.  The CPU adds the blocks in order: the bits are its own
enum { GEB = 1024 };
__global__ void k_int_gerr(IntK K, double *out)
{
  const int b = blockIdx.x * (blockDim.x / 32) + threadIdx.x / 32, l = threadIdx.x & 31;
  if ((long long)b * GEB >= K.n) return;
  double e = 0.0, g = 0.0;
  for (int i = b * GEB + l; i < K.n && i < (b + 1) * GEB; i += 32)
  {
    const float4 f = K.gs[i];
    const double x = dbl_of(f.x), y = dbl_of(f.y), z = dbl_of(f.z);
    double c[4];
    int_line(K, i, c);
    const double dx = __dadd_rn(x, -c[0]), dy = __dadd_rn(y, -c[1]), dz = __dadd_rn(z, -c[2]);
    e = __dadd_rn(e, __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz)));
    g = __dadd_rn(g, __dadd_rn(__dadd_rn(__dmul_rn(x, x), __dmul_rn(y, y)), __dmul_rn(z, z)));
  }
  for (int m = 16; m > 0; m >>= 1)
  {
    e = __dadd_rn(e, __shfl_down_sync(0xffffffffu, e, m));
    g = __dadd_rn(g, __shfl_down_sync(0xffffffffu, g, m));
  }
  if (l == 0) { out[2 * b] = e; out[2 * b + 1] = g; }
}

// the corrector of this step for the particle i (advance.f90), sdt: from the middle of the last step to that of the next: its velocity and u there, and the acceleration and du/dt that the prediction goes
// on with.  tied: of a particle that goes with its neighbours, its numbers (TieArg).  later: the short steps will say where it is at the end of the step
struct IntC { double ax, ay, az, ud, vx, vy, vz, u; const double *tied; bool later, bad; };
__device__ __forceinline__ void int_corr(const IntK &K, int i, double sdt, IntC &C)
{
  double ax = K.ax[i], ay = K.ay[i], az = K.az[i];
  const double u0 = K.u[i];
  double ud = K.udot[i], got = 0.0, paid = 0.0;
  const double *tied = 0;
  if (K.sl)
  {
    const int q = K.sl[i];
    if (q < 0)
    {
      tied = K.tr + TIEW * (size_t)(-q - 1);
      ax = tied[0]; ay = tied[1]; az = tied[2];
    }
    else if (q > 0)
    {
      const long long *r = K.rs + TIER * (size_t)(q - 1);
      const double c = K.rscal[0], rx = (double)r[0] * c, ry = (double)r[1] * c, rz = (double)r[2] * c, hs = 0.5 * sdt;
      ax = ax + rx; ay = ay + ry; az = az + rz;
      got = (double)r[3] * K.rscal[1] - hs * ((rx * rx + ry * ry) + rz * rz);
      ud = ud + got;
    }
  }
  double cx = ax, cy = ay, cz = az, fx = 0.0, fy = 0.0, fz = 0.0;
  C.later = false;
  if (K.fs)
  {
    // (few_kick of fewstep.f90: the prediction goes on with the acceleration as it is)
    const int q = K.fs[i];
    C.later = q > 0 && q <= K.froom;
    if (q > 0)
    {
      const double *r = K.fc + 8 * (size_t)(q - 1);
      fx = r[0]; fy = r[1]; fz = r[2]; got = r[3]; paid = r[7];
      cx = (ax + fx) + r[4]; cy = (ay + fy) + r[5]; cz = (az + fz) + r[6];
      ud = ud + got;
    }
  }
  if (K.heat && u0 != 0.0)
  {
    // (hb_heat of heatbal.f90)
    const double hs = 0.5 * sdt, uo = K.uo[i];
    double w = uo + sdt * ud;
    if (w < 0.5 * uo)
    {
      w = 0.25 * uo * uo / (uo - w);
      ud = (w - uo) / sdt;
    }
    double hx = K.mvx[i], hy = K.mvy[i], hz = K.mvz[i];
    if (K.mgx) { hx = hx + K.mgx[i]; hy = hy + K.mgy[i]; hz = hz + K.mgz[i]; }
    if (K.fs) { hx = hx + fx; hy = hy + fy; hz = hz + fz; }
    double e = (hx * ((K.vxo[i] + hs * cx) - K.vx[i]) + hy * ((K.vyo[i] + hs * cy) - K.vy[i])) + hz * ((K.vzo[i] + hs * cz) - K.vz[i]);
    if (K.fs) e = e + paid;
    const double c = (0.5 / sdt) * w;
    if (e > c) e = c;
    if (K.heat == 1) ud = ud - e;
  }
  // the corrector
  C.vx = __dadd_rn(K.vxo[i], __dmul_rn(sdt, cx));
  C.vy = __dadd_rn(K.vyo[i], __dmul_rn(sdt, cy));
  C.vz = __dadd_rn(K.vzo[i], __dmul_rn(sdt, cz));
  C.u = u0;
  C.bad = false;
  if (u0 != 0.0) C.u = __dadd_rn(K.uo[i], __dmul_rn(sdt, ud));
  else if (ud != 0.0) C.bad = true;
  ud = ud - got;      // (it gets this once: the next prediction goes without, as in tie_after of tie.f90)
  C.ax = ax; C.ay = ay; C.az = az; C.ud = ud; C.tied = tied;
}
// the corrector of this step and the predictor of the next one (advance.f90), and the sum of the check
__global__ void __launch_bounds__(256) k_int_step(IntK K)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  unsigned long long h = 0;
  long long bx[6] = {en_key(1e300, false), en_key(1e300, false), en_key(1e300, false), en_key(-1e300, false), en_key(-1e300, false), en_key(-1e300, false)};      // (compared as integers, see en_key)
  __shared__ double bc[2];
  if (K.vp > 1)
  {
    // (velpred.f90, vp_begin; the step before had the length 2 dth.  Without vkept what is in the arrays may not be numbers.  The two numbers are those of every particle)
    if (threadIdx.x == 0)
    {
      double b = 0.0, c = 0.0;
      if (K.vkept > 0)
      {
        const double dt = K.dtp ? *K.dtp : K.dt, e1 = __dmul_rn(dt, dt), s2 = __dadd_rn(dt, __dmul_rn(2.0, K.dth)), e2 = __dmul_rn(s2, s2);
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
      bc[0] = b; bc[1] = c;
    }
    __syncthreads();
  }
  if (i < K.n)
  {
    const double dt = K.dtp ? *K.dtp : K.dt, dthnew = K.dtp ? __dmul_rn(0.5, dt) : K.dthnew;
    IntC C;
    int_corr(K, i, __dadd_rn(K.dth, dthnew), C);
    const double ax = C.ax, ay = C.ay, az = C.az, ud = C.ud, vxn = C.vx, vyn = C.vy, vzn = C.vz, un = C.u, u0 = K.u[i];
    const double *tied = C.tied;
    const bool later = C.later, bad = C.bad;
    // the predictor of the next step
    const double xn = __dadd_rn(K.x[i], __dmul_rn(dt, vxn));
    const double yn = __dadd_rn(K.y[i], __dmul_rn(dt, vyn));
    const double zn = __dadd_rn(K.z[i], __dmul_rn(dt, vzn));
    double gx = ax, gy = ay, gz = az;
    if (K.vp > 1)
    {
      const double b = bc[0], c = bc[1];
      // (of a tied particle its own acceleration is remembered, tie_remember in tie.f90)
      const bool own = tied && K.vkept;
      const double a1[3] = {own ? K.ax[i] : tied ? tied[3] : ax, own ? K.ay[i] : tied ? tied[4] : ay, own ? K.az[i] : tied ? tied[5] : az};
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
    if (tied) { gx = tied[3]; gy = tied[4]; gz = tied[5]; }
    if (K.wud)
    {
      K.wud[i] = ud;
      K.wax[i] = tied ? gx : ax; K.way[i] = tied ? gy : ay; K.waz[i] = tied ? gz : az;
    }
    const double vxp = __dadd_rn(vxn, __dmul_rn(dthnew, gx));
    const double vyp = __dadd_rn(vyn, __dmul_rn(dthnew, gy));
    const double vzp = __dadd_rn(vzn, __dmul_rn(dthnew, gz));
    double uon = K.uo[i], up = un;
    if (un != 0.0)
    {
      uon = un;
      up = __dadd_rn(un, __dmul_rn(dthnew, ud));
      if (K.heat && up < 0.5 * un) up = 0.25 * un * un / (un - up);
    }
#ifdef SPH_INT_BUG
    // (a build to test the check: the last bit of x of one particle is wrong, in the positions the device uses and in its sum)
    const double xb = (i == 12345) ? __longlong_as_double(__double_as_longlong(xn) ^ 1LL) : xn;
#else
    const double xb = xn;
#endif
    K.fu[i] = up;
    K.o[0][i] = xb; K.o[1][i] = yn; K.o[2][i] = zn;
    K.o[3][i] = vxp; K.o[4][i] = vyp; K.o[5][i] = vzp; K.o[6][i] = up;
    K.o[7][i] = vxn; K.o[8][i] = vyn; K.o[9][i] = vzn; K.o[10][i] = uon;
    if (K.pos) { K.pos[i] = make_d4(xb, yn, zn, K.am[i]); K.vel[i] = make_d4(vxp, vyp, vzp, up); }
    if (K.box && !later)
    {
      const double p[3] = {xb, yn, zn};
#pragma unroll
      for (int q = 0; q < 3; q++)
        if ((__double_as_longlong(p[q]) & 0x7FFFFFFFFFFFFFFFLL) <= 0x7FF0000000000000LL) bx[q] = bx[3 + q] = en_key(p[q], false);
    }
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
  if (K.box)
  {
    __shared__ long long sb[8][6];
    for (int o = 16; o > 0; o >>= 1)
#pragma unroll
      for (int q = 0; q < 6; q++)
      {
        const long long v = __shfl_down_sync(0xffffffffu, bx[q], o);
        bx[q] = (v < bx[q]) == (q < 3) ? v : bx[q];
      }
    if ((threadIdx.x & 31) == 0)
#pragma unroll
      for (int q = 0; q < 6; q++) sb[threadIdx.x >> 5][q] = bx[q];
    __syncthreads();
    if (threadIdx.x < 6)
    {
      const int q = threadIdx.x;
      long long v = sb[0][q];
      for (int w = 1; w < 8; w++) v = (sb[w][q] < v) == (q < 3) ? sb[w][q] : v;
      K.box[6 * (size_t)blockIdx.x + q] = en_val(v);
    }
  }
}

// What a snapshot holds of the step that ends, as the CPU has it when it ends the step itself and the next one has the length dt: the velocity and u in the middle of the next step, and in a whole one (num=FFN,
// not FFL) the accelerations, du/dt and div v
enum { FFL = 4, FFN = 9 };
__global__ void k_int_file(IntK K, double *ff, size_t cap, int num)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= K.n) return;
  IntC C;
  int_corr(K, i, __dadd_rn(K.dth, K.dtp ? __dmul_rn(0.5, *K.dtp) : K.dthnew), C);
  const double w[FFN] = {C.vx, C.vy, C.vz, C.u, C.tied ? C.tied[3] : C.ax, C.tied ? C.tied[4] : C.ay, C.tied ? C.tied[5] : C.az, C.ud, K.divv[i]};
  for (int q = 0; q < num; q++) ff[q * cap + i] = w[q];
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
// within 1e-12 of any minimum (the numbers in single precision are off by about 1e-6), and k_cand_min leaves it.  A particle with a number that is not an ordinary one (0, not a number, or
// outside 1e-30..1e30: the four limits are taken without their Courant numbers, and may be larger or infinite) is never left, and does not count for the minima.
struct CandF { float w[NLIM]; bool ok; };
__device__ __forceinline__ CandF cand_float(float h, float x, float y, float z, float fx, float fy, float fz, float ud, float u, float uj, float i1, float i2, float i3, float i4)
{
  const float v2 = (x * x + y * y + z * z) * 0.0625f, a2 = fx * fx + fy * fy + fz * fz, sa = sqrtf(a2);
  CandF c;
  c.w[1] = h / sqrtf(uj > v2 ? uj : v2);
  c.w[2] = sqrtf(h) / sqrtf(sa);
  c.w[3] = u / fabsf(ud);
  c.w[4] = sqrtf(uj) / sa;
  c.w[0] = 1.0f / (i1 / c.w[1] + i2 / c.w[2] + i3 / c.w[3] + i4 / c.w[4]);
  c.ok = a2 > 1.0e-30f && a2 < 1.0e30f && v2 < 1.0e30f && c.w[0] < 1.0e29f;
  for (int q = 0; q < NLIM; q++) c.ok = c.ok && c.w[q] > 1.0e-30f;      // (a limit may be infinite, as u/|du/dt| where du/dt is 0: it is not the smallest)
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
    const CandF c = cand_float((float)hp[i], (float)vx[i], (float)vy[i], (float)vz[i], (float)ax[i], (float)ay[i], (float)az[i], (float)ud[i], (float)u[i], (float)uij[i], i1, i2, i3, i4);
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
__device__ __forceinline__ double cand_step(const double *c, double c1, double c2, double c3, double c4)
{
  const double h = c[0], ui = c[7], uij = c[9];
  const double v2 = __dadd_rn(__dadd_rn(__dmul_rn(c[1], c[1]), __dmul_rn(c[2], c[2])), __dmul_rn(c[3], c[3]));
  const double a2 = __dadd_rn(__dadd_rn(__dmul_rn(c[4], c[4]), __dmul_rn(c[5], c[5])), __dmul_rn(c[6], c[6]));
  const double dtivel = __ddiv_rn(__dmul_rn(c1, h), __dsqrt_rn(fmax(uij, __ddiv_rn(v2, 16.0))));
  const double dtiacc = __ddiv_rn(__dmul_rn(c2, __dsqrt_rn(h)), root4(a2));
  const double dtiu = __ddiv_rn(__dmul_rn(c3, ui), fabs(c[8]));
  const double dtiacc4 = __ddiv_rn(__dmul_rn(c4, __dsqrt_rn(uij)), __dsqrt_rn(a2));
  return __ddiv_rn(1.0, __dadd_rn(__dadd_rn(__dadd_rn(__ddiv_rn(1.0, dtivel), __ddiv_rn(1.0, dtiacc)), __ddiv_rn(1.0, dtiu)), __ddiv_rn(1.0, dtiacc4)));
}
__global__ void k_cand_dt(const double *cand, const int *flags, double c1, double c2, double c3, double c4, double dtforce, int wrong, double *ddt)
{
  if (threadIdx.x != 0) return;
  double dt = 1.0e30;
  const int m = flags[1];
  bool ok = flags[0] == 0 && m > 0 && m <= NCAND;
  for (int k = 0; ok && k < m; k++)
  {
    const double b = cand_step(cand + 12 * (size_t)k, c1, c2, c3, c4);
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
  dfree(g_it.dfm); dmalloc(g_it.dfm, (NLIM + 1) * (cap / (ENB * ENK) + 1));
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


// The sums that enout (output.f) writes for every step, made from what the device holds (see Keep): the ones of enout_early and the potential energy.  A thread takes ENK particles, a block adds up its own
// in a fixed order and so does k_enout_end with the blocks, so the bits do not depend on the device or on the time; they are not the ones of the CPU, which adds in another order and has other
// logarithms.  The minima and the maxima (a maximum is the minimum of the opposite) go with the first particle that has them.  They are compared as integers, which most devices do much faster.
enum { ENS = 18, ENM = 16, ENSL = 7, ENOUT = ENS + 2 * ENM + 24 };
struct EnPart { double s[ENS]; long long m[ENM]; int i[ENM]; };
struct EnK
{
  int n;
  const double *x, *y, *z, *vx, *vy, *vz, *u, *am, *hp, *rho, *por2, *temp, *pot, *mu;
  const int *nn;
  float crho, cgas, crad;               // rho in g/cm3; 3/2 k; 4/3 a
  double munit;                         // the unit of mass
};
__device__ __forceinline__ void en_min(long long &m, int &im, long long k, int i)
{
  if (k < m || (k == m && i > 0 && im > 0 && i < im)) { m = k; im = i; }
}
__device__ __forceinline__ void en_start(EnPart &P)
{
  for (int q = 0; q < ENS; q++) P.s[q] = 0.0;
  for (int q = 0; q < ENM; q++) { P.m[q] = (q < 7 || (q % 2 == 0)) ? en_key(1.0e30, false) : 0; P.i[q] = 0; }
}
// (what is counted besides: the particles that are not gas, the potentials that are not numbers, the neighbours and their squares)
struct EnCnt { int npt, nan, sn, sn2; };
__device__ __forceinline__ void en_add(EnPart &P, EnCnt &C, const EnK &K, int i, double x, double y, double z, double vx, double vy, double vz, double u, double h, double pot)
{
  const double m = K.am[i], rho = K.rho[i];
  const int nn = K.nn[i], j = i + 1;
  const long long ub = __double_as_longlong(u), hb = __double_as_longlong(h);
  const bool gas = (ub & 0x7FFFFFFFFFFFFFFFLL) != 0;
  if (!gas || hb <= 0) C.npt++;
  P.s[0] += m;
  P.s[1] = fma(m, x, P.s[1]); P.s[2] = fma(m, y, P.s[2]); P.s[3] = fma(m, z, P.s[3]);
  P.s[4] = fma(m, vx, P.s[4]); P.s[5] = fma(m, vy, P.s[5]); P.s[6] = fma(m, vz, P.s[6]);
  P.s[7] = fma(m, fma(y, vz, -(z * vy)), P.s[7]);
  P.s[8] = fma(m, fma(z, vx, -(x * vz)), P.s[8]);
  P.s[9] = fma(m, fma(x, vy, -(y * vx)), P.s[9]);
  P.s[14] = fma(m, fma(vx, vx, fma(vy, vy, vz * vz)), P.s[14]);
  P.s[15] = fma(m, pot, P.s[15]);
  if ((__double_as_longlong(pot) & 0x7FFFFFFFFFFFFFFFLL) > 0x7FF0000000000000LL) C.nan++;
  C.sn += nn; C.sn2 += nn * nn;
  const double pr = K.por2[i] * (rho * rho);
  en_min(P.m[0], P.i[0], en_key(x, false), j); en_min(P.m[1], P.i[1], en_key(y, false), j); en_min(P.m[2], P.i[2], en_key(z, false), j);
  en_min(P.m[3], P.i[3], en_key(x, true), j); en_min(P.m[4], P.i[4], en_key(y, true), j); en_min(P.m[5], P.i[5], en_key(z, true), j);
  const double dn = dbl_of((float)nn);
  en_min(P.m[6], P.i[6], en_key(dn, false), j); en_min(P.m[7], P.i[7], en_key(dn, true), j);
  en_min(P.m[9], P.i[9], en_key(rho, true), j); en_min(P.m[11], P.i[11], en_key(u, true), j); en_min(P.m[15], P.i[15], en_key(pr, true), j);
  if (gas)
  {
    en_min(P.m[8], P.i[8], en_key(rho, false), j); en_min(P.m[10], P.i[10], en_key(u, false), j); en_min(P.m[12], P.i[12], en_key(h, false), j);
    en_min(P.m[13], P.i[13], en_key(h, true), j); en_min(P.m[14], P.i[14], en_key(pr, false), j);
  }
  if (gas && ub > 0)
  {
    // the entropy, which is only printed: munit m (3/2 k/mu log(T' rho**(-2/3)) + 4/3 a T**3/rho), T' = 3/2 k T/mu, in single precision but for the sum
    const float t = flt_rn(K.temp[i]), rc = flt_rn(rho) * K.crho, cm = K.cgas / flt_rn(K.mu[i]);
    P.s[12] = fma(m, u, P.s[12]);
    P.s[13] = fma(m, dbl_of(fmaf(cm, fmaf(-2.0f / 3.0f, logf(rc), logf(cm * t)), (K.crad * t) * ((t * t) / rc))), P.s[13]);
  }
}
// the sums and the minima of a block, from those of its threads (S: a place in shared memory for each warp)
__device__ __forceinline__ void en_block(EnPart &P, const EnCnt &C, EnPart *S, EnPart *part)
{
  const int lane = threadIdx.x & 31, w = threadIdx.x >> 5;
  P.s[10] = (double)C.sn; P.s[11] = (double)C.sn2; P.s[16] = (double)C.npt; P.s[17] = (double)C.nan;
  for (int o = 16; o > 0; o >>= 1)
  {
#pragma unroll
    for (int q = 0; q < ENS; q++) P.s[q] += __shfl_down_sync(0xffffffffu, P.s[q], o);
#pragma unroll
    for (int q = 0; q < ENM; q++)
    {
      const long long k = __shfl_down_sync(0xffffffffu, P.m[q], o);
      const int i = __shfl_down_sync(0xffffffffu, P.i[q], o);
      en_min(P.m[q], P.i[q], k, i);
    }
  }
  if (lane == 0) S[w] = P;
  __syncthreads();
  const int t = threadIdx.x;
  if (t < ENS)
  {
    double a = S[0].s[t];
    for (int v = 1; v < ENB / 32; v++) a += S[v].s[t];
    part[blockIdx.x].s[t] = a;
  }
  else if (t < ENS + ENM)
  {
    const int q = t - ENS;
    long long m = S[0].m[q];
    int im = S[0].i[q];
    for (int v = 1; v < ENB / 32; v++) en_min(m, im, S[v].m[q], S[v].i[q]);
    part[blockIdx.x].m[q] = m;
    part[blockIdx.x].i[q] = im;
  }
}
__global__ void k_enout(EnK K, EnPart *part)
{
  __shared__ EnPart S[ENB / 32];
  EnPart P;
  EnCnt C = {0, 0, 0, 0};
  en_start(P);
  for (int k = 0; k < ENK; k++)
  {
    const int i = (blockIdx.x * ENK + k) * ENB + threadIdx.x;
    if (i >= K.n) break;
    en_add(P, C, K, i, K.x[i], K.y[i], K.z[i], K.vx[i], K.vy[i], K.vz[i], K.u[i], K.hp[i], K.pot[i]);
  }
  en_block(P, C, S, part);
}
// the sums of the np blocks, and where the particles of the last 8 minima are, to host memory that the device can write: the sums, the minima, their particles (from 1; 0: none), 3 numbers for each of the 8
__device__ __forceinline__ void en_end(int np, const EnPart *part, const EnK &K, double *h, EnPart *S)
{
  const int t = threadIdx.x, q = t % (ENS + ENM), sl = t / (ENS + ENM);
  if (sl < ENSL)
  {
    const int p0 = (int)((long long)np * sl / ENSL), p1 = (int)((long long)np * (sl + 1) / ENSL);
    if (q < ENS)
    {
      double a = 0.0;
      for (int p = p0; p < p1; p++) a += part[p].s[q];
      S[sl].s[q] = a;
    }
    else
    {
      long long m = 0x7FFFFFFFFFFFFFFFLL;
      int im = 0;
      for (int p = p0; p < p1; p++) en_min(m, im, part[p].m[q - ENS], part[p].i[q - ENS]);
      S[sl].m[q - ENS] = m;
      S[sl].i[q - ENS] = im;
    }
  }
  __syncthreads();
  if (t < ENS)
  {
    double a = S[0].s[t];
    for (int v = 1; v < ENSL; v++) a += S[v].s[t];
    h[t] = t == 13 ? a * K.munit : a;
  }
  else if (t < ENS + ENM)
  {
    long long m = S[0].m[q - ENS];
    int im = S[0].i[q - ENS];
    for (int v = 1; v < ENSL; v++) en_min(m, im, S[v].m[q - ENS], S[v].i[q - ENS]);
    h[t] = en_val(m);
    h[t + ENM] = (double)im;
    S[0].i[q - ENS] = im;
  }
  __syncthreads();
  if (t < 24)
  {
    const int i = S[0].i[ENM - 8 + t / 3], c = t % 3;
    h[ENS + 2 * ENM + t] = i > 0 ? (c == 0 ? K.x : c == 1 ? K.y : K.z)[i - 1] : 0.0;
  }
}
__global__ void k_enout_end(int np, const EnPart *part, EnK K, double *h)
{
  __shared__ EnPart S[ENSL];
  en_end(np, part, K, h, S);
}

// The end of a step that stays on the device (Keep) in one kernel: what k_int_pre, k_int_hp, k_int_acc, k_enout and k_cand_first do one after the other, each of them reading again what those before it have
// read or written.  The operations are theirs, so the bits are too.  Of the five numbers of the candidates (which only choose them) it leaves those of each particle and the minima of each block.
struct EndK
{
  IntK I;
  EnK E;
  const FOut *fo;                       // the results of the forces, by particle
  const int *inv;                       // the place of each particle on the curve, which is that in the tree of the gravity
  double *hp, *divv, *udot, *uij;
  float i1, i2, i3, i4;                 // one over the numbers of Courant
  float *fw, *fm;                       // the five numbers of the particles (5 arrays of cap; 0: they are not ordinary ones), their minima (NLIM + 1 for each block; the last: how many are not ordinary)
  size_t cap;
};
// a number in single precision from its bits, rounded towards 0, which is good enough here: the device converts them with its units for double precision, of which most devices have few
__device__ __forceinline__ float flt_of(double d)
{
  const unsigned hi = (unsigned)__double2hiint(d), lo = (unsigned)__double2loint(d), e = (hi >> 20) & 0x7ffu;
  return __uint_as_float((hi & 0x80000000u) | (e <= 896u ? 0u : e >= 1151u ? 0x7f800000u : ((e - 896u) << 23) | ((hi & 0xfffffu) << 3) | (lo >> 29)));
}
EndK g_endk;                            // of the step that is being made, if IntState::one
struct EndSh { EnPart S[ENB / 32]; float m[ENB / 32][NLIM + 1]; };
__global__ void k_end(EndK K, EnPart *part)
{
  __shared__ EndSh Q;
  EnPart P;
  EnCnt C = {0, 0, 0, 0};
  en_start(P);
  float m[NLIM + 1];
#pragma unroll
  for (int q = 0; q < NLIM; q++) m[q] = 1.0e30f;
  m[NLIM] = 0.0f;
  int bad = 0;
  for (int k = 0; k < ENK; k++)
  {
    const int i = (blockIdx.x * ENK + k) * ENB + threadIdx.x;
    if (i >= K.E.n) break;
    const double2 f0 = ((const double2 *)K.fo)[2 * (size_t)i], f1 = ((const double2 *)K.fo)[2 * (size_t)i + 1];
    const double ud = f0.x, uj = f0.y;
    if (__double2loint(f1.y) != i) bad++;
    const double x = K.E.x[i], y = K.E.y[i], z = K.E.z[i], vx = K.E.vx[i], vy = K.E.vy[i], vz = K.E.vz[i], u = K.E.u[i], h = K.E.hp[i];
    double a[3], g[4];
    int_grav(K.I, i, K.I.grav == 1 ? K.inv[i] : 0, g);
    if (K.I.bal) int_bal(K.I.bal, x, y, z, g);
    int_gd(K.I, i, g);
    int_sum(K.I, i, g, a);
    if (K.I.drag) int_drag(K.I, x, y, vx, vy, vz, a);
    K.hp[i] = h; K.divv[i] = f1.x; K.udot[i] = ud; K.uij[i] = uj;
    K.I.ax[i] = a[0]; K.I.ay[i] = a[1]; K.I.az[i] = a[2];
    en_add(P, C, K.E, i, x, y, z, vx, vy, vz, u, h, g[3]);
    const CandF c = cand_float(flt_of(h), flt_of(vx), flt_of(vy), flt_of(vz), flt_of(a[0]), flt_of(a[1]), flt_of(a[2]), flt_of(ud), flt_of(u), flt_of(uj), K.i1, K.i2, K.i3, K.i4);
#pragma unroll
    for (int q = 0; q < NLIM; q++)
    {
      K.fw[q * K.cap + i] = c.ok ? c.w[q] : 0.0f;
      if (c.ok) m[q] = fminf(m[q], c.w[q]);
    }
    if (!c.ok) m[NLIM] += 1.0f;
  }
  if (bad) atomicAdd(K.I.hash, IPOISON);
  for (int o = 16; o > 0; o >>= 1)
  {
#pragma unroll
    for (int q = 0; q < NLIM; q++) m[q] = fminf(m[q], __shfl_down_sync(0xffffffffu, m[q], o));
    m[NLIM] += __shfl_down_sync(0xffffffffu, m[NLIM], o);
  }
  if ((threadIdx.x & 31) == 0)
#pragma unroll
    for (int q = 0; q <= NLIM; q++) Q.m[threadIdx.x >> 5][q] = m[q];
  en_block(P, C, Q.S, part);      // (it waits for the threads of the block)
  if (threadIdx.x <= NLIM)
  {
    const int q = threadIdx.x;
    float a = Q.m[0][q];
    for (int v = 1; v < ENB / 32; v++) a = q < NLIM ? fminf(a, Q.m[v][q]) : a + Q.m[v][q];
    K.fm[(NLIM + 1) * (size_t)blockIdx.x + q] = a;
  }
}

// What is left after k_end: the sums of its blocks (block 1 of the grid, see k_enout_end) and (block 0) the candidates of dt.  The numbers in single precision are off by less than 2e-6 in relative terms,
// so the particle with the smallest of a limit is among those within 1e-5 of the smallest in single precision: these are the candidates, and those whose numbers are not ordinary ones.  They are looked
// for in the blocks whose minima say so.  Then the step that the device makes of them (see k_cand_dt), and everything goes to the memory of the host.  flags: 1 as in k_cand_min, 2 a point particle, 4 too many blocks
enum { ENDF = 1024 };
struct LastSh
{
  union { EnPart S[ENSL]; struct { float m[8][NLIM]; int f[ENDF], c[NCAND]; int nf, nc, flags; double dt[2]; } q; };
};
__global__ void k_end_last(EndK K, int np, const EnPart *part, double *h, double c1, double c2, double c3, double c4, double dtforce, int wrong, double *ddt, double *hcand, int *hflag)
{
  __shared__ LastSh Q;
  if (blockIdx.x == 1) { en_end(np, part, K.E, h, Q.S); return; }
  const int t = threadIdx.x, w = t >> 5, lane = t & 31;
  const unsigned full = 0xffffffffu;
  if (t == 0) { Q.q.nf = 0; Q.q.nc = 0; Q.q.flags = 0; }
  float m[NLIM];
#pragma unroll
  for (int q = 0; q < NLIM; q++) m[q] = 1.0e30f;
  for (int b = t; b < np; b += blockDim.x)
#pragma unroll
    for (int q = 0; q < NLIM; q++) m[q] = fminf(m[q], K.fm[(NLIM + 1) * (size_t)b + q]);
  for (int o = 16; o > 0; o >>= 1)
#pragma unroll
    for (int q = 0; q < NLIM; q++) m[q] = fminf(m[q], __shfl_down_sync(full, m[q], o));
  if (lane == 0)
#pragma unroll
    for (int q = 0; q < NLIM; q++) Q.q.m[w][q] = m[q];
  __syncthreads();
#pragma unroll
  for (int q = 0; q < NLIM; q++)
  {
    m[q] = Q.q.m[0][q];
    for (int v = 1; v < 8; v++) m[q] = fminf(m[q], Q.q.m[v][q]);
    m[q] = m[q] < 1.0e30f ? m[q] * 1.00001f : 0.0f;      // (from here on: what a candidate may have at most.  Nobody has an ordinary one: 0)
  }
  for (int b = t; b < np; b += blockDim.x)
  {
    const float *f = K.fm + (NLIM + 1) * (size_t)b;
    bool take = f[NLIM] > 0.0f;
#pragma unroll
    for (int q = 0; q < NLIM; q++) take = take || f[q] <= m[q];
    if (!take) continue;
    const int j = atomicAdd(&Q.q.nf, 1);
    if (j < ENDF) Q.q.f[j] = b;
  }
  __syncthreads();
  const int nf = min(Q.q.nf, (int)ENDF);
  for (int j = 0; j < nf; j++)
    for (int e = t; e < ENB * ENK; e += blockDim.x)
    {
      const int i = Q.q.f[j] * (ENB * ENK) + e;
      if (i >= K.E.n) break;
      bool take = false;
#pragma unroll
      for (int q = 0; q < NLIM; q++) take = take || K.fw[q * K.cap + i] <= m[q];      // (0: always, if anybody has an ordinary number)
      if (!take && K.fw[i] != 0.0f) continue;
      const int l = atomicAdd(&Q.q.nc, 1);
      if (l < NCAND) Q.q.c[l] = i;
    }
  __syncthreads();
  const int nc = Q.q.nc;
  double dt = 1.0e30;
  if (t < min(nc, (int)NCAND))
  {
    const int i = Q.q.c[t];
    const double c[12] = {K.hp[i], K.E.vx[i], K.E.vy[i], K.E.vz[i], K.I.ax[i], K.I.ay[i], K.I.az[i], K.E.u[i], K.udot[i], K.uij[i], (double)(i + 1), 0.0};
#pragma unroll
    for (int k = 0; k < 12; k++) hcand[12 * (size_t)t + k] = c[k];
    if (c[7] == 0.0) atomicOr(&Q.q.flags, 2);
    else
    {
      const double b = cand_step(c, c1, c2, c3, c4);
      if (b > 0.0 && b < 1.0e30) dt = b;
      else atomicOr(&Q.q.flags, 1);
    }
  }
  if (t < NCAND)
  {
    for (int o = 16; o > 0; o >>= 1) dt = fmin(dt, __shfl_down_sync(full, dt, o));
    if (lane == 0) Q.q.dt[w] = dt;
  }
  if (t == 0 && Q.q.nf > ENDF) atomicOr(&Q.q.flags, 4);
  __syncthreads();
  if (t == 0)
  {
    const int fl = Q.q.flags;
    dt = fmin(Q.q.dt[0], Q.q.dt[1]);
    if (dtforce > 0.0) dt = dtforce;
    if (wrong) dt = __longlong_as_double(__double_as_longlong(dt) + 1LL);      // (a test of the code, SPHGPU_DTWRONG)
    if (fl != 0 || nc <= 0 || nc > NCAND) dt = 0.0;
    *ddt = dt;
    hcand[12 * NCAND] = dt;
    hflag[0] = fl; hflag[1] = nc; hflag[2] = 0; hflag[3] = 0;
  }
}
static_assert(NCAND == 64, "k_end_last has two warps for the candidates");

// ---------------------------------------------------------------------------------------------------- the light particles that go with their neighbours
// ntie>0: tie.f90 says what it is for and has the formulas.  The operations are the ones made there, in the same order (this file is compiled without fused operations), so the bits are the CPU's: a step
// that the CPU ends in the place of the device, or the other way round, changes nothing.  Queued behind k_end_last (or k_cand_dt), which has left the shortest limit in ddt:
//   k_tie_hist    how many particles have their limit in each of the TIEB bins from that of the shortest one on
//   k_tie_edge    the limit below which there are at most ntie of them, and the one of those that are looked at
//   k_tie_list    these, with their exact limits
//   k_tie_light   for each of them its neighbours, in the order of their numbers, whether it is light, and what it asks of the step
//   k_tie_dt      the step, to ddt: k_int_step and everything else goes on with it; and who is tied (sl).  The same numbers to the memory of the host
//   k_tie_sum     what the neighbours of the tied ones do, and what these have instead of their own acceleration (tr)
//   k_tie_react   what the neighbours get from them (rs), in fixed point
// The arrays of the step are left as they are (k_int_step looks in sl for what to use instead): if the CPU has to end the step after all, it starts from them.
enum { TIEB = 256, TIEBIT = 46, TIEMOST = 1024, TIEN = 512, TIEP = 16 };      // (tie_nb, tie_bit and tie_most of tie_mod; the most neighbours; how many particles a thread takes)
constexpr double TIENEAR = 3.9999;                                              // (tie_near)
constexpr double TIELOOSE = 0.3, TIESOFT = 1.25, TIEHOT = 16.0, TIECOLD = 0.01; // (tie_loose, tie_soft, tie_hot, tie_cold)
struct TieHead
{
  int k[TIEB];
  double edge, reach, dtmin, dt, rscal[2];
  unsigned long long dl, fm[2];         // the bits of the smallest of what they ask of the step, and of the largest part that a neighbour gets: of the force, and of the energy
  int nl, nt, bad, ns;                  // the particles that are looked at, those that are tied; bad: one has no list on the device, or one that is too long; ns: those with a limit below tie_soft_edge
};
struct TieArg
{
  int n, sch, lcap, places, most;       // places=1: the lists have places of the work (FView::both); 0: particles
  double c1, c3, light, dth;
  const float *fw;
  const double *x, *y, *z, *vx, *vy, *vz, *vxo, *vyo, *vzo, *ax, *ay, *az, *ud, *u, *uij, *hp, *am;
  const SphOut *sout;
  const int *inv, *list;
  double *ddt;
  TieHead *hd, *hh;
  int *sl, *who, *nb, *nn, *lt;         // lt: 1 light, 3 below tie_loose, 2 tied; nb: the neighbours, TIEN for each; nn: how many
  double *dti, *uc, *tr;                // uc: the least u of a neighbour that takes a part of the force
  long long *rs;
};
__device__ __forceinline__ int tie_bin(double d) { return (int)(__double_as_longlong(d) >> TIEBIT); }
__device__ __forceinline__ double tie_edge(int b) { return __longlong_as_double((long long)b << TIEBIT); }
// (roots, divisions and sums only: the bits are the CPU's, while those of cand_step may differ in the last one from the powers of the C library)
__device__ __forceinline__ double tie_rate(const TieArg &K, int i)
{
  const double v2 = (K.vx[i] * K.vx[i] + K.vy[i] * K.vy[i]) + K.vz[i] * K.vz[i];
  return sqrt(fmax(K.uij[i], v2 / 16.0)) / (K.c1 * K.hp[i]);
}
__device__ __forceinline__ double tie_limit(const TieArg &K, int i) { return 1.0 / (tie_rate(K, i) + fabs(K.ud[i]) / (K.c3 * K.u[i])); }

// (below this a particle may be one that is let go in the middle of a long change of the velocity)
__device__ __forceinline__ double tie_soft_edge(const TieArg &K, int b0) { return (K.dth + 0.5 * tie_edge(b0 + TIEB)) / TIESOFT; }

// (the numbers in single precision are off by less than 2e-6, see k_end_last: where that may matter for the bin the exact limit is made; 0 is a particle whose numbers are not ordinary ones)
__global__ void k_tie_hist(TieArg K)
{
  __shared__ int S[TIEB];
  const int t = threadIdx.x;
  S[t] = 0;
  __syncthreads();
  const double dtmin = *K.ddt;
  if (!(dtmin > 0.0)) return;
  const int b0 = tie_bin(dtmin);
  const double soft = tie_soft_edge(K, b0);
  const float fs = (float)soft, thr = fmaxf((float)tie_edge(b0 + TIEB), fs) * 1.00001f;
  int ns = 0;
  for (int k = 0; k < TIEP; k++)
  {
    const int i = (blockIdx.x * TIEP + k) * TIEB + t;
    if (i >= K.n) break;
    const float f = K.fw[i];
    if (!(f < thr)) continue;
    int b = tie_bin((double)(f * 0.99999f));
    bool in = f * 1.00001f < fs;
    if (f == 0.0f || b != tie_bin((double)(f * 1.00001f)) || (!in && f * 0.99999f < fs))
    {
      const double d = tie_limit(K, i);
      b = tie_bin(d);
      in = d < soft;
    }
    if (in) ns++;
    b = max(0, b - b0);      // (the shortest may be below dt in the last bit)
    if (b < TIEB) atomicAdd(&S[b], 1);
  }
  if (ns) atomicAdd(&K.hd->ns, ns);
  __syncthreads();
  if (S[t]) atomicAdd(&K.hd->k[t], S[t]);
}
// (and the counts are cleared for the next step)
__global__ void k_tie_edge(TieArg K)
{
  __shared__ int S[TIEB];
  const int t = threadIdx.x;
  S[t] = K.hd->k[t];
  K.hd->k[t] = 0;
  __syncthreads();
  if (t) return;
  const double dtmin = *K.ddt;
  int m = 0, b = 0;
  if (dtmin > 0.0)
    for (; b < TIEB && m + S[b] <= K.most; b++) m += S[b];
  const double edge = m > 0 ? tie_edge(tie_bin(dtmin) + b) : 0.0;
  K.hd->edge = edge;
  K.hd->reach = m > 0 && K.hd->ns <= K.most ? fmax(edge, tie_soft_edge(K, tie_bin(dtmin))) : edge;
  K.hd->ns = 0;
  K.hd->dtmin = dtmin;
  K.hd->rscal[0] = K.hd->rscal[1] = 0.0;
  K.hd->dl = 0x7FEFFFFFFFFFFFFFULL;
  K.hd->fm[0] = K.hd->fm[1] = 0;
  K.hd->nl = 0; K.hd->nt = 0; K.hd->bad = 0;
}
__global__ void k_tie_list(TieArg K)
{
  const double edge = K.hd->reach;
  if (!(edge > 0.0)) return;
  const float thr = (float)edge * 1.00001f;
  for (int k = 0; k < TIEP; k++)
  {
    const int i = (blockIdx.x * TIEP + k) * blockDim.x + threadIdx.x;
    if (i >= K.n) break;
    if (!(K.fw[i] < thr)) continue;
    const double d = tie_limit(K, i);
    if (!(d < edge)) continue;
    const int q = atomicAdd(&K.hd->nl, 1);
    if (q < K.most) { K.who[q] = i; K.dti[q] = d; }
  }
}
// a warp for each of them.  Its neighbours are put in the order of their numbers, and the 32 threads make 32 sums side by side, which are then added two by two
struct TieSh { int id[TIEN], so[TIEN]; };
__global__ void k_tie_light(TieArg K)
{
  __shared__ TieSh S;
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x, q = blockIdx.x;
  if (q >= min(K.hd->nl, K.most)) return;
  const int i = K.who[q], o = K.inv[i], nn = o < 0 ? TIEN + 1 : K.sout[o].nn;
  if (nn > TIEN)
  {
    if (lane == 0) { K.hd->bad = 1; K.lt[q] = 0; K.nn[q] = 0; }
    return;
  }
  const int fo = o / K.sch * K.sch * K.lcap + K.sout[o].first;
  const double x = K.x[i], y = K.y[i], z = K.z[i], h = K.hp[i], h2 = h * h;
  int na = 0;
  for (int k = lane; k < nn; k += 32)
  {
    const int e = K.list[fo + k], j = K.places ? K.sout[e > 0 ? e - 1 : K.inv[-e - 1]].idx : e - 1;
    const double dx = x - K.x[j], dy = y - K.y[j], dz = z - K.z[j];
    const bool in = j != i && dx * dx + dy * dy + dz * dz < TIENEAR * h2;
    S.id[k] = in ? j : 0x7fffffff;
    na += in ? 1 : 0;
  }
  for (int w = 16; w > 0; w >>= 1) na += __shfl_xor_sync(full, na, w);
  __syncthreads();
  for (int k = lane; k < nn; k += 32)
  {
    const int j = S.id[k];
    if (j == 0x7fffffff) continue;
    int c = 0;
    for (int m = 0; m < nn; m++) c += S.id[m] < j ? 1 : 0;
    S.so[c] = j;
  }
  __syncthreads();
  double s0 = 0.0, s1 = 0.0, s3 = 0.0;
  for (int k = lane; k < na; k += 32)
  {
    const int j = S.so[k];
    const double dx = x - K.x[j], dy = y - K.y[j], dz = z - K.z[j], r2 = dx * dx + dy * dy + dz * dz, wq = 1.0 - r2 / (4.0 * h2);
    s0 = s0 + wq;
    s1 = s1 + wq * K.am[j];
    s3 = s3 + (wq * K.am[j]) * K.u[j];
    K.nb[(size_t)q * TIEN + k] = j;
  }
  for (int w = 16; w > 0; w >>= 1) { s0 = s0 + __shfl_down_sync(full, s0, w); s1 = s1 + __shfl_down_sync(full, s1, w); s3 = s3 + __shfl_down_sync(full, s3, w); }
  if (lane) return;
  const double am = K.am[i], d = K.dti[q], hot = (am * K.u[i]) * s0;
  const bool light = s0 > 3.0 && am * s0 < K.light * s1 && hot < TIEHOT * s3, near = am * s0 < fmax(K.light, TIELOOSE) * s1 && hot < 4.0 * TIEHOT * s3;
  const double dl = light ? 1.0 / (tie_rate(K, i) * sqrt(am * s0 / s1) + fabs(K.ud[i]) / (K.c3 * K.u[i])) : d;
  K.nn[q] = na;
  K.uc[q] = s1 > 0.0 ? TIECOLD * s3 / s1 : 0.0;
  K.lt[q] = light ? 1 : near ? 3 : 0;
  atomicMin(&K.hd->dl, (unsigned long long)__double_as_longlong(dl));
}
__global__ void k_tie_dt(TieArg K)
{
  const int t = threadIdx.x, nl = min(K.hd->nl, K.most);
  const double dtmin = K.hd->dtmin, dtn = fmax(dtmin, fmin(K.hd->edge, __longlong_as_double((long long)K.hd->dl)));
  for (int q = t; q < nl && dtn > dtmin; q += blockDim.x)
    if (K.lt[q] == 1 && K.dti[q] < dtn)
    {
      K.lt[q] = 2;
      atomicAdd(&K.hd->nt, 1);
    }
  __syncthreads();
  const double dt = K.hd->nt > 0 ? dtn : dtmin;      // (nobody is light: dtn may be above dtmin in the last bit)
  __syncthreads();
  // (and the light ones for which this change of the velocity, half of it from the step before, is still too long)
  const double s = K.dth + 0.5 * dt;
  for (int q = t; q < nl; q += blockDim.x)
  {
    if ((K.lt[q] == 1 || K.lt[q] == 3) && TIESOFT * K.dti[q] < s)
    {
      K.lt[q] = 2;
      atomicAdd(&K.hd->nt, 1);
    }
    if (K.lt[q] == 2) K.sl[K.who[q]] = -(q + 1);
  }
  __syncthreads();
  if (t) return;
  K.hd->dt = dt;
  *K.ddt = K.hd->bad ? 0.0 : dt;
  K.hh->dtmin = dtmin; K.hh->dt = dt; K.hh->nl = nl; K.hh->nt = K.hd->nt; K.hh->bad = K.hd->bad;
}
// tr: 0-2 the acceleration in this step, 3-5 the one of the next prediction, 6 the mass over the sum of the weights, 7-9 what is left of its own acceleration, 10 the energy of its motion that this takes away
__global__ void k_tie_sum(TieArg K)
{
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x, q = blockIdx.x;
  if (q >= min(K.hd->nl, K.most) || K.lt[q] != 2) return;
  const int i = K.who[q], na = K.nn[q];
  const double x = K.x[i], y = K.y[i], z = K.z[i], h = K.hp[i], h2 = h * h, uc = K.uc[q];
  double s[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  for (int k = lane; k < na; k += 32)
  {
    const size_t e = (size_t)q * TIEN + k;
    for (int m = 0; m < TIER; m++) K.rs[TIER * e + m] = 0;
    const int j = K.nb[e];
    if (K.sl[j] < 0 || K.u[j] < uc) continue;
    const double dx = x - K.x[j], dy = y - K.y[j], dz = z - K.z[j], r2 = dx * dx + dy * dy + dz * dz, w = K.am[j] * (1.0 - r2 / (4.0 * h2));
    s[0] = s[0] + w;
    s[1] = s[1] + w * K.vxo[j]; s[2] = s[2] + w * K.vyo[j]; s[3] = s[3] + w * K.vzo[j];
    s[4] = s[4] + w * K.ax[j]; s[5] = s[5] + w * K.ay[j]; s[6] = s[6] + w * K.az[j];
  }
#pragma unroll
  for (int w = 16; w > 0; w >>= 1)
#pragma unroll
    for (int m = 0; m < 7; m++) s[m] = s[m] + __shfl_down_sync(full, s[m], w);
  if (lane) return;
  const double sdt = K.dth + 0.5 * K.hd->dt, hs = 0.5 * sdt;
  const double a[3] = {K.ax[i], K.ay[i], K.az[i]}, vo[3] = {K.vxo[i], K.vyo[i], K.vzo[i]};
  double va[3] = {vo[0], vo[1], vo[2]}, aa[3] = {a[0], a[1], a[2]}, ex[3], rr[3], wm[3], c = 0.0, f = sdt * tie_rate(K, i);
  if (s[0] > 0.0)
  {
    c = K.am[i] / s[0];
    for (int m = 0; m < 3; m++) { va[m] = s[1 + m] / s[0]; aa[m] = s[4 + m] / s[0]; }
  }
  double fm = 0.0;
  f = 1.0 / (1.0 + f * f);
  for (int m = 0; m < 3; m++)
  {
    ex[m] = (((va[m] + sdt * aa[m]) + f * ((vo[m] - va[m]) + sdt * (a[m] - aa[m]))) - vo[m]) / sdt;
    rr[m] = s[0] > 0.0 ? a[m] - ex[m] : 0.0;
    wm[m] = (vo[m] + hs * ex[m]) - (va[m] + hs * aa[m]);
    fm = fmax(fm, fabs(c * rr[m]));
  }
  double *r = K.tr + TIEW * (size_t)q;
  for (int m = 0; m < 3; m++) { r[m] = ex[m]; r[3 + m] = aa[m] + f * (a[m] - aa[m]); r[7 + m] = rr[m]; }
  r[6] = c;
  r[10] = (rr[0] * wm[0] + rr[1] * wm[1]) + rr[2] * wm[2];
  atomicMax(&K.hd->fm[0], (unsigned long long)__double_as_longlong(fm));
  atomicMax(&K.hd->fm[1], (unsigned long long)__double_as_longlong(fabs(c * r[10])));
}
// (the first that gives something to a particle also gives it the place where that is added up: the one of its own neighbour in nb)
__global__ void k_tie_react(TieArg K)
{
  const int lane = threadIdx.x, q = blockIdx.x;
  if (q >= min(K.hd->nl, K.most) || K.lt[q] != 2) return;
  const int i = K.who[q], na = K.nn[q];
  double scal[2] = {0.0, 0.0};
  for (int m = 0; m < 2; m++)
  {
    const unsigned long long fb = K.hd->fm[m];
    if (!(__longlong_as_double((long long)fb) > 1.0e-290)) { if (m) break; return; }
    const int e2 = (int)((fb >> 52) & 0x7ff) - 1022;                                // (fm = f * 2**e2, f from 0.5 to 1)
    scal[m] = __longlong_as_double((long long)(1023 + 50 - e2) << 52);
    if (lane == 0) K.hd->rscal[m] = __longlong_as_double((long long)(1023 - 50 + e2) << 52);
  }
  const double x = K.x[i], y = K.y[i], z = K.z[i], h = K.hp[i], h2 = h * h, uc = K.uc[q], *r = K.tr + TIEW * (size_t)q, c = r[6];
  for (int k = lane; k < na; k += 32)
  {
    const int e = q * TIEN + k, j = K.nb[e];
    if (K.sl[j] < 0 || K.u[j] < uc) continue;
    const double dx = x - K.x[j], dy = y - K.y[j], dz = z - K.z[j], r2 = dx * dx + dy * dy + dz * dz, wq = 1.0 - r2 / (4.0 * h2);
    const int old = atomicCAS(&K.sl[j], 0, e + 1);
    const size_t p = TIER * (size_t)(old > 0 ? old - 1 : e);
    for (int m = 0; m < TIER; m++)
    {
      const double v = (c * wq) * r[7 + m];
      atomicAdd((unsigned long long *)&K.rs[p + m], (unsigned long long)(long long)(v * scal[m / 3] + copysign(0.5, v)));
    }
  }
}

FView g_tview;                          // the lists that the forces of this step were made from (gpu_sph_forces_)
struct TieState
{
  size_t cap = 0;
  int most = 0;
  int *sl = 0, *who = 0, *nb = 0, *nn = 0, *lt = 0;
  double *dti = 0, *uc = 0, *tr = 0;
  long long *rs = 0;
  TieHead *hd = 0, *hh = 0, *hhd = 0;
};
TieState g_tie;
void tie_queue(int n, cudaStream_t st)
{
  const IntArm &A = g_it.arm;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  TieState &T = g_tie;
  const int most = std::min(A.tie, (int)TIEMOST);
  if ((size_t)n > T.cap || most > T.most)
  {
    cudaStreamSynchronize(st);
    T.cap = 0;
    T.most = 0;
    dfree(T.sl); dfree(T.who); dfree(T.nb); dfree(T.nn); dfree(T.lt); dfree(T.dti); dfree(T.uc); dfree(T.tr); dfree(T.rs);
    dmalloc(T.sl, g_it.cap);
    dmalloc(T.who, most); dmalloc(T.nn, most); dmalloc(T.lt, most); dmalloc(T.dti, most); dmalloc(T.uc, most); dmalloc(T.tr, TIEW * (size_t)most);
    dmalloc(T.nb, TIEN * (size_t)most); dmalloc(T.rs, TIER * TIEN * (size_t)most);
    if (!T.hd)
    {
      dmalloc(T.hd, 1);
      CK(cudaMemsetAsync(T.hd, 0, sizeof(TieHead), st));
      CK(cudaHostAlloc((void **)&T.hh, sizeof(TieHead), cudaHostAllocMapped | cudaHostAllocPortable));
      CK(cudaHostGetDevicePointer((void **)&T.hhd, T.hh, 0));
    }
    T.cap = g_it.cap;
    T.most = most;
  }
  CK(cudaMemsetAsync(T.sl, 0, (size_t)n * sizeof(int), st));
  TieArg K;
  memset(&K, 0, sizeof K);
  K.n = n; K.sch = g_tview.sch; K.lcap = g_tview.lcap; K.places = g_tview.both ? 1 : 0; K.most = most;
  K.c1 = A.cn[0]; K.c3 = A.cn[2]; K.light = A.tielight; K.dth = A.dth;
  K.fw = g_it.dfw;
  K.x = d.x; K.y = d.y; K.z = d.z; K.vx = f.vx; K.vy = f.vy; K.vz = f.vz; K.vxo = g_it.vxo; K.vyo = g_it.vyo; K.vzo = g_it.vzo;
  K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz; K.ud = g_it.udot; K.u = d.u; K.uij = g_it.uij; K.hp = d.hp; K.am = d.am;
  K.sout = g_tview.sout; K.inv = g_tview.inv; K.list = g_tview.list;
  K.ddt = g_it.ddt; K.hd = T.hd; K.hh = T.hhd;
  K.sl = T.sl; K.who = T.who; K.nb = T.nb; K.nn = T.nn; K.lt = T.lt; K.dti = T.dti; K.uc = T.uc; K.tr = T.tr; K.rs = T.rs;
  k_tie_hist<<<nblocks(n, TIEB * TIEP), TIEB, 0, st>>>(K);
  k_tie_edge<<<1, TIEB, 0, st>>>(K);
  k_tie_list<<<nblocks(n, 256 * TIEP), 256, 0, st>>>(K);
  k_tie_light<<<most, 32, 0, st>>>(K);
  k_tie_dt<<<1, 256, 0, st>>>(K);
  k_tie_sum<<<most, 32, 0, st>>>(K);
  k_tie_react<<<most, 32, 0, st>>>(K);
  CK(cudaGetLastError());
  g_it.tieq = true;
}

// ---------------------------------------------------------------------------------------------------- the few particles with the shortest limits make steps of their own
// (nfew in sph.input.)  fewstep.f90 says what it is for and has the formulas (few_kick, few_inner, few_over).  F: the particles whose own limit is below the long step dtl, at most nfew of them, and
// those that come near to one whose limit is far below it.
// Every pair with one of them in it goes from x(n) to x(n+1) in short steps, both sides of it; all the rest makes the usual step, with dtl.
// At the end of a step (few_queue, behind k_end_last): the sums of the pairs of the F of the interval that ends, with the forces of x(n) (po); who makes short steps in the next one; the particles that
// may come near them in it (the cluster, in the order of the curve, F too); for each of F the list of these; the sums of its pairs at x(n) (pn).
// With the step that the CPU has agreed to (int_launch): what k_int_step adds to the acceleration and to du/dt of the particles that are in such pairs (fs, co); then the short steps, two kernels for each
// (k_few_move, k_few_pair); then k_few_end puts the particles of the cluster where k_int_step has put the others.
// The rest of the force on a particle of the cluster (the gravity and the pairs without F) is constant in the short steps, as it is at x(n), and what it has changed by comes at x(n+1).  Given at once at x(n)
// instead, it makes these particles swing against the pairs of F in each long step (in a star at rest the two are equal and opposite), and the viscosity takes energy from that.
// The terms are in single precision, as those of k_rsum; what a particle of F gives to the others goes to sums in fixed point, which do not depend on the order: the same run gives the same bits.
enum { FEWL = 2048, FEWLM = 384, FEWS = 512, FEWIT = 128, FEWSC = 1024, FEWN = 19, FEWCNT = 16, FEWG = 14, FEWC = 8 };      // the most entries of a list, the room for the mean of them; those of it that are near at a time; the most short steps; the threads of k_few_scan; the numbers of a particle in s, in lg, in co
constexpr float FEWNB = 4.0f, FEWCS = 1.0f;      // (few_near of few_mod; how much of a swing a step may be, see k_few_lim)
constexpr double FEWGAIN = 1.2;                  // (few_gain)
constexpr float FEWR = 2.3f, FEWH = 1.15f;      // (a pair is in the lists up to FEWR times the larger h, and what the two can come nearer in dtl; the h of F may grow by FEWH in it)
struct FewHead
{
  double dtmin, dtl, dt, wm;      // the shortest limit; the long step, 0 without; the step; wm: one over the longest short step for the largest om
  int nf, nc, nv;                 // F, the cluster; how many limits are below dtl/FEWNB
  int bad, go, m0;                // the lists had no room; there are to be short steps; how many the shortest limit asks for
  unsigned om;                    // the largest sum of squares of k_few_lim whose swing dtmin is too long for
  int li;                         // how much of the room of the lists is taken
};
struct FewT { double tau, d; int done, n, forced, pad; };      // after a short step: the time since x(n), its length; how many there have been
struct FewArg
{
  FView V;                                   // as the forces of this step were made
  int n, nw, most, room;
  int nf, nc;                                // -1: only the device knows them (hd)
  int led;                                   // 1: the numbers of hd are to be used (the CPU has not seen them yet, see int_early_launch)
  int kq, m0, base;                          // the short steps that are queued, those that the shortest limit asks for; where the particles of the interval before have their places in co
  double dt, dth, cour, wm;
  float c1, c3, nnopt;
  FewHead *hd, *hh;
  unsigned *fm, *cm;                         // a bit for each place of the curve: is it in F, in the cluster
  int *vp;                                   // the places of those with a limit below dtl/FEWNB
  long long *rf;                             // those around F: what F gives to their density and to their Omega, over those of x(n), in fixed point; the same at x(n); the factors of the kernel's sums
  float *r0, *rc;
  int *fbas, *cbas, *fp, *cp;                // how many there are before each word of 32 places; the places
  float4 *cs, *bs;                           // the boxes of 32 of the boxes of the cluster, and of those of F
  float4 *fa, *fb, *cb, *ca;                 // the particles of F for the search (2 each) and the boxes of 32 of them (4 each); the boxes of the cluster; its particles: x y z h
  int *lo, lroom;                            // where the list of each of F begins in li, the size of li
  int *ci, *cf, *fc, *ln, *li;               // the cluster: the particle, its number in F (-1); F: the place in the cluster, the length of the list, the list (twice the place in the cluster, plus 1 if in F)
  double *tl;                                // the last short step of the interval
  float4 *row, *raw;                         // what the pairs read of a particle, as FView::pq; the sums of F, as FView::raw
  long long *fix;                            // what F gives to the others: 4 sums of 2 words
  double *p, *co, *s;                        // the sums of the pairs of F at x(n); the corrections for k_int_step; x y z, v, u, the acceleration and du/dt of the last evaluation, the predicted u, the
                                             // work of the constant force of the pairs without F so far, less what the heat of x(n) stands for
  double *lg, *lgn;                          // what the pairs without F give at x(n), the gravity, the velocities that the first were made with, their du/dt, how fast the gravity changed in the interval before,
                                             // that work in the whole interval; (k_few_corr, old=1) lgn: that of the interval that begins
  const double *mv[3], *mg[3], *vs[3];       // (few_begin) the sums of all the pairs at x(n), as IntK has them, and the velocities they were made with
  int *fs;
  float *hf, *hc, *dv;                       // F: h now, the largest that it may have, div v
  double *dv0;                               // the same as the forces of x(n) gave it, which the CPU may want when k_few_end has written over it (keep_bring)
  unsigned *lim;
  FewT *T;
  const float4 *cubg, *cubw;
  const double *rmu;
  EosPar eos;
  const double *u;
  const double *bb, *x, *y, *z, *ax, *ay, *az, *ud, *am;
  double *o[11], *fu, *hp, *divv, *box;
  D4 *pos, *vel;
  int *cnt;                                  // V.nlarge of these kernels; [8]: how often u was at its rule in a short step; [9]: how many numbers were not finite
  int *hs;                                   // (the host's) of the interval: the short steps, whether they were forced to end, cnt[8], whether the end was reached, cnt[9]
};

// may a particle of the one box and one of the other be a pair in a time dt?  (As few_box leaves them: the corners, the largest h, the corners of the box of the velocities)
__device__ __forceinline__ bool few_near(const float4 *a, const float4 *b, float dt)
{
  const float dx = fmaxf(fmaxf(b[0].x - a[1].x, a[0].x - b[1].x), 0.0f), dy = fmaxf(fmaxf(b[0].y - a[1].y, a[0].y - b[1].y), 0.0f), dz = fmaxf(fmaxf(b[0].z - a[1].z, a[0].z - b[1].z), 0.0f);
  const float ux = fmaxf(a[3].x - b[2].x, b[3].x - a[2].x), uy = fmaxf(a[3].y - b[2].y, b[3].y - a[2].y), uz = fmaxf(a[3].z - b[2].z, b[3].z - a[2].z);
  const float R = FEWR * fmaxf(a[0].w, b[0].w) + sqrtf(fmaf(ux, ux, fmaf(uy, uy, uz * uz))) * dt;
  return fmaf(dx, dx, fmaf(dy, dy, dz * dz)) <= (R * R) * 1.00001f;
}
__device__ __forceinline__ bool few_pair_near(const float4 &a, const float4 &u, const float4 &b, const float4 &w, float dt)
{
  const float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z, ux = u.x - w.x, uy = u.y - w.y, uz = u.z - w.z;
  const float R = FEWR * fmaxf(a.w, b.w) + sqrtf(fmaf(ux, ux, fmaf(uy, uy, uz * uz))) * dt;
  return fmaf(dx, dx, fmaf(dy, dy, dz * dz)) < R * R;
}

// do the two come so near to each other in the time dt, if they go on as they are, that one is in the kernel of the other?
__device__ __forceinline__ bool few_pair_meet(const float4 &a, const float4 &u, const float4 &b, const float4 &w, float dt)
{
  const float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z, ux = u.x - w.x, uy = u.y - w.y, uz = u.z - w.z;
  const float s = fminf(dt, fmaxf(0.0f, -fmaf(dx, ux, fmaf(dy, uy, dz * uz)) / fmaxf(fmaf(ux, ux, fmaf(uy, uy, uz * uz)), 1.0e-30f)));
  const float ex = fmaf(s, ux, dx), ey = fmaf(s, uy, dy), ez = fmaf(s, uz, dz), h = fmaxf(a.w, b.w);
  return fmaf(ex, ex, fmaf(ey, ey, ez * ez)) < 4.0f * (h * h);
}

// The limits with one more: FEWCS over the frequency with which a particle swings among its neighbours if they stay where they are, the fourth root of the sum of squares (within 0.8 to 1.2 of it).  The
// limit of a particle has its own pressure and kernel in it, not those of its neighbours, and a long step above 2 over that frequency makes the swing grow in every step
// (in place; top: no long step is longer than that many times the shortest limit, and what swings slower changes nothing)
__global__ void k_few_lim(int n, const SphOut *sout, float *fw, const float *stf, const unsigned long long *stu, float stt, const double *ddt, float top, unsigned *om)
{
  const int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= n) return;
  const float e = stf[o] + (stu[o] ? (float)stu[o] / (4096.0f * (stt * stt)) : 0.0f), d = (float)*ddt * 1.001f, m = FEWCS / (1.1f * top * d);
  if (!(e > (m * m) * (m * m))) return;
  const int i = sout[o].idx;
  const float f = fw[i];
  if (f == 0.0f) return;
  const float w = FEWCS / sqrtf(sqrtf(e)), v = fminf(f, fmaxf(w, d));
  if (w < d) atomicMax(om, __float_as_uint(e));
  if (v != f) fw[i] = v;
}
// the long step: the limit below which there are at most `most` particles (the lower edge of the bin of k_tie_hist that has too many), or ratio times the shortest one; 0 if it is not worth it.
// There are to be at most nvmax limits below dtl/FEWNB (k_few_cluster<true> adds those around these)
__global__ void k_few_edge(TieArg K, int most, double ratio, int nvmax, FewHead *H)
{
  __shared__ int S[TIEB];
  const int t = threadIdx.x;
  S[t] = K.hd->k[t];
  K.hd->k[t] = 0;
  __syncthreads();
  if (t) return;
  const double dtmin = *K.ddt;
  double dtl = 0.0;
  if (dtmin > 0.0)
  {
    const int b0 = tie_bin(dtmin);
    int m = 0, b = 0, v = 0, e = 0;
    for (; b < TIEB && m + S[b] <= most; b++) m += S[b];
    if (m > 0) dtl = fmin(tie_edge(b0 + b), ratio * dtmin);
    for (; e < TIEB && v + S[e] <= nvmax; e++) v += S[e];
    dtl = fmin(dtl, (double)FEWNB * tie_edge(b0 + e));
    if (!(dtl > FEWGAIN * dtmin)) dtl = 0.0;
  }
  K.hd->ns = 0;
  H->dtmin = dtmin; H->dtl = dtl;
  H->nf = H->nc = H->bad = H->nv = H->li = 0;
}
// (vp: the places of those whose limit is below dtl/FEWNB, in any order; there is room for `room` of them)
__global__ void k_few_mark(TieArg K, FewHead *H, unsigned *fm, int *vp, int room)
{
  const double dtl = H->dtl;
  if (!(dtl > 0.0)) return;
  // (a hair less than the quarter: where the step is four times the shortest limit, as it often is, the particle that has this one is not to be there or not by the last bit of a number)
  const double far = dtl / FEWNB * (1.0 - 1.0e-9);
  const float thr = (float)dtl * 1.00001f, low = (float)dtl * 0.99999f, fthr = (float)far * 1.00001f, flow = (float)far * 0.99999f;
  for (int k = 0; k < TIEP; k++)
  {
    const int i = (blockIdx.x * TIEP + k) * blockDim.x + threadIdx.x;
    if (i >= K.n) break;
    const float f = K.fw[i];
    if (!(f < thr)) continue;
    if ((f == 0.0f || !(f < low)) && !(tie_limit(K, i) < dtl)) continue;
    const int p = K.inv[i];
    atomicOr(fm + (p >> 5), 1u << (p & 31));
    if (f < fthr && ((f != 0.0f && f < flow) || tie_limit(K, i) < far))
    {
      const int a = atomicAdd(&H->nv, 1);
      if (a < room) vp[a] = p;
    }
  }
}
// how many bits there are before each word, and in all
// (four words at a time: the masks have a multiple of four, see few_words)
__device__ __forceinline__ int few_pop(const uint4 &u) { return __popc(u.x) + __popc(u.y) + __popc(u.z) + __popc(u.w); }
__global__ void k_few_scan(int nw, const unsigned *mask, int *base, int *total)
{
  __shared__ int S[2][FEWSC];
  const int t = threadIdx.x, n4 = (nw + 3) >> 2, w0 = (int)((long long)n4 * t / FEWSC), w1 = (int)((long long)n4 * (t + 1) / FEWSC);
  const uint4 *M = (const uint4 *)mask;
  int m = 0, a = 0;
  for (int w = w0; w < w1; w++) m += few_pop(M[w]);
  S[0][t] = m;
  __syncthreads();
  for (int o = 1; o < FEWSC; o <<= 1)
  {
    S[1 - a][t] = S[a][t] + (t >= o ? S[a][t - o] : 0);
    __syncthreads();
    a = 1 - a;
  }
  int b = t ? S[a][t - 1] : 0;
  for (int w = w0; w < w1; w++)
  {
    const uint4 u = M[w];
    const int x = __popc(u.x), y = x + __popc(u.y), z = y + __popc(u.z);
    ((int4 *)base)[w] = make_int4(b, b + x, b + y, b + z);
    b += z + __popc(u.w);
  }
  if (t == FEWSC - 1) *total = b;
}
__global__ void k_few_pick(int nw, const unsigned *mask, const int *base, int room, int *pl)
{
  const int w = blockIdx.x * blockDim.x + threadIdx.x;
  if (w >= nw) return;
  unsigned m = mask[w];
  if (!m) return;
  for (int k = base[w]; m && k < room; k++) { pl[k] = 32 * w + __ffs(m) - 1; m &= m - 1; }
}
// NB: those whose limit is far below the step, for k_few_cluster<true>
template <bool NB>
__global__ void k_few_fbox(FewArg K)
{
  const int k = blockIdx.x * blockDim.x + threadIdx.x, nf = min(NB ? K.hd->nv : K.hd->nf, K.most);
  if ((k & ~31) >= nf) return;
  const int p = (NB ? K.vp : K.fp)[min(k, nf - 1)];
  const float4 a = K.V.pq[4 * p], b = K.V.pq[4 * p + 1], v = K.V.pq[4 * p + 2];
  const float h = (K.V.an ? 0.5f : 0.5f * NCUB) / b.w;
  if (k < nf) { K.fa[2 * k] = make_float4(a.x, a.y, a.z, h); K.fa[2 * k + 1] = make_float4(v.x, v.y, v.z, 0.0f); }
  few_box(a.x, a.y, a.z, h, v.x, v.y, v.z, K.fb + 4 * (k >> 5));
}
// the places of the curve that may be in a pair with F: a warp for each word of 32 places.  NB, before that: those that come near to one with a limit far below the step are in F too.  (The steps of two
// particles that act on each other are not to differ by much, Saitoh and Makino 2009: a factor of 4.  Around F the density, the smoothing length and the factors of a particle stay those of x(n))
template <bool NB>
__global__ void k_few_cluster(FewArg K)
{
  __shared__ float4 S[8][64];
  const unsigned full = 0xffffffffu;
  const int wl = threadIdx.x >> 5, lane = threadIdx.x & 31, w = blockIdx.x * (blockDim.x >> 5) + wl, nf = min(NB ? K.hd->nv : K.hd->nf, K.most), ng = (nf + 31) >> 5;
  if (w >= K.nw || nf == 0) return;
  const float dt = (float)K.hd->dtl * 1.00001f;
  float4 B[4];
#pragma unroll
  for (int q = 0; q < 4; q++) B[q] = K.V.wb[4 * w + q];
  const int p = min(32 * w + lane, K.n - 1);
  float4 a = make_float4(0.0f, 0.0f, 0.0f, 0.0f), u = a;
  bool have = false, in = false;
  float4 *F = S[wl];
  const int gs = (ng + 31) >> 5;
  for (int s0 = 0; s0 < gs; s0 += 32)
  {
    bool nears = false;
    if (s0 + lane < gs) nears = few_near(B, K.bs + 4 * (s0 + lane), dt);
    unsigned sm = __ballot_sync(full, nears);
    while (sm)
    {
      const int g0 = 32 * (s0 + __ffs(sm) - 1), g = g0 + lane;
      sm &= sm - 1;
      bool near = false;
      if (g < ng) near = few_near(B, K.fb + 4 * g, dt);
      unsigned b = __ballot_sync(full, near);
      while (b)
      {
        const int gg = g0 + __ffs(b) - 1, k = 32 * gg + lane, m = min(32, nf - 32 * gg);
        b &= b - 1;
        if (!have)
        {
          const float4 r = K.V.pq[4 * p], s = K.V.pq[4 * p + 1];
          a = make_float4(r.x, r.y, r.z, (K.V.an ? 0.5f : 0.5f * NCUB) / s.w);
          u = K.V.pq[4 * p + 2];
          have = true;
        }
        // (a box in the outskirts is near to all those of F: most of its particles are not)
        const float4 A[4] = {a, a, u, u};
        const bool look = !in && few_near(A, K.fb + 4 * gg, dt);
        if (!__any_sync(full, look)) continue;
        if (k < nf) { F[lane] = K.fa[2 * k]; F[32 + lane] = K.fa[2 * k + 1]; }
        __syncwarp();
        if (look) for (int q = 0; q < m && !in; q++) in = NB ? few_pair_meet(a, u, F[q], F[32 + q], dt) : few_pair_near(a, u, F[q], F[32 + q], dt);
        __syncwarp();
        if (__all_sync(full, in)) { b = 0; sm = 0; s0 = gs; }
      }
    }
  }
  const unsigned m = __ballot_sync(full, in && 32 * w + lane < K.n);
  if (lane == 0 && m) { if (NB) K.fm[w] |= m; else K.cm[w] = m; }
}
// the rows of the particles of a cluster at x(n).  old=1: that of the interval before, whose particles have other places now
__global__ void k_few_rows(FewArg K, int old)
{
  const int c = blockIdx.x * blockDim.x + threadIdx.x, nc = old ? K.nc : min(K.hd->nc, K.room);
  if ((c & ~31) >= nc) return;
  const bool ok = c < nc;
  const int q = min(c, nc - 1), i = old ? K.ci[q] : K.V.sout[K.cp[q]].idx, p = old ? K.V.inv[i] : K.cp[q];
  const float4 a = K.V.pq[4 * p], b = K.V.pq[4 * p + 1], v = K.V.pq[4 * p + 2], e = K.V.pq[4 * p + 3];
  if (ok)
  {
    K.row[4 * c] = a; K.row[4 * c + 1] = b; K.row[4 * c + 2] = v; K.row[4 * c + 3] = make_float4(e.x, 0.0f, e.z, e.w);      // (the part of the gravity goes with the gravity)
#pragma unroll
    for (int m = 0; m < 4; m++) ((longlong2 *)K.fix)[4 * (size_t)c + m] = make_longlong2(0, 0);
  }
  if (old) return;
  const float h = (K.V.an ? 0.5f : 0.5f * NCUB) / b.w;
  if (ok)
  {
    const unsigned m = K.fm[p >> 5], bit = 1u << (p & 31);
    const int k = (m & bit) ? K.fbas[p >> 5] + __popc(m & (bit - 1u)) : -1;
    K.ci[c] = i; K.cf[c] = k;
    K.ca[c] = make_float4(a.x, a.y, a.z, h);
    // (F can have more particles than there is room for, with those that k_few_cluster<true> adds: k_few_head finds it, and the step is a usual one)
    if (k >= 0 && k < K.most) { K.fc[k] = c; K.hf[k] = h; K.hc[k] = FEWH * h; K.dv[k] = flt_rn(K.divv[i]); }
    double *s = K.s + FEWN * (size_t)c;
    s[0] = K.x[i]; s[1] = K.y[i]; s[2] = K.z[i];
    s[13] = K.u[i]; s[14] = v.w; s[15] = e.x; s[16] = e.z; s[18] = e.w;
    const float rc = (float)((K.V.an ? C4N : 1.0) / (K.V.sout[p].rho * (((double)h * h) * h)));
    const float o0 = flt_rn(K.V.sout[p].om0) * h;
    K.rc[2 * c] = rc;
    K.rc[2 * c + 1] = fabsf(o0) < (float)OM0_LEAST ? 0.0f : (K.V.an ? 8.0f : 1.0f) / o0;
    s[17] = (a.w * (K.V.an ? c4_w<float>(0.0f) : K.cubw[0].x)) * rc;
  }
  few_box(a.x, a.y, a.z, h, v.x, v.y, v.z, K.cb + 4 * (c >> 5));
}
// the boxes of 32 of those boxes; F=1, 2: of those of F (k_few_fbox<false>, <true>)
__global__ void k_few_super(FewArg K, int F)
{
  const int g = blockIdx.x * blockDim.x + threadIdx.x, nc = F ? min(F == 2 ? K.hd->nv : K.hd->nf, K.most) : min(K.hd->nc, K.room), nb = (nc + 31) >> 5;
  if ((g & ~31) >= nb) return;
  float4 b[4];
#pragma unroll
  for (int q = 0; q < 4; q++) b[q] = (F ? K.fb : K.cb)[4 * min(g, nb - 1) + q];
  few_box(b[0].x, b[0].y, b[0].z, b[0].w, b[2].x, b[2].y, b[2].z, (F ? K.bs : K.cs) + 4 * (g >> 5), b[1].x, b[1].y, b[1].z, b[3].x, b[3].y, b[3].z);
}
// for each of F its list, in the order of the curve
__global__ void k_few_list(FewArg K)
{
  __shared__ int S[FEWL];
  const unsigned full = 0xffffffffu;
  const int k = blockIdx.x, lane = threadIdx.x, nf = min(K.hd->nf, K.most), nc = K.hd->nc, nb = (nc + 31) >> 5;
  if (k >= nf || nc > K.room) return;
  const unsigned below = (1u << lane) - 1u;
  const float dt = (float)K.hd->dtl * 1.00001f;
  const int ck = K.fc[k];
  const float4 a = K.ca[ck], u = K.row[4 * ck + 2], A[4] = {a, a, u, u};
  int m = 0;
  const int ns = (nb + 31) >> 5;
  for (int s0 = 0; s0 < ns; s0 += 32)
  {
    const int s = s0 + lane;
    bool nears = false;
    if (s < ns) nears = few_near(A, K.cs + 4 * s, dt);
    unsigned bs = __ballot_sync(full, nears);
    while (bs)
    {
      const int g0 = 32 * (s0 + __ffs(bs) - 1), g = g0 + lane;
      bs &= bs - 1;
      bool near = false;
      if (g < nb) near = few_near(A, K.cb + 4 * g, dt);
      unsigned b = __ballot_sync(full, near);
      while (b)
      {
        const int c = 32 * (g0 + __ffs(b) - 1) + lane;
        b &= b - 1;
        bool in = false;
        if (c < nc) in = few_pair_near(a, u, K.ca[c], K.row[4 * c + 2], dt);
        const unsigned q = __ballot_sync(full, in);
        const int e = m + __popc(q & below);
        if (in && e < FEWL) S[e] = c << 1 | (K.cf[c] >= 0 ? 1 : 0);
        m += __popc(q);
      }
    }
  }
  __syncwarp();
  // (they lie in the order in which the blocks come here, which changes nothing)
  const int len = min(m, (int)FEWL);
  int o = 0;
  if (lane == 0)
  {
    o = atomicAdd(&K.hd->li, len);
    K.ln[k] = len; K.lo[k] = o;
    if (m > FEWL || o + len > K.lroom) K.hd->bad = 1;
  }
  o = __shfl_sync(full, o, 0);
  if (o + len <= K.lroom) for (int e = lane; e < len; e += 32) K.li[o + e] = S[e];
}
__global__ void k_few_head(FewArg K)
{
  FewHead H = *K.hd;
  if (H.nc > K.room || H.nf > K.most || H.nv > K.most) H.bad = 1;
  H.go = !H.bad && H.nf > 0 && H.nc > 0 && H.dtl > 0.0 ? 1 : 0;
  H.wm = H.om ? sqrt(sqrt((double)__uint_as_float(H.om))) / FEWCS : 0.0;
  H.om = 0;
  H.m0 = H.go ? min(max((int)ceil(H.dtl / (K.cour * H.dtmin)), (int)ceil(H.dtl * H.wm)), FEWIT / 2 - 4) : 0;
  H.dt = H.go ? H.dtl : H.dtmin;
  *K.hd = H;
  *K.hh = H;
}

// The pairs of a particle k of F.  GO=false: at x(n), with the rows of the forces of this step.  GO=true: at the places of the short step number it: its smoothing length, its density and pressure, div v and
// curl v, as k_solve_sg and k_rpack make them; and its limit.  Its own term in each pair, and that of the other particle where that is not in F (its smoothing length, density, pressure and factors stay
// those of x(n)); the reaction of both on the other particle, and the heat of its term, to fix
struct FewSh { float4 d[FEWS]; int j[FEWS]; };      // dx dy dz and the mass
template <bool AN, bool GO>
__global__ void k_few_pair(FewArg K, int it)
{
  __shared__ FewSh S;
  const FView &V = K.V;
  const unsigned full = 0xffffffffu;
  const int lane = threadIdx.x, k = blockIdx.x;
  const unsigned below = (1u << lane) - 1u;
  constexpr float YE = AN ? 1.0f : (float)NCUB, XU = AN ? 0.5f : 0.5f * NCUB;
  int nf = K.nf;
  if (GO) { if (K.T[it].done) return; }
  else if (nf < 0) nf = K.hd->bad ? 0 : min(K.hd->nf, K.most);
  if (k >= nf) return;
  const int ck = K.fc[k], nl = K.ln[k], *li = K.li + K.lo[k];
  const float4 a = K.row[4 * ck], b = K.row[4 * ck + 1], v = K.row[4 * ck + 2];
  float4 c = K.row[4 * ck + 3];
  float xu = b.w, p5 = v.w, h = XU / xu, rho = 0.0f, uij = 0.0f, dvv = 0.0f;
  const float hc = GO ? K.hc[k] : h, rm = (4.00004f * hc) * hc;
  // the particles that are near enough
  int m = 0;
  for (int r = 0; r < nl; r += 32)
  {
    const int e = r + lane;
    const bool ok = e < nl;
    const int q = li[ok ? e : nl - 1], j = q >> 1;
    const float4 x = K.row[4 * j], y = K.row[4 * j + 1];
    const float dx = (a.x - x.x) + (b.x - y.x), dy = (a.y - x.y) + (b.y - y.y), dz = (a.z - x.z) + (b.z - y.z), r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
    const bool in = ok && (r2 < rm || ((q & 1) == 0 && (r2 * y.w) * y.w < YE * YE));
    const unsigned u = __ballot_sync(full, in);
    const int z = m + __popc(u & below);
    if (in && z < FEWS)
    {
      S.d[z] = make_float4(dx, dy, dz, x.w);
      S.j[z] = q;
    }
    m += __popc(u);
  }
  __syncwarp();
  // (more than there is room for: the list is read as it is, and each loop leaves out those that are too far)
  const bool all = m > FEWS;
  if (all) m = nl;
  const auto near = [&](int e, float4 &x, int &q)
  {
    if (!all) { x = S.d[e]; q = S.j[e]; return; }
    q = li[e];
    const float4 p = K.row[4 * (q >> 1)], y = K.row[4 * (q >> 1) + 1];
    x = make_float4((a.x - p.x) + (b.x - y.x), (a.y - p.y) + (b.y - y.y), (a.z - p.z) + (b.z - y.z), p.w);
  };
  if (GO)
  {
    // the smoothing length
    h = fminf(h = K.hf[k] * (1.0f + fminf(fmaxf(K.dv[k] * (float)K.T[it].d * (1.0f / 3.0f), -0.1f), 0.1f)), hc);
    for (int q = 0; q < 12; q++)
    {
      const float y = XU / h, r2m = 4.0f * (h * h);
      float wn = 0.0f, om = 0.0f;
      for (int e = lane; e < m; e += 32)
      {
        float4 x;
        int q0;
        near(e, x, q0);
        const float d = fmaf(x.x, x.x, fmaf(x.y, x.y, x.z * x.z));
        if (!(d < r2m)) continue;
        if (AN)
        {
          const float t = sqrt_a(d) * y;
          float s, w;
          g1_st<float>(t, s, w);
          wn += g1_g<float>(s, w); om += t * g1_d<float>(s, w);
        }
        else
        {
          const float t = fminf(sqrt_a(d) * y, NCUB - 0.00002f);
          const int i0 = (int)t;
          wn += cubic_f(K.cubg[2 * i0], t - (float)i0); om -= cubic_f(K.cubg[2 * i0 + 1], t - (float)i0);
        }
      }
#pragma unroll
      for (int o = 16; o > 0; o >>= 1) { wn += __shfl_xor_sync(full, wn, o); om += __shfl_xor_sync(full, om, o); }
      if (AN) om *= 8.0f;
      float hn = om > 1.0e-6f ? h - (wn - K.nnopt) * h / om : wn < K.nnopt ? 1.1f * h : 0.95f * h;
      hn = fminf(fminf(fmaxf(hn, 0.8f * h), 1.2f * h), hc);
      const bool end = fabsf(hn - h) <= 1.0e-6f * h;
      h = hn;
      if (end) break;
    }
    // the sums at that smoothing length
    xu = XU / h;
    const float r2m = 4.0f * (h * h), h2 = h * h, ih = 1.0f / h, ih5 = ((ih * ih) * (ih * ih)) * ih, hs = V.P.nav3 ? 1.0f : h;
    float og = 0.0f, ow = 0.0f, W[4] = {0.0f, 0.0f, 0.0f, 0.0f}, wm = 0.0f;
    for (int e = lane; e < m; e += 32)
    {
      float4 x;
      int q0;
      near(e, x, q0);
      const float d = fmaf(x.x, x.x, fmaf(x.y, x.y, x.z * x.z));
      if (!(d < r2m)) continue;
      const float r = sqrt_a(d);
      float w5;
      if (AN)
      {
        const float t = r * xu, p = 1.0f - t, p2 = p * p, m5 = x.w * ((p2 * p2) * p), m6 = m5 * p;
        float s, w;
        g1_st<float>(t, s, w);
        rho = fmaf(m6, c4_w<float>(t), rho); og = fmaf(m5, c4_h<float>(t), og); ow += t * g1_d<float>(s, w);
        w5 = m5 * fmaf(5.0f, t, 1.0f);
      }
      else
      {
        const float t = fminf(r * xu, NCUB - 0.00002f);
        const int i0 = (int)t;
        const float f = t - (float)i0;
        rho += x.w * cubic_f(K.cubw[3 * i0], f); og += x.w * cubic_f(K.cubw[3 * i0 + 1], f); ow -= cubic_f(K.cubg[2 * i0 + 1], f);
        w5 = x.w * cubic_f(V.cub[2 * i0], f);
      }
      // (as own_pair)
      const float4 vj = K.row[4 * (q0 >> 1) + 2];
      const float ux = v.x - vj.x, uy = v.y - vj.y, uz = v.z - vj.z, dv = fmaf(x.x, ux, fmaf(x.y, uy, x.z * uz));
      W[0] = fmaf(w5, fmaf(x.z, uy, -(x.y * uz)), W[0]);
      W[1] = fmaf(w5, fmaf(x.x, uz, -(x.z * ux)), W[1]);
      W[2] = fmaf(w5, fmaf(x.y, ux, -(x.x * uy)), W[2]);
      W[3] = fmaf(-w5, dv, W[3]);
      if (dv < 0.0f && d > 0.0f) wm = fminf(wm, dv * rcp_a(V.P.nav3 ? r : d));
    }
#pragma unroll
    for (int o = 16; o > 0; o >>= 1)
    {
      rho += __shfl_xor_sync(full, rho, o); og += __shfl_xor_sync(full, og, o); ow += __shfl_xor_sync(full, ow, o);
#pragma unroll
      for (int q = 0; q < 4; q++) W[q] += __shfl_xor_sync(full, W[q], o);
      wm = fminf(wm, __shfl_xor_sync(full, wm, o));
    }
    if (AN) { rho *= (float)C4N; og *= (float)C4H; ow *= 8.0f; }
    rho = rho / (h * h2);
    const float g = ow / h, om0 = g == 0.0f ? 1.0e-4f : g;
    og = g == 0.0f ? 0.0f : og / (h2 * h2);
    float por2 = 0.0f;
    if (lane == 0)
    {
      double p2, t;
      eos_quick(K.eos, dbl_of(rho), K.s[FEWN * (size_t)ck + 11], K.rmu[K.ci[ck]], p2, t);
      por2 = flt_rn(p2);
    }
    por2 = __shfl_sync(full, por2, 0);
    // (as k_rpack)
    const float4 w = own_end<AN>(W, wm);
    const float qd = fabsf(om0 * h) < (float)OM0_LEAST ? 0.0f : 1.0f / (om0 * h2), ir = rho > 0.0f ? ih5 / rho : 0.0f, curl = w.x * ir, umin = hs * w.z;
    dvv = w.y * ir;
    float f1 = 0.0f, f2 = 0.0f;
    if (umin < 0.0f)
    {
      const float ci = sqrtf(((float)V.P.gam * por2) * rho);
      const float fc = fabsf(dvv) / ((fabsf(dvv) + curl) + (0.00001f * ci) * ih) / ci;
      f1 = (0.5f * por2) * ((float)V.P.alpha1 * fc);
      f2 = (0.5f * por2) * ((float)V.P.beta1 * (fc * fc));
    }
    const float cd = AN ? (float)C4D : 1.0f, cg = AN ? -4.0f * h : 1.0f, uv = (por2 + (f1 * umin + f2 * (umin * umin))) * rho;
    p5 = cd * (por2 * ih5);
    c = make_float4(cg * ((og * qd) * por2), 0.0f, cd * ((f1 * hs) * ih5), cd * ((f2 * (hs * hs)) * ih5));
    uij = uv > 0.0f ? uv * steep2f(V.P, h, og, rho) : 0.0f;
  }
  // the forces (as rsum_pair)
  KSum T[4];
#pragma unroll
  for (int u = 0; u < 4; u++) T[u].s = T[u].c = 0.0f;
  const float im = 1.0f / a.w;
  for (int e = lane; e < m; e += 32)
  {
    float4 x;
    int q;
    near(e, x, q);
    const int j = q >> 1;
    if (j == ck) continue;
    const float4 vj = K.row[4 * j + 2];
    const float r2 = fmaf(x.x, x.x, fmaf(x.y, x.y, x.z * x.z)), ir = AN ? rsqrt_a(fmaxf(r2, 1.0e-30f)) : 0.0f, r = AN ? r2 * ir : sqrt_a(r2);
    const float ux = v.x - vj.x, uy = v.y - vj.y, uz = v.z - vj.z, dv = fmaf(x.x, ux, fmaf(x.y, uy, x.z * uz));
    const float w = dv < 0.0f && r2 > 0.0f ? (AN ? dv * (V.P.nav3 ? ir : ir * ir) : dv * rcp_a(V.P.nav3 ? r : r2)) : 0.0f;
    float pm, pg, vm, vg, fa = 0.0f, ga = 0.0f, hj = 0.0f;
    bool give = false;
    if (r * xu < YE)
    {
      coef_r<AN>(V, r, ir, w, xu, p5, c, pm, pg, vm, vg);
      const float fp = fmaf(-x.w, pm, pg);
      kadd(T[3], fmaf(x.w * vm, dv, -(fp * dv)));
      fa = fp + fmaf(-x.w, vm, vg);
      ga = a.w * fmaf(-(pg + vg), 1.0f / x.w, pm + vm);
      give = true;
    }
    if ((q & 1) == 0)
    {
      const float xj = K.row[4 * j + 1].w;
      if (r * xj < YE)
      {
        coef_r<AN>(V, r, ir, w, xj, vj.w, K.row[4 * j + 3], pm, pg, vm, vg);
        fa = fmaf(x.w, fmaf(pg + vg, im, -(pm + vm)), fa);
        ga = ga + fmaf(a.w, pm + vm, -(pg + vg));
        hj = fmaf(a.w * vm, dv, -(fmaf(-a.w, pm, pg) * dv));
        give = true;
      }
    }
    if (!give) continue;
    kadd(T[0], fa * x.x); kadd(T[1], fa * x.y); kadd(T[2], fa * x.z);
    long long *f = K.fix + 8 * (size_t)j;
    give1_r(V, f, ga * x.x); give1_r(V, f + 2, ga * x.y); give1_r(V, f + 4, ga * x.z);
    if (hj != 0.0f) give1_r(V, f + 6, hj);
  }
#pragma unroll
  for (int p = 1; p < 32; p <<= 1)
#pragma unroll
    for (int u = 0; u < 4; u++)
    {
      const float x = __shfl_xor_sync(full, T[u].s, p), y = __shfl_xor_sync(full, T[u].c, p);
      KSum L = {lane & p ? x : T[u].s, lane & p ? y : T[u].c};
      const float z = lane & p ? T[u].s : x, w = lane & p ? T[u].c : y;
      kadd(L, z);
      L.c += w;
      T[u] = L;
    }
  if (lane) return;
  K.raw[2 * k] = make_float4(T[0].s, T[0].c, T[1].s, T[1].c);
  K.raw[2 * k + 1] = make_float4(T[2].s, T[2].c, T[3].s, T[3].c);
  if (GO)
  {
    // (tie_limit of tie.f90)
    const float us = (float)K.s[FEWN * (size_t)ck + 11], v2 = fmaf(v.x, v.x, fmaf(v.y, v.y, v.z * v.z));
    const float lim = 1.0f / (sqrtf(fmaxf(uij, v2 / 16.0f)) / (K.c1 * h) + fabsf(T[3].s - T[3].c) / (K.c3 * us));
    atomicMin(&K.lim[it], __float_as_uint(lim));
    K.hf[k] = h;
    K.dv[k] = dvv;
  }
}

// what the pairs of F have given to the particle c of the cluster: the acceleration and du/dt
__device__ __forceinline__ void few_total(const FewArg &K, int c, double *a)
{
  const int k = K.cf[c];
  a[0] = a[1] = a[2] = a[3] = 0.0;
  if (k >= 0)
  {
    const float4 r = K.raw[2 * k], q = K.raw[2 * k + 1];
    a[0] = raw_d(r.x, r.y); a[1] = raw_d(r.z, r.w); a[2] = raw_d(q.x, q.y); a[3] = raw_d(q.z, q.w);
  }
#pragma unroll
  for (int m = 0; m < 4; m++)
  {
    const longlong2 f = ((const longlong2 *)K.fix)[4 * (size_t)c + m];
    if (f.x != 0) a[m] += (double)f.x * (1.0 / BHI);
    if (f.y != 0) a[m] += (double)f.y * (1.0 / BLO);
  }
  if (K.cnt[5]) a[0] = __longlong_as_double(0x7ff8000000000000LL);      // (a term out of the range of the sums in fixed point: the run ends with the message for what is not a number)
}
__global__ void k_few_sum(FewArg K)
{
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= (K.nc < 0 ? (K.hd->bad ? 0 : K.hd->nc) : K.nc)) return;
  few_total(K, c, K.p + 4 * (size_t)c);
}
// What k_int_step adds to the acceleration and to du/dt of a particle of a cluster (co: the part of the pairs, du/dt, the part of the gravity).  The change of the velocity at x(n) goes from the middle of the step
// before to the middle of the next one; for such a particle it is half of the last short step before x(n), with the constant part of that interval, its change, and half of the first short step after x(n)
__global__ void k_few_corr(FewArg K, int old)
{
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= (K.led && !old ? (K.hd->go ? K.hd->nc : 0) : K.nc)) return;
  const double dt = K.led ? K.hd->dt : K.dt;
  const double t2 = 0.5 * dt, s = K.dth + t2, w = old ? (0.5 * *K.tl - K.dth) / s : (0.5 * (dt / (K.led ? K.hd->m0 : K.m0)) - t2) / s;
  const double *p = K.p + 4 * (size_t)c;
  double *l = K.lg + FEWG * (size_t)c;
  const int i = K.ci[c], q = old ? K.fs[i] : 0;
  double f[FEWC];
  if (old)
  {
    double e = 0.0;
    for (int m = 0; m < 3; m++)
    {
      f[m] = w * (p[m] + l[m]);
      f[4 + m] = w * l[3 + m];
      e += l[m] * (K.vs[m][i] - l[6 + m]);      // (k_int_step takes all the work with the velocities of now)
    }
    f[3] = w * (p[3] + l[9]);
    f[7] = w * e + l[13] / s;      // (what the short steps have done with that force: most of it comes back here)
  }
  else
  {
    const double a[3] = {K.ax[i], K.ay[i], K.az[i]};
    for (int m = 0; m < 3; m++)
    {
      const double h = K.mg[m] ? K.mv[m][i] + K.mg[m][i] : K.mv[m][i], g = a[m] - h;
      l[m] = h - p[m]; l[3 + m] = g; l[6 + m] = K.vs[m][i];
      f[m] = w * h;
      f[4 + m] = w * g;
    }
    l[9] = K.ud[i] - p[3];
    l[13] = 0.0;
    f[3] = w * K.ud[i];
    f[7] = 0.0;
  }
  if (old)
  {
    if (K.lgn && q > 0) for (int m = 0; m < 3; m++) K.lgn[FEWG * (size_t)(q - 1) + 10 + m] = (K.lgn[FEWG * (size_t)(q - 1) + 3 + m] - l[3 + m]) / fmax(2.0 * K.dth, K.led ? K.hd->dt : K.dt);      // (not more than that change itself: a step can be much longer than the last one)
  }
  else for (int m = 0; m < 3; m++) l[10 + m] = 0.0;
  const int e = q > 0 ? q - 1 : old ? K.base + c : c;
  double *g = K.co + FEWC * (size_t)e;
  for (int m = 0; m < FEWC; m++) g[m] = q > 0 ? g[m] + f[m] : f[m];
  if (q <= 0) K.fs[i] = e + 1;
}

// the short step number it of the cluster: the change of the velocities and of u at the end of the one before (from it=1 on; the first half of the first is in k_int_step), and the places
__global__ void k_few_move(FewArg K, int it)
{
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= K.nc) return;
  double *s = K.s + FEWN * (size_t)c;
  const double *l = K.lg + FEWG * (size_t)c;
  double v[3], a[4], u, d, tau = 0.0;
  int forced = 0;
  if (it == 0)
  {
    const int i = K.ci[c];
    d = K.dt / K.m0;
    for (int q = 0; q < 3; q++) v[q] = K.o[7 + q][i];
    u = K.o[10][i];
    for (int q = 0; q < 4; q++) a[q] = K.p[4 * (size_t)c + q];
    s[12] = 0.0;
  }
  else
  {
    const FewT T = K.T[it - 1];
    if (T.done) { if (c == 0) K.T[it] = T; return; }
    const double rem = K.dt - T.tau, left = K.kq - it;
    double m = fmax(fmax(1.0, ceil(rem / (K.cour * dbl_of(__uint_as_float(K.lim[it - 1]))) - 1.0e-6)), ceil(rem * K.wm - 1.0e-6));
    forced = T.forced;
    if (!(m <= left)) { m = left; forced++; }
    d = rem / m;
    tau = T.tau;
    const double g = 0.5 * (T.d + d);
    few_total(K, c, a);
    u = s[6];
    double w = u + g * (a[3] + l[9]), e = 0.0, el = 0.0;
    if (w < 0.5 * u) w = 0.25 * u * u / (u - w);
    for (int q = 0; q < 3; q++)
    {
      // (each of the two with the velocity in the middle of the change less the one that it was made with)
      const double h = 0.5 * (g * ((a[q] + l[q]) + l[3 + q]));
      e += (g * a[q]) * (h - 0.5 * T.d * s[7 + q]);
      el += (g * l[q]) * ((s[3 + q] - l[6 + q]) + h);
      v[q] = s[3 + q] + 2.0 * h;
    }
    if (e > 0.5 * w) { e = 0.5 * w; atomicAdd(K.cnt + 8, 1); }
    u = w - e;
    s[12] += el;
    if (!(fabs(u) + fabs(v[0]) + fabs(v[1]) + fabs(v[2]) + fabs(s[0]) + fabs(s[1]) + fabs(s[2]) < 1.0e30)) atomicAdd(K.cnt + 9, 1);
  }
  double x[3];
  for (int q = 0; q < 3; q++) { x[q] = s[q] + d * v[q]; s[q] = x[q]; s[3 + q] = v[q]; a[q] = (a[q] + l[q]) + l[3 + q]; }
  a[3] = a[3] + l[9];
  s[6] = u;
  for (int q = 0; q < 4; q++) s[7 + q] = a[q];
  tau += d;
  const int done = tau >= K.dt * (1.0 - 1.0e-9) || it == K.kq - 1;
  if (!done)
  {
    // what the pairs read
    float4 r0 = K.row[4 * c], r1 = K.row[4 * c + 1], r2 = K.row[4 * c + 2];
    flt_two(x[0] - K.bb[0], r0.x, r1.x); flt_two(x[1] - K.bb[1], r0.y, r1.y); flt_two(x[2] - K.bb[2], r0.z, r1.z);
    r2.x = flt_rn(v[0] + 0.5 * d * a[0]); r2.y = flt_rn(v[1] + 0.5 * d * a[1]); r2.z = flt_rn(v[2] + 0.5 * d * a[2]);
    K.row[4 * c] = r0; K.row[4 * c + 1] = r1; K.row[4 * c + 2] = r2;
    double us = u + 0.5 * d * a[3];
    if (us < 0.5 * u) us = 0.25 * u * u / (u - us);
    s[11] = us;
#pragma unroll
    for (int m = 0; m < 4; m++) ((longlong2 *)K.fix)[4 * (size_t)c + m] = make_longlong2(0, 0);
  }
  if (c == 0) { const FewT T = {tau, d, done, it + 1, forced, 0}; K.T[it] = T; }
}

// What each particle of F gives to the density of those around it that are not in F, and to their Omega, with their smoothing lengths, at the places of the short step number it (-1: at x(n))
template <bool AN>
__global__ void k_few_ring(FewArg K, int it)
{
  const int lane = threadIdx.x, k = blockIdx.x;
  constexpr float YE = AN ? 1.0f : (float)NCUB;
  if (k >= K.nf || (it >= 0 && K.T[it].done)) return;
  const int ck = K.fc[k], nl = K.ln[k], *li = K.li + K.lo[k];
  const float4 a = K.row[4 * ck], b = K.row[4 * ck + 1];
  for (int e = lane; e < nl; e += 32)
  {
    const int q = li[e], j = q >> 1;
    if (q & 1) continue;
    const float4 x = K.row[4 * j], y = K.row[4 * j + 1];
    const float dx = (a.x - x.x) + (b.x - y.x), dy = (a.y - x.y) + (b.y - y.y), dz = (a.z - x.z) + (b.z - y.z), r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz)), t = sqrt_a(r2) * y.w;
    if (!(t < YE)) continue;
    float w, o;
    if (AN) { const float p = 1.0f - t, p2 = p * p; float s, u; w = ((p2 * p2) * p2) * c4_w<float>(t); g1_st<float>(t, s, u); o = t * g1_d<float>(s, u); }
    else { const float z = fminf(t, NCUB - 0.00002f); const int i0 = (int)z; w = cubic_f(K.cubw[3 * i0], z - (float)i0); o = -cubic_f(K.cubg[2 * i0 + 1], z - (float)i0); }
    atomicAdd((unsigned long long *)&K.rf[2 * j], (unsigned long long)(long long)((double)((a.w * w) * K.rc[2 * j]) * 4294967296.0));
    o *= K.rc[2 * j + 1];
    if (o != 0.0f) atomicAdd((unsigned long long *)&K.rf[2 * j + 1], (unsigned long long)(long long)((double)o * 4294967296.0));
  }
}
// what the pairs read of those: the pressure terms with u and the density of now.  With the h of x(n) the density is not to fall when those of F go away, only to grow when others come.  A light
// particle that a heavier one comes near to in the interval would have a pressure over rho^2 that is too large by the ratio of their masses or more without it, and be thrown out.  So the Omega that the part of
// the smoothing length is divided by: it is small for a particle with few neighbours where their count changes with h, and one of F that comes there would be pushed too hard with that of x(n)
__global__ void k_few_rho(FewArg K, int it)
{
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= K.nc || K.cf[c] >= 0 || (it >= 0 && K.T[it].done)) return;
  const float S = (float)((double)K.rf[2 * c] * (1.0 / 4294967296.0)), O = (float)((double)K.rf[2 * c + 1] * (1.0 / 4294967296.0));
  K.rf[2 * c] = K.rf[2 * c + 1] = 0;
  if (it < 0) { K.r0[2 * c] = S; K.r0[2 * c + 1] = O; return; }
  const double *s = K.s + FEWN * (size_t)c;
  const float f = (float)(s[11] / s[13]), g = 1.0f / fmaxf(1.0f, 1.0f + (S - K.r0[2 * c])), go = g / fmaxf(1.0f, fabsf(1.0f + (O - K.r0[2 * c + 1])));
  float4 r3 = K.row[4 * c + 3];
  K.row[4 * c + 2].w = (float)s[14] * (f * g);
  r3.x = (float)s[15] * (f * go); r3.z = (float)s[16] * (sqrtf(f) * g); r3.w = (float)s[18] * g;
  K.row[4 * c + 3] = r3;
}

// the cluster at x(n+1), in the arrays that k_int_step has written: the state, and the prediction for the forces there: from the middle of the last short step to its end, and half of the change of the constant part
// in the interval: for F that of the gravity, if it goes on as in the interval before, for the others that of their whole acceleration that the code expects; the boxes of the places, for k_bbox_final.
// (The solve of the smoothing lengths starts from hp*(1+divv*dt/3), dt the long step: for F hp is what they are at x(n+1) already, and div v is 0)
__global__ void k_few_end(FewArg K)
{
  __shared__ double S[8][6];
  const unsigned full = 0xffffffffu;
  const int t = threadIdx.x, c = blockIdx.x * blockDim.x + t;
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  if (c < K.nc)
  {
    const FewT T = K.T[K.kq - 1];
    const int i = K.ci[c], k = K.cf[c];
    const double *s = K.s + FEWN * (size_t)c, *l = K.lg + FEWG * (size_t)c, t2 = 0.5 * K.dt, d2 = 0.5 * T.d;
    const double an[3] = {K.ax[i], K.ay[i], K.az[i]};
    double vp[3];
    for (int q = 0; q < 3; q++) vp[q] = (s[3 + q] + d2 * s[7 + q]) + (k >= 0 ? (t2 * K.dt) * l[10 + q] : (K.o[3 + q][i] - K.o[7 + q][i]) - t2 * an[q]);
    const double u = s[6];
    double us = u + d2 * s[10];
    if (us < 0.5 * u) us = 0.25 * u * u / (u - us);
    for (int q = 0; q < 3; q++) { K.o[q][i] = s[q]; K.o[3 + q][i] = vp[q]; K.o[7 + q][i] = s[3 + q]; lo[q] = hi[q] = s[q]; }
    K.o[6][i] = us; K.fu[i] = us; K.o[10][i] = u;
    if (K.pos) { K.pos[i] = make_d4(s[0], s[1], s[2], K.am[i]); K.vel[i] = make_d4(vp[0], vp[1], vp[2], us); }
    if (k >= 0) { K.hp[i] = dbl_of(K.hf[k] * (1.0f + fminf(fmaxf(K.dv[k] * (float)T.d * (1.0f / 3.0f), -0.1f), 0.1f))); K.dv0[k] = K.divv[i]; K.divv[i] = 0.0; }
    K.lg[FEWG * (size_t)c + 13] = s[12];
    if (c == 0) { *K.tl = T.d; K.hs[0] = T.n; K.hs[1] = T.forced; K.hs[2] = K.cnt[8]; K.hs[3] = T.done; K.hs[4] = K.cnt[9]; }
  }
  if (!K.box) return;
  for (int o = 16; o > 0; o >>= 1)
    for (int q = 0; q < 3; q++) { lo[q] = fmin(lo[q], __shfl_down_sync(full, lo[q], o)); hi[q] = fmax(hi[q], __shfl_down_sync(full, hi[q], o)); }
  if ((t & 31) == 0) for (int q = 0; q < 3; q++) { S[t >> 5][q] = lo[q]; S[t >> 5][3 + q] = hi[q]; }
  __syncthreads();
  if (t < 6)
  {
    double a = S[0][t];
    for (int w = 1; w < 8; w++) a = t < 3 ? fmin(a, S[w][t]) : fmax(a, S[w][t]);
    K.box[6 * (size_t)blockIdx.x + t] = a;
  }
}

struct FewSet { int *cp = 0, *ci = 0, *cf = 0, *fc = 0, *ln = 0, *lo = 0, *li = 0, nf = 0, nc = 0; double *tl = 0, *lg = 0; };
struct FewState
{
  size_t cap = 0;
  int most = 0, mf = 0, room = 0, nw = 0;      // mf: the most particles of F with those that k_few_cluster<true> adds
  int *vp = 0;
  double wm = 0.0;
  long long *rf = 0;
  float *r0 = 0, *rc = 0;
  double cut = 1.0;             // what the ratio is multiplied by, for a while, after an interval without room
  bool off = false;             // the memory of the device has no room for this
  unsigned *fm = 0, *cm = 0, *lim = 0;
  int *fbas = 0, *cbas = 0, *fp = 0, *fs = 0, *cnt = 0, *hs = 0, *hsd = 0;
  float4 *wb = 0, *fa = 0, *fb = 0, *cbb = 0, *bs = 0, *cb = 0, *ca = 0, *row = 0, *raw = 0;
  long long *fix = 0;
  double *po = 0, *pn = 0, *co = 0, *s = 0;
  float *hf = 0, *hc = 0, *dv = 0;
  double *dv0 = 0;
  FewT *T = 0;
  TieHead *th = 0;
  FewHead *hd = 0, *hh = 0, *hhd = 0;
  FewSet q[2];
  int last = 0;                 // the set of the last interval in which there were short steps
  int oq = 0;                   // the one whose sums are in po
  bool old = false;             // po is of this step
  bool fresh = false;           // a new set has been looked for in this step
  bool go = false;              // the next interval has it
  bool ran = false;             // hs is of the interval before
  bool led = false;             // the kernel of the step has been queued with the numbers of the device (int_early_launch)
  unsigned long long *hash = 0; // the sum of the check without it
  long long n_part = 0, n_clus = 0, n_step = 0, n_rule = 0, n_bad = 0, n_forced = 0;      // (gpu_sph_few_stats_)
  int m0 = 0, kq = 0;
  float *stf = 0;               // (see FView)
  unsigned long long *stu = 0;
  float stt = 0.0f;
};
FewState g_few;
int few_words(int n) { return 4 * nblocks(n, 128); }
// the room for the entries of all the lists.  SPHGPU_FEWROOM=k (tests): only k, and little for those that k_few_cluster<true> adds to F, so that some steps have to do without the short ones; 0: as if
// the device had no memory for any of this
int few_roomset()
{
  static const char *e = getenv("SPHGPU_FEWROOM");
  static const int r = e ? atoi(e) : -1;
  return r;
}
int few_lroom(int most) { return few_roomset() > 0 ? std::min(few_roomset(), FEWLM * most) : FEWLM * most; }
void few_free()
{
  FewState &T = g_few;
  T.cap = 0; T.most = 0;
  dfree(T.vp);
  dfree(T.fm); dfree(T.cm); dfree(T.fbas); dfree(T.cbas); dfree(T.fp); dfree(T.fs); dfree(T.wb); dfree(T.fa); dfree(T.fb); dfree(T.cbb); dfree(T.bs); dfree(T.cb); dfree(T.ca); dfree(T.row); dfree(T.raw); dfree(T.fix);
  dfree(T.po); dfree(T.pn); dfree(T.co); dfree(T.s); dfree(T.rf); dfree(T.r0); dfree(T.rc); dfree(T.hf); dfree(T.hc); dfree(T.dv); dfree(T.dv0); dfree(T.stf); dfree(T.stu);
  for (int k = 0; k < 2; k++)
  {
    FewSet &Q = T.q[k];
    dfree(Q.cp); dfree(Q.ci); dfree(Q.cf); dfree(Q.fc); dfree(Q.ln); dfree(Q.lo); dfree(Q.li); dfree(Q.lg);
  }
}
void few_make(int n, int most, cudaStream_t st)
{
  FewState &T = g_few;
  if (few_roomset() == 0) throw SphError(4, "SPHGPU_FEWROOM=0");
  cudaStreamSynchronize(st);
  few_free();
  const int asked = most;
  most = std::min(n, most + most / 2 + (few_roomset() > 0 ? 0 : 4096));
  const int room = std::min(n, std::max(65536, 16 * asked)), nw = few_words(n);
  dmalloc(T.vp, most);
  dmalloc(T.stf, n); dmalloc(T.stu, n);
  dmalloc(T.fm, nw); dmalloc(T.cm, nw); dmalloc(T.fbas, nw); dmalloc(T.cbas, nw); dmalloc(T.wb, 4 * (size_t)nw); dmalloc(T.fs, n);
  dmalloc(T.fp, most); dmalloc(T.fa, 2 * (size_t)most); dmalloc(T.fb, 4 * (size_t)nblocks(most, 32)); dmalloc(T.raw, 2 * (size_t)most); dmalloc(T.hf, most); dmalloc(T.hc, most); dmalloc(T.dv, most); dmalloc(T.dv0, most);
  dmalloc(T.bs, 4 * (size_t)nblocks(most, 1024)); dmalloc(T.cbb, 4 * (size_t)nblocks(room, 1024)); dmalloc(T.cb, 4 * (size_t)nblocks(room, 32)); dmalloc(T.ca, room); dmalloc(T.row, 4 * (size_t)room); dmalloc(T.fix, 8 * (size_t)room);
  dmalloc(T.rf, 2 * (size_t)room); dmalloc(T.r0, 2 * (size_t)room); dmalloc(T.rc, 2 * (size_t)room);
  CK(cudaMemsetAsync(T.rf, 0, 2 * (size_t)room * sizeof(long long), st));
  dmalloc(T.po, 4 * (size_t)room); dmalloc(T.pn, 4 * (size_t)room); dmalloc(T.co, 2 * FEWC * (size_t)room); dmalloc(T.s, FEWN * (size_t)room);
  for (int k = 0; k < 2; k++)
  {
    FewSet &Q = T.q[k];
    dmalloc(Q.cp, room); dmalloc(Q.ci, room); dmalloc(Q.cf, room); dmalloc(Q.fc, most); dmalloc(Q.ln, most); dmalloc(Q.lo, most); dmalloc(Q.li, FEWLM * (size_t)most); dmalloc(Q.lg, FEWG * (size_t)room);
    if (!Q.tl) dmalloc(Q.tl, 1);
  }
  if (!T.hd)
  {
    dmalloc(T.hd, 1); dmalloc(T.hash, 1); dmalloc(T.th, 1); dmalloc(T.T, FEWIT); dmalloc(T.lim, FEWIT); dmalloc(T.cnt, FEWCNT);
    CK(cudaMemsetAsync(T.hd, 0, sizeof(FewHead), st));
    CK(cudaMemsetAsync(T.th, 0, sizeof(TieHead), st));
    CK(cudaHostAlloc((void **)&T.hh, sizeof(FewHead), cudaHostAllocMapped | cudaHostAllocPortable));
    CK(cudaHostGetDevicePointer((void **)&T.hhd, T.hh, 0));
    CK(cudaHostAlloc((void **)&T.hs, 8 * sizeof(int), cudaHostAllocMapped | cudaHostAllocPortable));
    CK(cudaHostGetDevicePointer((void **)&T.hsd, T.hs, 0));
  }
  T.cap = n; T.most = asked; T.mf = most; T.room = room; T.nw = nblocks(n, 32);
}
// false: the memory of the device has no room for all this, and from now on every step is a usual one
bool few_reserve(int n, int most, cudaStream_t st)
{
  FewState &T = g_few;
  if (T.off) return false;
  if ((size_t)n <= T.cap && most <= T.most) return true;
  try { few_make(n, most, st); }
  catch (const SphError &e)
  {
    if (e.code != 4) throw;
    cudaGetLastError();
    few_free();
    T.off = true;
    fprintf(stderr, "StarSmasher: nfew: the memory of the GPU has no room for the lists of the short steps: all the particles make the same step\n");
    return false;
  }
  return true;
}
FewArg few_args(int n, int set, bool old)
{
  const IntArm &A = g_it.arm;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  FewState &T = g_few;
  FewSet &Q = T.q[set];
  FewArg K;
  memset(&K, 0, sizeof K);
  K.V = g_tview;
  K.V.nlarge = K.cnt = T.cnt;
  K.n = n; K.nw = T.nw; K.most = T.mf; K.room = T.room;
  K.wm = T.wm; K.vp = T.vp; K.rf = T.rf; K.r0 = T.r0; K.rc = T.rc; K.u = d.u;
  K.nf = old ? Q.nf : -1; K.nc = old ? Q.nc : -1; K.base = T.room;
  K.dth = A.dth; K.cour = A.fcour; K.c1 = (float)A.cn[0]; K.c3 = (float)A.cn[2]; K.nnopt = (float)A.nnopt;
  K.hd = T.hd; K.hh = T.hhd;
  K.fm = T.fm; K.cm = T.cm; K.fbas = T.fbas; K.cbas = T.cbas; K.fp = T.fp; K.cp = Q.cp;
  K.fa = T.fa; K.fb = T.fb; K.cs = T.cbb; K.bs = T.bs; K.cb = T.cb; K.ca = T.ca;
  K.ci = Q.ci; K.cf = Q.cf; K.fc = Q.fc; K.ln = Q.ln; K.lo = Q.lo; K.li = Q.li; K.lroom = few_lroom(T.mf); K.tl = Q.tl; K.lg = Q.lg;
  K.row = T.row; K.raw = T.raw; K.fix = T.fix; K.p = old ? T.po : T.pn; K.co = T.co; K.s = T.s; K.fs = T.fs;
  K.hf = T.hf; K.hc = T.hc; K.dv = T.dv; K.dv0 = T.dv0; K.lim = T.lim; K.T = T.T;
  K.cubg = d.cubg; K.cubw = d.cubw; K.rmu = g_eos.drmu; K.eos = g_eos.p;
  K.bb = d.bb; K.x = d.x; K.y = d.y; K.z = d.z; K.divv = d.divv; K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz; K.ud = g_it.udot; K.am = d.am; K.hp = d.hp;
  K.hs = T.hsd;
  return K;
}
void few_pairs(const FewArg &K, int blocks, cudaStream_t st)
{
  if (K.V.an) k_few_pair<true, false><<<blocks, 32, 0, st>>>(K, 0);
  else k_few_pair<false, false><<<blocks, 32, 0, st>>>(K, 0);
}
// the last interval is over (its kernels were before the smoothing lengths of this step): what they say
void few_seen()
{
  FewState &T = g_few;
  if (!T.ran) return;
  T.n_step += T.hs[0]; T.n_rule += T.hs[2]; T.n_forced += T.hs[1] > 0;
  if (!T.hs[3]) { fprintf(stderr, "StarSmasher: nfew: the short steps have not come to the end of the long one\n"); fflush(stderr); abort(); }
  if (T.hs[4]) { fprintf(stderr, "StarSmasher: NaN or infinity in the short steps (nfew)\n"); fflush(stderr); exit(3); }
  T.ran = false;
}
// were the forces of this step made as the sums of the pairs of F need them?
bool few_view() { return g_tview.both && g_tview.pq && g_tview.sout && g_tview.inv && g_eos.drmu; }
// behind the candidates of dt: see above.  search=false: only the sums of the interval that ends (int_prepare has seen that they can be made)
void few_queue(int n, cudaStream_t st, bool search)
{
  const IntArm &A = g_it.arm;
  FewState &T = g_few;
  T.old = T.fresh = T.go = T.led = false;
  few_seen();
  const bool view = few_view();
  if (A.fewold)
  {
    FewArg K = few_args(n, T.last, true);
    CK(cudaMemsetAsync(T.cnt, 0, FEWCNT * sizeof(int), st));
    k_few_rows<<<nblocks(K.nc, 256), 256, 0, st>>>(K, 1);
    few_pairs(K, K.nf, st);
    k_few_sum<<<nblocks(K.nc, 256), 256, 0, st>>>(K);
    CK(cudaGetLastError());
    T.old = true;
    T.oq = T.last;
  }
  if (!few_reserve(n, A.few, st)) return;
  if (!search || !view || !g_tview.wb || g_tview.wb != T.wb || !g_tview.samet) return;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  TieArg H;
  memset(&H, 0, sizeof H);
  H.n = n; H.sch = g_tview.sch; H.lcap = g_tview.lcap; H.places = 1; H.most = T.most;
  H.c1 = A.cn[0]; H.c3 = A.cn[2]; H.dth = A.dth;
  H.fw = g_it.dfw;
  H.x = d.x; H.y = d.y; H.z = d.z; H.vx = f.vx; H.vy = f.vy; H.vz = f.vz; H.ud = g_it.udot; H.u = d.u; H.uij = g_it.uij; H.hp = d.hp; H.am = d.am;
  H.sout = g_tview.sout; H.inv = g_tview.inv; H.list = g_tview.list;
  H.ddt = g_it.ddt; H.hd = T.th;
  if (g_tview.stf)
    k_few_lim<<<nblocks(n, 256), 256, 0, st>>>(n, g_tview.sout, g_it.dfw, g_tview.stf, g_tview.stu, g_tview.stt, g_it.ddt, (float)A.fratio, &T.hd->om);
  const FewArg K = few_args(n, 1 - T.last, false);
  CK(cudaMemsetAsync(T.fm, 0, (size_t)few_words(n) * 4, st));
  CK(cudaMemsetAsync(T.cm, 0, (size_t)few_words(n) * 4, st));
  CK(cudaMemsetAsync(T.cnt, 0, FEWCNT * sizeof(int), st));
  k_tie_hist<<<nblocks(n, TIEB * TIEP), TIEB, 0, st>>>(H);
  k_few_edge<<<1, TIEB, 0, st>>>(H, T.most, A.fratio * T.cut, std::max(8, T.most / 64), T.hd);
  k_few_mark<<<nblocks(n, 256 * TIEP), 256, 0, st>>>(H, T.hd, T.fm, T.vp, T.mf);
  k_few_fbox<true><<<nblocks(T.mf, 256), 256, 0, st>>>(K);
  k_few_super<<<nblocks(nblocks(T.mf, 32), 256), 256, 0, st>>>(K, 2);
  k_few_cluster<true><<<nblocks(T.nw, 8), 256, 0, st>>>(K);
  k_few_scan<<<1, FEWSC, 0, st>>>(T.nw, T.fm, T.fbas, &T.hd->nf);
  k_few_pick<<<nblocks(T.nw, 256), 256, 0, st>>>(T.nw, T.fm, T.fbas, T.mf, T.fp);
  k_few_fbox<false><<<nblocks(T.mf, 256), 256, 0, st>>>(K);
  k_few_super<<<nblocks(nblocks(T.mf, 32), 256), 256, 0, st>>>(K, 1);
  k_few_cluster<false><<<nblocks(T.nw, 8), 256, 0, st>>>(K);
  k_few_scan<<<1, FEWSC, 0, st>>>(T.nw, T.cm, T.cbas, &T.hd->nc);
  k_few_pick<<<nblocks(T.nw, 256), 256, 0, st>>>(T.nw, T.cm, T.cbas, T.room, K.cp);
  k_few_rows<<<nblocks(T.room, 256), 256, 0, st>>>(K, 0);
  k_few_super<<<nblocks(nblocks(T.room, 32), 256), 256, 0, st>>>(K, 0);
  k_few_list<<<T.mf, 32, 0, st>>>(K);
  k_few_head<<<1, 1, 0, st>>>(K);
  CK(cudaGetLastError());
  T.fresh = true;
}
// (what does not have to be there for the CPU to go on)
void few_queue_new(int n, cudaStream_t st)
{
  if (!g_few.fresh) return;
  const FewArg K = few_args(n, 1 - g_few.last, false);
  few_pairs(K, g_few.mf, st);
  k_few_sum<<<nblocks(g_few.room, 256), 256, 0, st>>>(K);
  CK(cudaGetLastError());
}
// (what is made with short steps is on the device only)
bool few_can() { return g_few.fresh && g_dir.st_on && g_dir.got && g_dir.held && g_kp.want; }
// the CPU has found the step dt, the shortest limit: does the device go on with the long one?
void few_ask(double &dt)
{
  const IntArm &A = g_it.arm;
  FewState &T = g_few;
  if (!few_can()) return;
  const FewHead &H = *T.hh;
  if (H.bad) { T.n_bad++; T.cut = std::max(0.25, 0.5 * T.cut); }
  else T.cut = std::min(1.0, 1.05 * T.cut);
  if (!H.go || memcmp(&H.dtmin, &dt, 8) != 0) return;
  double dl = H.dtl;
  int nf = H.nf, nc = H.nc, yes = 0;
  if (A.fcb) A.fcb(&dl, &nf, &yes);
  if (!yes) return;
  T.go = true;
  T.m0 = H.m0; T.wm = H.wm;
  // (a shorter one, for a file)
  if (dl != H.dtl) T.m0 = std::min(std::max((int)ceil(dl / (A.fcour * H.dtmin)), (int)ceil(dl * H.wm)), (int)FEWIT / 2 - 4);
  T.kq = std::min((int)FEWIT, 2 * T.m0 + 4);
  FewSet &Q = T.q[1 - T.last];
  Q.nf = nf; Q.nc = nc;
  T.n_part += nf; T.n_clus += nc;
  dt = dl;
}
// (the sums of the forces and the velocities that k_few_corr reads)
void few_sums_of(const IntK &I, FewArg &K)
{
  K.mv[0] = I.mvx; K.mv[1] = I.mvy; K.mv[2] = I.mvz;
  K.mg[0] = I.mgx; K.mg[1] = I.mgy; K.mg[2] = I.mgz;
  K.vs[0] = I.vx; K.vs[1] = I.vy; K.vs[2] = I.vz;
}
// before k_int_step: its corrections (led: whether there are to be short steps, and dt, are not known here)
void few_begin(IntK &I, double dt, cudaStream_t st, bool led)
{
  FewState &T = g_few;
  if (!T.old && !T.go && !led) return;
  const int n = I.n;
  CK(cudaMemsetAsync(T.fs, 0, (size_t)n * sizeof(int), st));
  if (T.go || led)
  {
    FewArg K = few_args(n, 1 - T.last, false);
    K.led = led ? 1 : 0;
    if (!led) { K.nf = T.q[1 - T.last].nf; K.nc = T.q[1 - T.last].nc; K.dt = dt; K.m0 = T.m0; }
    few_sums_of(I, K);
    k_few_corr<<<nblocks(led ? T.room : K.nc, 256), 256, 0, st>>>(K, 0);
  }
  if (T.old)
  {
    FewArg K = few_args(n, T.oq, true);
    K.dt = dt;
    K.led = led ? 1 : 0;
    if (T.go || led) K.lgn = T.q[1 - T.last].lg;
    few_sums_of(I, K);
    k_few_corr<<<nblocks(K.nc, 256), 256, 0, st>>>(K, 1);
  }
  CK(cudaGetLastError());
  I.fs = T.fs; I.fc = T.co; I.froom = T.go || led ? T.room : 0;
}
// for a snapshot (int_launch_file): the corrections of the interval that ends, if the next step is the usual one, dt, without short ones.  (k_int_step has read what was in these arrays)
void few_file(IntK &I, double dt, cudaStream_t st)
{
  FewState &T = g_few;
  I.fs = 0; I.fc = 0; I.froom = 0;
  if (!T.old) return;
  CK(cudaMemsetAsync(T.fs, 0, (size_t)I.n * sizeof(int), st));
  FewArg K = few_args(I.n, T.oq, true);
  K.dt = dt;
  few_sums_of(I, K);
  k_few_corr<<<nblocks(K.nc, 256), 256, 0, st>>>(K, 1);
  CK(cudaGetLastError());
  I.fs = T.fs; I.fc = T.co;
}
// behind it: the short steps.  Returns how many boxes it adds to those of the particles
int few_run(const IntK &I, double dt, cudaStream_t st)
{
  FewState &T = g_few;
  if (!T.go) return 0;
  const int set = 1 - T.last;
  FewArg K = few_args(I.n, set, false);
  K.nf = T.q[set].nf; K.nc = T.q[set].nc; K.dt = dt; K.m0 = T.m0; K.kq = T.kq;
  for (int k = 0; k < 11; k++) K.o[k] = I.o[k];
  K.fu = I.fu; K.pos = I.pos; K.vel = I.vel;
  K.box = I.box ? I.box + 6 * (size_t)nblocks(I.n, 256) : 0;
  CK(cudaMemsetAsync(T.lim, 0x7f, FEWIT * sizeof(unsigned), st));
  const int nb = nblocks(K.nc, 256);
  const auto ring = [&](int it)
  {
    if (K.V.an) k_few_ring<true><<<K.nf, 32, 0, st>>>(K, it);
    else k_few_ring<false><<<K.nf, 32, 0, st>>>(K, it);
    k_few_rho<<<nb, 256, 0, st>>>(K, it);
  };
  ring(-1);
  for (int it = 0; it < K.kq; it++)
  {
    k_few_move<<<nb, 256, 0, st>>>(K, it);
    if (it == K.kq - 1) break;
    ring(it);
    if (K.V.an) k_few_pair<true, true><<<K.nf, 32, 0, st>>>(K, it);
    else k_few_pair<false, true><<<K.nf, 32, 0, st>>>(K, it);
  }
  if (g_dir.dsent) CK(cudaStreamWaitEvent(st, g_dir.evD, 0));
  k_few_end<<<nb, 256, 0, st>>>(K);
  CK(cudaGetLastError());
  T.last = set;
  T.ran = true;
  return K.box ? nb : 0;
}
// the CPU ends the step though the device has gone on with short steps: div v of the particles that have made them, in its array
cudaError_t few_divv(double *divv)
{
  const FewSet &Q = g_few.q[g_few.last];
  std::vector<int> i(Q.nc), k(Q.nc);
  std::vector<double> v(Q.nf);
  cudaError_t e = cudaMemcpy(i.data(), Q.ci, (size_t)Q.nc * sizeof(int), cudaMemcpyDeviceToHost);
  if (e == cudaSuccess) e = cudaMemcpy(k.data(), Q.cf, (size_t)Q.nc * sizeof(int), cudaMemcpyDeviceToHost);
  if (e == cudaSuccess) e = cudaMemcpy(v.data(), g_few.dv0, (size_t)Q.nf * sizeof(double), cudaMemcpyDeviceToHost);
  if (e == cudaSuccess)
    for (int c = 0; c < Q.nc; c++) if (k[c] >= 0) divv[i[c]] = v[k[c]];
  return e;
}

struct EnState
{
  bool can = false;                     // the device holds everything that the sums need (set by gpu_sph_forces_)
  bool valid = false;                   // the sums of this step are queued
  size_t cap = 0;
  EnPart *part = 0;
  double *h = 0, *hd = 0;               // the memory of the host, and where the device sees it
  cudaEvent_t ev = 0;
};
EnState g_en;
EnK enout_args(int n, cudaStream_t st)
{
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  const int np = nblocks(n, ENB * ENK);
  if ((size_t)np > g_en.cap)
  {
    cudaStreamSynchronize(st);
    dfree(g_en.part);
    g_en.cap = 0;
    dmalloc(g_en.part, (size_t)np + np / 8 + 16);
    g_en.cap = (size_t)np + np / 8 + 16;
  }
  if (!g_en.h)
  {
    CK(cudaHostAlloc((void **)&g_en.h, ENOUT * sizeof(double), cudaHostAllocMapped | cudaHostAllocPortable));
    CK(cudaHostGetDevicePointer((void **)&g_en.hd, g_en.h, 0));
    CK(cudaEventCreateWithFlags(&g_en.ev, cudaEventDisableTiming));
  }
  const double *hd = (const double *)d.hrecd;      // (the three arrays of dev_unperm3)
  EnK K;
  K.n = n;
  K.x = d.x; K.y = d.y; K.z = d.z; K.vx = f.vx; K.vy = f.vy; K.vz = f.vz; K.u = d.u; K.am = d.am;
  K.hp = hd; K.rho = hd + n; K.nn = (const int *)(hd + 2 * (size_t)n);
  K.por2 = f.por2; K.temp = g_eos.dtemp; K.mu = g_eos.dmu; K.pot = g_dir.gd + 3 * g_dir.gcap;
  K.crho = (float)(g_eos.p.munit / g_eos.p.runit3); K.cgas = (float)(1.5 * g_eos.p.boltz); K.crad = (float)(4.0 / 3.0 * g_eos.p.arad); K.munit = g_eos.p.munit;
  return K;
}
void enout_queue(int n, cudaStream_t st)
{
  const int np = nblocks(n, ENB * ENK);
  const EnK K = enout_args(n, st);
  k_enout<<<np, ENB, 0, st>>>(K, g_en.part);
  k_enout_end<<<1, 256, 0, st>>>(np, g_en.part, K, g_en.hd);
  CK(cudaGetLastError());
  CK(cudaEventRecord(g_en.ev, st));
  g_en.valid = true;
}

// Stage A of the integration (the arrays that the corrector and the predictor are made from, and the accelerations as uvdots adds them): everything queued on the stream of the device, after the
// forces, and (early) after the gravity of this step, the second pass of which the stream waits for.  Returns the reason why not (see gpu_sph_int_stats_) or 0; with 0 g_it.pending is
// set, so that int_discard waits for what has been queued and puts the Verlet lists back.
// ngravevery>1: the results straight to the arrays of the CPU, and the particles left on the device, in those steps too.  SPHGPU_NORATE=1 turns it off (the same bits)
bool rate_enabled()
{
  static const bool e = getenv("SPHGPU_NORATE") == NULL;
  return e;
}

// ngravbal=1: the correction of the gravity of the step K, which is there.  inv: the place of each particle in the tree, if it is known
cudaError_t bal_queue(IntK &K, const int *inv, const Dev &d, cudaStream_t st)
{
  const int nb = nblocks(K.n, 32 * GBR * GBW);
  if ((size_t)nb > g_it.bcap)
  {
    cudaStreamSynchronize(d.st);
    if (g_it.sx) cudaStreamSynchronize(g_it.sx);
    g_it.bcap = 0;
    dfree(g_it.bpart);
    dmalloc(g_it.bpart, (size_t)(nb + nb / 8 + 16) * GBS);
    if (!g_it.bfield) dmalloc(g_it.bfield, 6);
    if (!g_it.bdone)
    {
      dmalloc(g_it.bdone, 1);
      CK(cudaMemsetAsync(g_it.bdone, 0, sizeof(int), st));
    }
    if (!g_it.evL) CK(cudaEventCreateWithFlags(&g_it.evL, cudaEventDisableTiming));
    g_it.bcap = nb + nb / 8 + 16;
  }
  if (K.grav == 1 && !inv)
  {
    if ((size_t)K.n > g_it.bicap)
    {
      cudaStreamSynchronize(st);
      g_it.bicap = 0;
      dfree(g_it.binv);
      dmalloc(g_it.binv, g_it.cap);
      g_it.bicap = g_it.cap;
    }
    k_binv<<<nblocks(K.n, 256), 256, 0, st>>>(K.n, K.ginv, g_it.binv);
    inv = g_it.binv;
  }
  k_gbal<<<nb, 32 * GBW, 0, st>>>(K, inv, d.am, g_it.bpart, g_it.bdone, g_it.bfield);
  K.bal = g_it.bfield;
  return cudaGetLastError();
}

// ngravevery>1: does the device hold the two calculations that the line of this step comes from?  (made: 1 if the step makes a calculation, which is then gnev, and the line comes from the two before it)
bool int_grav_held(int n, int made)
{
  return g_it.gline && g_it.gslot(g_it.gnev - made) >= 0 && g_it.gslot(g_it.gnev - made - 1) >= 0 && (size_t)n <= g_it.ghcap;
}

// SPHGPU_NOENDONE=1: the end of a step that stays on the device is made by the kernels one by one (the same bits)
bool end_enabled()
{
  static const bool e = getenv("SPHGPU_NOENDONE") == NULL;
  return e;
}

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
    if (!int_grav_held(n, 0)) why = 5;
  }
  else if (!why && A.ngrav)
  {
    void *go = 0;
    int nn = n, e = early ? 1 : 0;
    tgind = (const int *)gpu_tree_gind_();
    if (!gpu_tree_dev_(&go, &nn, &e, &gev) || (!tgind && (!g_it.ginv_valid || g_it.ginv_n != n))) why = 5;
    g_it.gout = (const double *)go;
    // (what the predicted steps have lost cannot be given back without the line)
    if (g_it.gevery > 1 && g_it.gw != 0.0 && !int_grav_held(n, 1)) why = 5;
  }
  // (ntie>0: the sums over the neighbours are made from the lists of the device; if the forces were made from the CPU's, the CPU makes them)
  if (!why && early && A.tie > 0 && !(g_tview.sout && g_tview.inv && g_tview.list)) why = 8;
  // (nfew: the step after an interval with short steps needs the sums of its pairs; without them the CPU ends it, see few_fetch in fewstep.f90)
  if (!why && early && A.fewold && (A.few <= 0 || !g_few.cap || !few_view())) why = 8;
  if (!why && early && refused(1)) why = 8;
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
  IntK K;
  memset(&K, 0, sizeof K);
  K.n = n; K.grav = A.ngrav;
  if (A.ngrav && g_it.gevery > 1)
  {
    if ((size_t)n > g_it.ghcap)
    {
      cudaStreamSynchronize(st);
      if (g_dir.st) cudaStreamSynchronize(g_dir.st);
      for (int k = 0; k < 3; k++) { g_it.ghid[k] = -1; g_it.ghok[k] = false; }
      g_it.ghcap = 0;
      for (int k = 0; k < 3; k++) { dfree(g_it.gh[k]); dmalloc(g_it.gh[k], g_it.cap); }
      g_it.ghcap = g_it.cap;
    }
    const int made = A.ngrav == 1;
    if (int_grav_held(n, made))
    {
      K.g1 = g_it.gh[g_it.gslot(g_it.gnev - made)]; K.g2 = g_it.gh[g_it.gslot(g_it.gnev - made - 1)];
      K.ga1 = g_it.ga1; K.ga2 = g_it.ga2;
      if (made) K.gw = g_it.gw;
    }
    if (made)
    {
      // (the oldest of the three gives way; a call that is made again for the same calculation, like the one at the end of the step, writes the same numbers in the same place)
      int s = g_it.gslot(g_it.gnev);
      if (s < 0)
      {
        s = g_it.gfree();
        g_it.ghok[s] = false;
      }
      K.gs = g_it.gh[s];
      g_it.ghid[s] = g_it.gnev;
    }
  }
  K.x = d.x; K.y = d.y; K.z = d.z;
  // (ngravbal=1: with a gravity that is predicted all that the correction is made from is there since the step has begun, and it is made beside the forces)
  const bool beside = g_it.balon && A.ngrav == 2 && early;
  if (beside)
  {
    CK(cudaStreamWaitEvent(g_it.sx, d.evB, 0));
    CK(bal_queue(K, 0, d, g_it.sx));
    CK(cudaEventRecord(g_it.evL, g_it.sx));
  }
  CK(cudaMemsetAsync(g_it.dhash, 0, sizeof(unsigned long long), st));
  const bool direct = early && g_dir.now;
  g_dir.dsent = false;
  // (k_end does all of it at once when nothing of it is copied to the CPU.  The gravity: the place in the tree that the device made is the one on the curve)
  const bool one = direct && g_en.can && g_kp.state && g_dir.st_on && A.ngrav && (A.ngrav == 2 || tgind) && end_enabled();
  g_it.one = one;
  if (!one)
  {
    k_int_pre<<<nblocks(n, 256), 256, 0, st>>>(n, nlow, f.out, d.divv, g_it.udot, g_it.uij, g_it.dhash);
    k_int_hp<<<nblocks(nown, 256), 256, 0, st>>>(nown, nlow, d.out, d.hp);
  }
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
    if (!g_kp.state)
    {
      CK(cudaMemcpyAsync(g_dir.divv, d.divv, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaEventRecord(g_dir.evD, g_dir.st));
      g_dir.dsent = true;
    }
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
  K.mvx = f.acc; K.mvy = f.acc + (size_t)n; K.mvz = f.acc + 2 * (size_t)n; K.mgx = f.acc + 3 * (size_t)n; K.mgy = f.acc + 4 * (size_t)n; K.mgz = f.acc + 5 * (size_t)n;
  if (acc_iszero(f, n)) K.mgx = 0;
  K.gout = g_it.gout; K.ginv = tgind ? tgind : g_it.ginv;
  K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz;
  K.drag = g_it.drag; K.ospin = g_it.ospin; K.tdrag = g_it.tdrag;
  K.vx = f.vx; K.vy = f.vy; K.vz = f.vz;      // (these and x, y are read by the drag: the values of this step, which the forces were made from)
  if (direct) { K.gd = g_dir.gd; K.gdn = g_dir.gcap; }
  if (beside) CK(cudaStreamWaitEvent(st, g_it.evL, 0));
  else if (g_it.balon && A.ngrav) CK(bal_queue(K, one ? f.inv : 0, d, st));
  if (one)
  {
    const int np = nblocks(n, ENB * ENK);
    EndK &Q = g_endk;
    Q.I = K;
    Q.E = enout_args(n, st);
    Q.I.hash = g_it.dhash;
    Q.fo = f.out; Q.inv = f.inv;
    Q.hp = d.hp; Q.divv = d.divv; Q.udot = g_it.udot; Q.uij = g_it.uij;
    Q.i1 = (float)(1.0 / A.cn[0]); Q.i2 = (float)(1.0 / A.cn[1]); Q.i3 = (float)(1.0 / A.cn[2]); Q.i4 = (float)(1.0 / A.cn[3]);
    Q.fw = g_it.dfw; Q.fm = g_it.dfm; Q.cap = g_it.cap;
    k_end<<<np, ENB, 0, st>>>(Q, g_en.part);
  }
  else k_int_acc<<<nblocks(n, 256), 256, 0, st>>>(K);
  CK(cudaGetLastError());
  if (direct && g_en.can && !one) enout_queue(n, st);
  if (direct)
  {
    CK(cudaEventRecord(g_dir.evA, st));
    CK(cudaStreamWaitEvent(g_dir.st, g_dir.evA, 0));
    g_it.gen = 0;
    if (K.gs && K.g1)
    {
      // (what it reads is not written before the next calculation)
      const int nb = nblocks(n, GEB);
      if ((size_t)nb > g_it.gecap)
      {
        cudaStreamSynchronize(g_dir.st);
        if (g_it.ge) cudaFreeHost(g_it.ge);
        g_it.ge = 0;
        g_it.gecap = 0;
        const size_t c = (size_t)nb + nb / 8 + 16;
        CK(cudaHostAlloc((void **)&g_it.ge, 2 * c * sizeof(double), cudaHostAllocMapped | cudaHostAllocPortable));
        CK(cudaHostGetDevicePointer((void **)&g_it.ged, g_it.ge, 0));
        if (!g_it.evE) CK(cudaEventCreateWithFlags(&g_it.evE, cudaEventDisableTiming));
        g_it.gecap = c;
      }
      k_int_gerr<<<nblocks(nb, 4), 128, 0, g_dir.st>>>(K, g_it.ged);
      CK(cudaGetLastError());
      CK(cudaEventRecord(g_it.evE, g_dir.st));
      g_it.gen = nb;
    }
    g_dir.held = g_dir.st_on;
    const double *a[3] = {g_it.dax, g_it.day, g_it.daz};
    if (!g_dir.held)
    {
      for (int k = 0; k < 3; k++) CK(cudaMemcpyAsync(g_dir.vdot[k], a[k], (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaEventRecord(g_dir.evV, g_dir.st));
    }
    if (g_kp.state) g_kp.frc = true;
    else
    {
      CK(cudaMemcpyAsync(g_dir.g[3], g_dir.gd + 3 * g_dir.gcap, (size_t)n * 8, cudaMemcpyDeviceToHost, g_dir.st));
      CK(cudaEventRecord(g_dir.evW, g_dir.st));
    }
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

// room for the arrays of a step (their length is that of the longest of the ones they take turns with); false: there is no memory, and Keep is off for the rest of the run
bool keep_room(int n)
{
  const Dev &d = g_dev[0];
  const FDev &f = g_fdev[0];
  const size_t need = std::max(std::max((size_t)std::max(d.ncap, d.nowncap), (size_t)f.ncap), std::max(g_it.cap, g_eos.cap));
  if (need <= g_kp.cap && n <= g_kp.nroom) return true;
  if (g_kp.state) keep_bring();      // (without room the next step is written over this one)
  cudaStreamSynchronize(d.st);
  cudaStreamSynchronize(d.st2);
  if (g_eos.st) cudaStreamSynchronize(g_eos.st);
  for (int k = 0; k < 11; k++) dfree(g_kp.st[k]);
  dfree(g_kp.hrec); dfree(g_kp.por2); dfree(g_kp.temp);
  g_kp.cap = 0;
  g_kp.nroom = 0;
  bool ok = true;
  for (int k = 0; k < 11 && ok; k++) ok = cudaMalloc((void **)&g_kp.st[k], need * 8) == cudaSuccess;
  if (ok) ok = cudaMalloc((void **)&g_kp.hrec, need * sizeof(HRec)) == cudaSuccess;
  if (ok) ok = cudaMalloc((void **)&g_kp.por2, need * 8) == cudaSuccess;
  if (ok) ok = cudaMalloc((void **)&g_kp.temp, need * 8) == cudaSuccess;
  if (!ok)
  {
    cudaGetLastError();
    for (int k = 0; k < 11; k++) dfree(g_kp.st[k]);
    dfree(g_kp.hrec); dfree(g_kp.por2); dfree(g_kp.temp);
    g_kp.off = true;
    fprintf(stderr, "StarSmasher (SPH on the GPU): no memory on the device to leave the particles there between the steps: they are copied to the CPU at every step\n");
    return false;
  }
  g_kp.cap = need;
  g_kp.nroom = n;
  return true;
}

// the CPU wants the arrays of this step that are on the device only (see Keep)
void keep_bring()
{
  if (!g_kp.state && !g_kp.res && !g_kp.eos && !g_kp.frc) return;
  if (g_kp.state) g_kp.n_bring++;      // (once a step: the results can follow the particles)
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  const size_t n = (size_t)g_kp.n;
  // (this is not done often: whatever is queued is waited for)
  cudaError_t e = cudaSetDevice(d.id);
  if (e == cudaSuccess) e = cudaStreamSynchronize(d.st);
  if (e == cudaSuccess) e = cudaStreamSynchronize(d.st2);
  if (e == cudaSuccess && g_eos.st) e = cudaStreamSynchronize(g_eos.st);
  if (e == cudaSuccess && g_dir.st) e = cudaStreamSynchronize(g_dir.st);
  auto get = [&](void *to, const void *from, size_t bytes) { if (e == cudaSuccess) e = cudaMemcpy(to, from, bytes, cudaMemcpyDeviceToHost); };
  if (g_kp.state)
  {
    const double *now[11] = {d.x, d.y, d.z, f.vx, f.vy, f.vz, d.u, g_it.vxo, g_it.vyo, g_it.vzo, g_it.uo};
    for (int k = 0; k < 11; k++) get(g_dir.sv[k], g_kp.gone_st ? g_kp.st[k] : now[k], n * 8);
    // (div v: of this step once its forces are made, before that of the step before, from which the CPU guesses h; and so the smoothing lengths)
    get(g_dir.divv, d.divv, n * 8);
    if (e == cudaSuccess && g_kp.gone_st && g_few.ran) e = few_divv(g_dir.divv);
    if (!g_kp.res) get(g_kp.hp, d.hp, n * 8);
  }
  if (g_kp.res)
  {
    const double *hd = (const double *)(g_kp.gone_h ? g_kp.hrec : d.hrecd);
    get(g_kp.hp, hd, n * 8);
    get(g_kp.rho, hd + n, n * 8);
    get(g_kp.nn, hd + 2 * n, n * 4);
  }
  if (g_kp.eos)
  {
    get(g_dir.por2, g_kp.gone_eos ? g_kp.por2 : f.por2, n * 8);
    get(g_dir.temp, g_kp.gone_eos ? g_kp.temp : g_eos.dtemp, n * 8);
  }
  if (g_kp.frc)
  {
    get(g_dir.g[3], g_dir.gd + 3 * g_dir.gcap, n * 8);
    if (e == cudaSuccess) e = cudaEventRecord(g_dir.evW, g_dir.st);
  }
  if (e != cudaSuccess) direct_stop("the particles", e);
  g_kp.state = g_kp.res = g_kp.eos = g_kp.frc = false;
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
  int prec = 0;                     // ngpusphprec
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

// Each particle makes both terms of its pairs (see Rec): in single precision, if the smoothing lengths left the records of their groups (nothing that depends on what happened before, like the size of a
// buffer, may decide it: the last digits are others)
bool both_ok(int prec)
{
  return prec && g_dev[0].lplace;
}
// The forces by records leave the sums of the gravity correction and of the viscosity zero (they are in the first three): cleared once, and again after another kernel has written in that buffer
void acc_zero(FDev &f, int n, cudaStream_t st)
{
  if (acc_iszero(f, n)) return;
  CK(cudaMemsetAsync(f.acc + 3 * (size_t)n, 0, 3 * (size_t)n * sizeof(double), st));
  const int k = f.gz[0] == f.acc || (f.gz[1] != f.acc && f.gz[0] != f.acc2) ? 0 : 1;
  f.gz[k] = f.acc; f.gzn[k] = n;
}
void acc_other(FDev &f) { for (int k = 0; k < 2; k++) if (f.gz[k] == f.acc) f.gz[k] = 0; }

void both_view(FView &V, FDev &f, cudaStream_t st)
{
  Dev &d = g_dev[0];
  if (10 * (size_t)V.n > f.fixcap)      // (6 numbers of 8 bytes for each particle and 8 of 4 bytes)
  {
    cudaStreamSynchronize(st);
    f.fixcap = 0;
    dfree(f.fix);
    dmalloc(f.fix, 10 * (size_t)std::max(V.n, f.ncap));
    f.fixcap = 10 * (size_t)std::max(V.n, f.ncap);
  }
  V.both = 1;
  V.samet = V.P.hfloor == 0.0 ? 1 : 0;
  V.an = forms_on(V.P.hfloor) ? 1 : 0;
  V.pq = f.pf;
  V.fix = f.fix;
  V.raw = (float4 *)(f.fix + 6 * (size_t)V.n);
  V.frec = d.frec; V.flo = d.flo; V.v4 = d.v4; V.own = d.own; V.recs = d.recs; V.sgc = d.sgc; V.recq = d.recq; V.ulist = d.ulist; V.uidx = d.uidx;
  V.nch = (V.n + V.sch - 1) / V.sch;
  V.wb = g_it.arm.few > 0 && (size_t)V.n <= g_few.cap ? g_few.wb : 0;
  V.stf = V.wb ? g_few.stf : 0; V.stu = g_few.stu; V.stt = g_few.stt;
}
template <class F>
int warps_of(const Dev &d, F *const kernel)
{
  int occ = 0;
  CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kernel, 32, 0));
  return std::max(1, std::min(std::max(occ, 1) * d.nsm, nblocks(d.nowncap, SG_T)));
}
// the two loops (all: the first one is to be made for every record; else k_solve_sg has made it, but for the records in recq).  eos: the pressures of the step are to be made too; g_eos.ev is recorded
// then when they, and the places of the particles, are there
void both_queue(const FView &V, bool all, cudaStream_t st, bool eos)
{
  const int n = V.n;
  Dev &d = g_dev[0];
  if (all) k_rvel<<<nblocks(n, 256), 256, 0, st>>>(V);
  if (V.an) k_rown<true><<<all ? warps_of(d, k_rown<true>) : 64, 32, 0, st>>>(V, all ? 1 : 0);
  else k_rown<false><<<all ? warps_of(d, k_rown<false>) : 64, 32, 0, st>>>(V, all ? 1 : 0);
  const RpEos E = {eos ? 1 : 0, g_eos.p, g_fdev[0].u, g_eos.drmu, g_fdev[0].por2, g_eos.dtemp};
  k_rpack<<<nblocks(n, 256), 256, 0, st>>>(V, E);
  if (eos)
  {
    CK(cudaEventRecord(g_eos.ev, st));
    CK(cudaStreamWaitEvent(g_eos.st, g_eos.ev, 0));
  }
  if (V.stf)
  {
    CK(cudaMemsetAsync(V.stf, 0, (size_t)n * 4, st));
    CK(cudaMemsetAsync(V.stu, 0, (size_t)n * 8, st));
    if (V.an) k_rsum<true, true><<<warps_of(d, k_rsum<true, true>), 32, 0, st>>>(V);
    else k_rsum<false, true><<<warps_of(d, k_rsum<false, true>), 32, 0, st>>>(V);
  }
  else if (V.an) k_rsum<true, false><<<warps_of(d, k_rsum<true, false>), 32, 0, st>>>(V);
  else k_rsum<false, false><<<warps_of(d, k_rsum<false, false>), 32, 0, st>>>(V);
  k_rend<<<nblocks(n, 256), 256, 0, st>>>(V);
  CK(cudaGetLastError());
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

// the pressures and the temperatures on their way to the CPU (with Direct the forces queue them, see there)
void eos_copies(int n)
{
  if (g_dir.on) return;
  CK(cudaMemcpyAsync(g_eos.hback, g_fdev[0].por2, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
  CK(cudaMemcpyAsync(g_eos.hback + n, g_eos.dtemp, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
}

void ahead_queue(Dev &d, FDev &f, int n, int nch, int ch)
{
  g_fa.valid = false;
  const bool both = both_ok(g_fa.prec);
  if (!fa_enabled() || !g_fa.can || !f.x || !f.stc || n > f.ncap || n > f.ntcap || (size_t)n > g_eos.cap || g_eos.hmu.size() != (size_t)n) return;
  if (!both && (f.fastdp < 0 || ((f.fastdp > 0 || g_fa.prec) && !f.st3))) return;
  int tb = 1;
  while ((1LL << tb) <= (long long)n) tb++;
  // (a quarter more than the step before needed; the bits of a place in a list are what this takes)
  int res = g_fa.nnmax + g_fa.nnmax / 4 > FLRES ? g_fa.nnmax + g_fa.nnmax / 4 : FLRES, lb = 1;
  while ((1 << lb) <= res) lb++;
  if (!both && tb + lb > 31) return;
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
  CK(cudaMemsetAsync(f.nlarge, 0, NFLARGE * sizeof(int), st));
  if (g_kp.gone_st) { std::swap(f.por2, g_kp.por2); std::swap(g_eos.dtemp, g_kp.temp); g_kp.gone_eos = true; }
  if (both) acc_zero(f, n, st);      // (k_rpack makes the pressures, and k_rsum writes every sum)
  else
  {
    acc_other(f);
    CK(cudaMemsetAsync(f.acc, 0, 6 * (size_t)n * sizeof(double), st));
    CK(cudaMemsetAsync(g_eos.dlist, 0, EOSHEAD * sizeof(int), st));
    k_eos<<<nblocks(n, 256), 256, 0, st>>>(n, d.out, f.u, g_eos.dmu, g_eos.drmu, g_eos.p, f.por2, g_eos.dtemp, g_eos.dlist, 1, g_fa.prec);
    CK(cudaEventRecord(g_eos.ev, st));
    CK(cudaStreamWaitEvent(g_eos.st, g_eos.ev, 0));
    eos_copies(n);
  }
  if (!both) plain_lists(d, ch, st);
  if (!both) k_fcontig<<<nblocks(n, 256), 256, 0, st>>>(n, 1, f.tp, f.tiw);
  if (g_fa.prec && !both) k_fpack_sp<<<nblocks(n, 256), 256, 0, st>>>(n, f.pos, f.vel, f.pf, f.pf + 2 * f.ncap);
  if (!both)
  {
    CK(cudaMemsetAsync(f.inv, 0xff, (size_t)n * sizeof(int), st));
    k_finv<<<nblocks(n, 256), 256, 0, st>>>(n, 0, d.out, f.inv);
  }
  FView &V = g_fa.V;
  memset(&V, 0, sizeof V);
  V.n = n; V.nts = n; V.t0 = 0;
  V.pos = f.pos; V.vel = f.vel; V.por2 = f.por2; V.tpar = f.tpar;
  V.inv = f.inv; V.sout = d.out; V.sch = ch; V.lcap = g_lcap; V.ucap = g_ucap;
  V.list = d.list; V.act = f.act; V.tp = f.tp; V.tiw = f.tiw; V.eoff = f.eoff;
  V.dw = f.dw; V.dg = f.dg; 
  V.prec = g_fa.prec; V.cub = f.cub; V.pf = f.pf; V.vf = f.pf + 2 * f.ncap; V.cs = (float2 *)f.c; V.ct = (float2 *)f.c + f.ccap;
  V.P = g_fa.P; V.P.ctab = d.ctab; V.P.c4 = 4.0 * d.ctab;
  V.c = f.c; V.key = f.ka; V.et = f.et; V.val = f.va; V.skey = f.kb; V.sval = f.vb;
  V.acc = f.acc; V.out = f.out; V.nlarge = f.nlarge; V.longq = f.longq;
  V.q0 = 0; V.q1 = n; V.contig = 1; V.p0 = 1;
  V.vpack = 1; V.kshift = lb;
  V.ahead = 1; V.res = res; V.ecap = (long long)f.ecap; V.ccap = (long long)f.ccap; V.nw = (n + 1 + 31) / 32;
  V.cil = f.fastdp > 0 || g_fa.prec ? 1 : 0;
  V.wbase = f.wbase;
  g_fa.nsort = 0;
  if (both)
  {
    both_view(V, f, st);
    g_eos.hlist[0] = g_eos.hlist[1] = 0;      // (nothing is left to the CPU)
    both_queue(V, g_forf.vx == 0, st, true);
    eos_copies(n);
    g_fa.keys = false;
    g_fa.n = n;
    g_fa.ch = ch;
    g_fa.valid = true;
    g_fa.n_queued++;
    return;
  }
  g_fa.keys = f.fastdp > 0 || g_fa.prec;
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
  if (V.prec) k_fpair_long_sp<<<FLBLK, 32, 0, g_fa.st>>>(V);
  else k_fpair_long<<<FLBLK, 32, 0, g_fa.st>>>(V);
  CK(cudaEventRecord(g_fa.evl, g_fa.st));
  if (V.prec) k_fpair_sp<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
  else k_fpair<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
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
  if (g_fa.V.both && !psrec.empty()) return false;      // (the first loop has read the lists of the particles that the CPU solved)
  if (!g_fa.V.both && g_fa.nnmax > g_fa.V.res) return false;
  CK(cudaSetDevice(g_dev[0].id));
  if (g_fa.V.both) return true;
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

// The bytes of the work space of the sums of the counts
size_t scan_room(size_t ntcap, size_t ncap)
{
  size_t b2 = 0, b3 = 0;
  CK(cub::DeviceScan::ExclusiveSum(NULL, b2, (int *)0, (int *)0, (int)ntcap + 1));
  CK(cub::DeviceScan::ExclusiveSum(NULL, b3, (int *)0, (int *)0, (int)ncap));
  return std::max(b2, b3);
}

// The arrays of the entries, those of their coefficients and the work space of their sort are 40% of what a run with ngpusphprec=2 holds on the device (2.8 of 7.1 GB with 1.4 million particles), and
// only its first call uses them: the CPU has found the first smoothing lengths, and there are no records of groups (see both_ok).  They are given back after it.  A call that needs them again finds
// them too small and makes all the buffers again; the third time they stay
void entries_free(FDev &f)
{
  const size_t e = 1024, c = 2 * e, b = scan_room(f.ntcap, f.ncap) + 256;
  if (f.ecap <= e || f.nfreed >= 2) return;
  f.nfreed++;
  // (the small ones are made first: if there is no memory for them the old ones stay, and it is not an error)
  void *nw[7], **at[7] = {(void **)&f.ka, (void **)&f.kb, (void **)&f.va, (void **)&f.vb, (void **)&f.et, (void **)&f.c, &f.tmp};
  const size_t bytes[7] = {e * sizeof(int), e * sizeof(int), e * sizeof(int), e * sizeof(int), e * sizeof(int), c * sizeof(double2), b};
  for (int k = 0; k < 7; k++)
    if (cudaMalloc(&nw[k], bytes[k]) != cudaSuccess)
    {
      cudaGetLastError();
      while (--k >= 0) cudaFree(nw[k]);
      return;
    }
  for (int k = 0; k < 7; k++) { dfree(*at[k]); *at[k] = nw[k]; }      // (cudaFree waits for the kernels that read them)
  f.ecap = e;
  f.ccap = c;
  f.tmpbytes = b;
}

// The places that the pair kernel left (see FAhead): the records and the lists of the particles that the CPU solved go to the device, and the pressures of these and of those that k_eos listed;
// then their terms and, where the keys are made apart, their keys and the sort.
void ahead_rest(Dev &d, FDev &f, FView &V, int nflag, size_t o_prec, size_t o_pidx, size_t o_plist, const std::vector<SphOut> &psrec, size_t nlist)
{
  V = g_fa.V;
  V.nent = f.hE[0];
  g_fa.n_used++;
  if (V.both)
  {
    g_fa.later = false;
    return;
  }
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
    if (nlist > 0) h2d_staged(d.list + (size_t)V.nts * g_lcap, o_plist, nlist * sizeof(int), sf, "the lists of the particles solved by the CPU");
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
    if (W.prec) k_fpair_some_sp<<<m, 32, 0, sf>>>(W, m, g_eos.dlist + EOSHEAD, g_eos.dval);
    else k_fpair_some<<<m, 32, 0, sf>>>(W, m, g_eos.dlist + EOSHEAD, g_eos.dval);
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
// stream that may still have work of its own (tsrc_eva; with the forces in advance g_fa.evp, or g_eos.ev).  SPHGPU_NOTREESRC=1 turns it off (the same bits).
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

// SPHGPU_NOOWNEARLY=1: the first loop of the forces is not made with the smoothing lengths (the same bits)
bool own_early()
{
  static const bool e = getenv("SPHGPU_NOOWNEARLY") == NULL;
  return e;
}

// Stage B: the corrector of this step, the predictor of the next one with the sum of the check, the tree of boxes and the kernel of the smoothing lengths of the next step, and the copies
// of its results if the call that collects them will want them.  dt is the step of the next one.
// (dtp: not 0 if dt is not known yet: it will be there on the device when the kernels run, and dthnew is half of it)
// In two parts: int_launch_step has the kernel of the step, int_launch_rest the others.  (nfew>0) The first one may be queued when only the device knows how many particles are to make short steps (led), and is
// made once more if the CPU wants another step: nothing of this step has been written over until the second part
struct IntPart { IntK K; bool keep, fastdrain, pack, start; };
IntPart g_part;
void int_launch_file(double dt, double dthnew, const double *dtp);
void int_launch_step(double dt, double dthnew, const double *dtp, bool led)
{
  IntArm &A = g_it.arm;
  const int n = A.n, nlow = A.nlow, nup = A.nup, nown = nup - nlow;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  CK(cudaSetDevice(d.id));
  cudaStream_t st = d.st;
  IntK &K = g_part.K;
  memset(&K, 0, sizeof K);
  K.n = n;
  K.ax = g_it.dax; K.ay = g_it.day; K.az = g_it.daz;
  K.udot = g_it.udot; K.am = d.am; K.hp = d.hp; K.divv = d.divv;
  K.x = d.x; K.y = d.y; K.z = d.z; K.u = d.u; K.fu = f.u; K.vx = f.vx; K.vy = f.vy; K.vz = f.vz;
  K.vxo = g_it.vxo; K.vyo = g_it.vyo; K.vzo = g_it.vzo; K.uo = g_it.uo;
  if (g_it.heat)
  {
    K.heat = g_it.heat; K.mvx = f.acc; K.mvy = f.acc + (size_t)n; K.mvz = f.acc + 2 * (size_t)n;
    if (!acc_iszero(f, n)) { K.mgx = f.acc + 3 * (size_t)n; K.mgy = f.acc + 4 * (size_t)n; K.mgz = f.acc + 5 * (size_t)n; }
  }
  // (the arrays of this step may be wanted still, see Keep: the next step goes in others, which take their place)
  double **now[11] = {&d.x, &d.y, &d.z, &f.vx, &f.vy, &f.vz, &d.u, &g_it.vxo, &g_it.vyo, &g_it.vzo, &g_it.uo};
  const bool keep = g_kp.want && g_dir.got && keep_enabled() && keep_room(n);
  for (int k = 0; k < 11; k++) K.o[k] = keep ? g_kp.st[k] : *now[k];
  K.dth = A.dth; K.dthnew = dthnew; K.dt = dt; K.dtp = dtp;
  K.vp = g_it.vp; K.vkept = g_it.vkept; K.vdt2 = g_it.vdt2;
  for (int a = 0; a < 6; a++) K.pa[a] = g_it.vp > 1 ? g_it.pa[3 * g_it.ps[a / 3] + a % 3] : 0;
  for (int a = 0; a < 3; a++) K.pw[a] = g_it.vp > 1 ? g_it.pa[3 * g_it.ps[2] + a] : 0;
  K.hash = g_it.dhash;
  if (g_it.tieq) { K.sl = g_tie.sl; K.tr = g_tie.tr; K.rs = g_tie.rs; K.rscal = g_tie.hd->rscal; }
  g_it.tieq = false;
  if (g_it.check) { K.wax = g_it.dax; K.way = g_it.day; K.waz = g_it.daz; K.wud = g_it.udot; }
  // the velocities and u for the forces of the next step, packed (see gpu_sph_fearly_), only if the call that collects this one will let them be used; and what the build of the next step can start from
  const bool fastdrain = fast_drain_enabled() && A.skiplist != 0 && nown > 0, pack = fastdrain && fe_enabled();
  static const bool nostart = getenv("SPHGPU_NOSTART") != NULL;
  const bool start = pack && !nostart && g_prec >= 2 && nown == n && d.v4 && d.flocap >= (size_t)n;
  if (pack) { K.pos = f.pos; K.vel = f.vel; }
  if (start) K.box = d.bbpart;
  if (A.few > 0) few_begin(K, dt, st, led);
  k_int_step<<<nblocks(n, 256), 256, 0, st>>>(K);
  CK(cudaGetLastError());
  if (led && g_it.vp > 1) g_it.ptag[g_it.ps[2]] = -9;      // (written over)
  g_part.keep = keep; g_part.fastdrain = fastdrain; g_part.pack = pack; g_part.start = start;
  if (A.few <= 0) int_launch_file(dt, dthnew, dtp);
}
// what a snapshot at the end of this step holds, if the next one has the length dt (see IntState::ff).  Behind int_launch_step, whose arguments it takes, and before int_launch_rest: that one queues the
// forces of the next step, which are written over those of this one.  With nfew>0 the run may go on with a long step: the snapshot is that of a run that goes on with the usual one, and the steps are
// those of a run without snapshots
void int_launch_file(double dt, double dthnew, const double *dtp)
{
  const IntArm &A = g_it.arm;
  const int num = A.file == 2 ? FFN : FFL;
  if (!A.file || !g_it.ff || g_it.ffcap < (size_t)A.n || g_it.ffnum < num || !g_part.keep) return;
  cudaStream_t st = g_dev[0].st;
  IntK K = g_part.K;
  K.dt = dt; K.dthnew = dthnew; K.dtp = dtp;
  if (A.few > 0) few_file(K, dt, st);
  k_int_file<<<nblocks(A.n, 256), 256, 0, st>>>(K, g_it.ff, g_it.ffcap, num);
  CK(cudaGetLastError());
  CK(cudaEventRecord(g_it.evM, st));
  g_it.ffok = true;
  g_it.ffdt = dtp ? -1.0 : dt;
}
void int_launch_rest(double dt, const double *dtp)
{
  IntArm &A = g_it.arm;
  const int n = A.n, nlow = A.nlow, nup = A.nup, nown = nup - nlow;
  Dev &d = g_dev[0];
  FDev &f = g_fdev[0];
  CK(cudaSetDevice(d.id));
  cudaStream_t st = d.st;
  const bool keep = g_part.keep, fastdrain = g_part.fastdrain, pack = g_part.pack, start = g_part.start;
  double **now[11] = {&d.x, &d.y, &d.z, &f.vx, &f.vy, &f.vz, &d.u, &g_it.vxo, &g_it.vyo, &g_it.vzo, &g_it.uo};
  if (A.few > 0) g_few.stt = (float)(dt * dt);
  const int more = A.few > 0 ? few_run(g_part.K, dt, st) : 0;
  g_kp.gone_st = keep;
  g_kp.gone_h = g_kp.gone_eos = false;
  if (keep) for (int k = 0; k < 11; k++) std::swap(*now[k], g_kp.st[k]);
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
  // (the first loop of the forces, with the smoothing lengths: the velocities of the next step are those that the predictor has just made)
  g_forf = ForF{A.skiplist != 0, 0, 0, 0, 0, 0};
  if (g_fa.can && own_early()) { g_forf.vx = f.vx; g_forf.vy = f.vy; g_forf.vz = f.vz; g_forf.cub = f.cub; g_forf.nav3 = g_fa.P.nav3; }
  const Start S = {f.pos, f.vel, g_forf.vx != 0, more};
  upload_and_build(d, n, nlow, nup, 0, 0, 0, 0, 0, 0, 0, g_order.next, true, start ? &S : 0);
  CK(cudaEventRecord(g_it.evB, st));
  const int vmode = verlet_prep(1, n, nlow, nown, A.skin);
  g_it.vmode = vmode;
  g_start = start;
  launch_all(1, n, nlow, nup, ph, vmode, A.skin, nown, ch, 0);
  g_start = false;
  if (fastdrain && keep) { std::swap(d.hrecd, g_kp.hrec); g_kp.gone_h = true; }
  if (fastdrain) queue_results(d, nown, nlow, nch);
  g_it.fe_pack = pack;
  if (pack && nown == n) ahead_queue(d, f, n, nch, ch);
  g_it.adopt = false;
  g_it.n = n; g_it.nlow = nlow; g_it.nup = nup; g_it.dt = dt; g_it.skin = A.skin; g_it.skiplist = A.skiplist; g_it.hfloor = A.hfloor; g_it.nnopt = A.nnopt; g_it.nselfg = A.nselfg;
  g_it.ch = ch; g_it.hold = g_order.next;
  g_it.n_go++;
  g_it.f_ok = false;
  g_it.ginv_valid = false;
}
void int_launch(double dt, double dthnew, const double *dtp)
{
  int_launch_step(dt, dthnew, dtp, false);
  int_launch_rest(dt, dtp);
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
  int_discard(g_dir.got);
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
  g_it.tieq = false;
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
    static long ncall = 0;
    ncall++;
    const int wrong = g_it.dtwrong > 0 && ncall % g_it.dtwrong == 0;
    if (g_it.one)
    {
      k_end_last<<<2, 256, 0, st>>>(g_endk, nblocks(n, ENB * ENK), g_en.part, g_en.hd, A.cn[0], A.cn[1], A.cn[2], A.cn[3], A.dtforce, wrong, g_it.ddt, g_it.hcandd, g_it.hflagd);
      CK(cudaGetLastError());
      CK(cudaEventRecord(g_en.ev, st));
      if (A.tie > 0) tie_queue(n, st);
      if (A.few > 0) few_queue(n, st, true);
      CK(cudaEventRecord(g_it.evC, st));
      if (A.few > 0) few_queue_new(n, st);
      g_en.valid = true;
      g_it.early_wait = true;
      return;
    }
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
    k_cand_dt<<<1, 32, 0, st>>>(g_it.dcand, g_it.dflag, A.cn[0], A.cn[1], A.cn[2], A.cn[3], A.dtforce, wrong, g_it.ddt);
    k_cand_publish<<<1, 256, 0, st>>>(g_it.dcand, g_it.dflag, g_it.ddt, g_it.hcandd, g_it.hflagd);
    CK(cudaGetLastError());
    if (A.tie > 0) tie_queue(n, st);
    if (A.few > 0) few_queue(n, st, true);
    CK(cudaEventRecord(g_it.evC, st));
    if (A.few > 0) few_queue_new(n, st);
    g_it.early_wait = true;
  }
  catch (const SphError &e) { int_early_error(e); }
}

// the call of the next step queued behind the candidates at once, with the step that the device makes of them (k_cand_dt): the device does not wait for the CPU to look at them.  int_early_go
// then finds whether it was the right one
void int_early_launch()
{
  if (!g_it.early_wait || g_it.launched || !g_it.dtdev || !g_it.dt_trust || g_few.led) return;
  static const bool nolead = getenv("SPHGPU_NOFEWLEAD") != NULL;
  try
  {
    CK(cudaSetDevice(g_dev[0].id));
    if (g_it.arm.few > 0)
    {
      // (nfew>0: the kernel of the step only, see int_launch_step: the CPU has to know how many particles there are for the others)
      if (nolead || !few_can() || !keep_enabled() || !keep_room(g_it.arm.n)) return;
      CK(cudaMemcpyAsync(g_few.hash, g_it.dhash, sizeof(unsigned long long), cudaMemcpyDeviceToDevice, g_dev[0].st));
      int_launch_step(1.0, 0.5, &g_few.hd->dt, true);
      g_few.led = true;
      return;
    }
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
    // (nfew>0: a long step cannot be begun but here.  If the visit of the gravity had no room its results were not the right ones; it has been made again, and so is the end of this step, so that the
    // steps are the same ones whatever room there was)
    if (A.few > 0 && A.ngrav == 1 && !g_it.launched && gpu_tree_redo_())
    {
      int_early_queue();
      if (g_it.early_wait) return int_early_go(wait);
      // (it has not been queued again: what the CPU has got of the first one is not right, and the CPU makes the accelerations when it hears that the visit was made again, see gpusph_dend)
      for (int k = 0; k < 3; k++) if (!g_it.ghok[k]) g_it.ghid[k] = -1;
      g_it.pending = false;
      g_it.tieq = false;
      gpu_tree_redone_();
      return;
    }
    const int flags = g_it.hflag[0];
    int m = g_it.hflag[1], ok = 0;
    double dt = 0.0;
    // (not a case for the candidates: a value that is not a number, a point particle, too many particles equal to the smallest)
    if (flags == 0 && m > 0 && m <= NCAND && A.cb) A.cb(&m, g_it.hcand, &dt, &ok);
    if (refused(-1)) ok = 0;
    // (ntie>0: the step that the device has made from the shortest limit, if that is the CPU's too)
    if (ok && A.tie > 0 && (g_tie.hh->bad || memcmp(&dt, &g_tie.hh->dtmin, 8) != 0)) ok = 0;
    const bool right = ok && memcmp(&dt, &g_it.hcand[12 * NCAND], 8) == 0;
    if (right && A.tie > 0)
    {
      dt = g_tie.hh->dt;
      int nt = g_tie.hh->nt;
      if (A.tcb) A.tcb(&dt, &nt);
    }
    const double usual = dt;
    if (right && A.few > 0) few_ask(dt);
    g_it.dt_trust = right;
    if (ok && !right) g_it.n_dtwrong++;
    if (g_it.launched && !right)
    {
      // what the device went on with is not used; its arrays are not those of this step any more, so the next step starts from the CPU's
      // (the accelerations of this step are right, and so is its gravity, which the CPU will not ask for: gr_note in gravrate.f90)
      g_it.launched = false;
      int_discard(g_dir.got);
      g_it.n_eref++;
      return;
    }
    if (!ok)
    {
      // the call is made after tstep, as without this.  (The gravity that it has kept may not be the final one, if the CPU is to give its own)
      if (!g_dir.got) for (int k = 0; k < 3; k++) if (!g_it.ghok[k]) g_it.ghid[k] = -1;
      g_it.pending = false;
      g_it.tieq = false;
      g_it.n_eref++;
      return;
    }
    if (g_it.launched) g_it.dt = dt;
    else
    {
      g_it.moved = true;
      const bool led = g_few.led && memcmp(&dt, &g_few.hh->dt, 8) == 0;
      if (g_few.led && !led) CK(cudaMemcpyAsync(g_it.dhash, g_few.hash, sizeof(unsigned long long), cudaMemcpyDeviceToDevice, g_dev[0].st));
      if (!led) int_launch_step(dt, 0.5 * dt, 0, false);
      g_few.led = false;
      if (A.few > 0 && A.ft + 0.5 * usual >= A.ftw) int_launch_file(usual, 0.5 * usual, 0);
      int_launch_rest(dt, 0);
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
      if (g_kp.state) return;      // (the velocities of the CPU are not those of now, see Keep)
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
      g_form[0] = form_same(gtab, nt, 0) && form_same(dgdhtab, nt, 1) && form_same(wtab, nt, 2) && form_same(dwdhtab, nt, 3) && form_same(dphidhtab, nt, 4) ? 1 : 0;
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
        std::vector<float4> cg(2 * NCUB), cw(3 * NCUB);
        for (int q = 0; q < NCUB; q++)
        {
          cg[2 * q] = table_cubic(gtab, nt, q);
          cg[2 * q + 1] = table_cubic(dgdhtab, nt, q);
          cw[3 * q] = table_cubic(wtab, nt, q);
          cw[3 * q + 1] = table_cubic(dwdhtab, nt, q);
          cw[3 * q + 2] = table_cubic(dphidhtab, nt, q);
        }
        dfree(d.cubg); dfree(d.cubw);
        dmalloc(d.cubg, cg.size()); dmalloc(d.cubw, cw.size());
        copy_in(d.cubg, cg.data(), cg.size() * sizeof(float4));
        copy_in(d.cubw, cw.data(), cw.size() * sizeof(float4));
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
  // CUDA, 4 no memory, 5 the lists did not fit on the device and there is more room for them now: the call is to be made again (see
  // more_room).  With ierr 2 and 5 the arrays hp... may have been changed (the caller keeps the guesses of h).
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
    // the particles are on the device only, and may stay there if this call has nothing to do but wait for what the device has made (see Keep)
    if (g_kp.state && !(adopt && *skiplist_ != 0 && fast_drain_enabled() && g_dev.size() == 1 && g_dir.on)) keep_bring();
    const bool keep = g_kp.state;
    if (!keep) g_kp.gone_st = g_kp.gone_h = g_kp.gone_eos = false;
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
      if (keep) g_dir.got = g_dir.now = g_dir.held = false;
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
      if (!adopt)
      {
        g_forf = ForF{*skiplist_ != 0, 0, 0, 0, 0, 0};
        g_start = false;
        launch_all(ndev, n, nlow, nup, ph, vmode, skin, nown, ch, plev >= 2 ? &ev : 0);
      }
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
      g_kp.hp = hp; g_kp.rho = rho; g_kp.nn = nn; g_kp.n = n;
      if (!keep && fastdrain && g_dir.on) direct_results(g_dev[0], nown, nlow, H);
      g_rhoh_queued = fastdrain;
      // (the velocities and u for the forces are on the device already, packed, if the call made in advance did that: gpu_sph_fearly_ only says so)
      g_it.fe_ready = adopt && g_it.fe_pack && fastdrain;
      if (work && *work) (*work)();
      // (not before the work: if it asks for the particles, h comes with them as the guess that this call starts from, which the caller keeps for a call that has to be made again)
      if (keep) g_kp.res = true;
      if (!g_kp.state) state_here(true);
      g_rhoh_queued = false;
      if (fastdrain) drain_fast(g_dev[0], nown, nlow, ch, (nown + ch - 1) / ch, H, ltot, ierr, &nfl, &flagrec, g_fa.valid);
      else drain(nown, nlow, ch, H, ltot, ierr, &nfl, keepres ? &flagrec : 0);
      // (the CPU has something to solve: with ierr=2 all of it, from the smoothing lengths of before.  If the work has asked for the particles, the results follow them)
      if (*ierr != 0) g_kp.res = false;
      if (*ierr != 0 || nfl > 0 || !g_kp.state) keep_bring();
      // lists left on the device that the CPU needs after all (particles it has to solve itself): copy them now
      if (*ierr == 0 && *skiplist_ != 0 && nfl > 0 && !keepres) getlists(list, ierr);
      verlet_post(vmode, n, nlow, nown, skin, *ierr, plev);
      if (adopt)
      {
        g_it.pending = false;
        g_it.state_valid = (*ierr == 0);
        g_it.n_adopt++;
      }
      else g_it.state_valid = false;      // (the old velocities on the device, if there are any, are those of another step)
      if (g_order.step < 0) g_order.n = 0;
      else if (*ierr == 0) (g_order.last ? g_order.held : g_order.made)++;
      if (!adopt || *ierr != 0) ahead_drop();
      if (*ierr == 5) more_room();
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
      g_kp.res = false;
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
      g_form[1] = form_same(dwtab, nt, 5) && form_same(dgtab, nt, 6) ? 1 : 0;
      for (size_t k = 0; k < g_dev.size(); k++)
      {
        FDev &f = g_fdev[k];
        CK(cudaSetDevice(g_dev[k].id));
        dfree(f.dw); dfree(f.dg);
        dfree(f.cub);
        dmalloc(f.dw, nt); dmalloc(f.dg, nt); dmalloc(f.cub, 2 * NCUB);
        {
          std::vector<float4> a(2 * NCUB);
          for (int q = 0; q < NCUB; q++)
          {
            a[2 * q] = table_cubic(dwtab, nt, q);
            a[2 * q + 1] = table_cubic(dgtab, nt, q);
          }
          copy_in(f.cub, a.data(), a.size() * sizeof(float4));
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
    g_it.arm_used = false;
    if (g_dir.got) direct_quiet();
    g_dir.now = false;
    const int n = *n_, nt = *nt_, nloop = *nloop_, contig = *contig_, blocks = *blocks_, prec = *prec_ > 0 ? 1 : 0;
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
          const size_t pb = (size_t)slice_of(nt, ndev, k) * g_lcap;
          for (size_t a = 0; a < g_bs.frec[k].size(); a++)
          {
            const int o = g_bs.frec[k][a];
            const int i = d.hout[o].idx;
            SphOut r = d.hout[o];
            r.hp = hp[i]; r.rho = rho[i]; r.omega = om[i]; r.om0 = om0[i]; r.psi = psi[i]; r.wn = PATCHED; r.nn = nn[i]; r.flag = 0;
            r.first = (int)(pb + plist[k].size() - (size_t)(o / g_bs.ch) * g_bs.ch * g_lcap);
            for (int e = 0; e < nn[i]; e++) plist[k].push_back(g_dev[k].lplace ? -list[(size_t)first[i] + e] : list[(size_t)first[i] + e]);
            psrec[k].push_back(r);
            pidx[k].push_back(o);
          }
          if (pb + plist[k].size() > ((size_t)d.nowncap + d.chcap) * g_lcap || pb + plist[k].size() > 2000000000ULL) fits = false;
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
      const bool ahead = ahead_usable(P, useb && g_eos.on && ndev == 1 && prec == g_fa.V.prec && p0 == 1 && nt == n && g_fe.valid && g_fe.n == n, n, psrec[0]);
      if (!ahead) { ahead_drop(); keep_bring(); }
      // Each particle makes both terms of its pairs (both_queue): there are no entries, and no room is made for them (see entries_free)
      const bool noent = useb && ndev == 1 && contig && !blocks && p0 == 1 && nt == n && both_ok(prec);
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
        if (!ahead && !noent)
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
          f.gz[0] = f.gz[1] = 0;
          dmalloc(f.pos, ncap); dmalloc(f.vel, ncap); dmalloc(f.pf, 4 * ncap);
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
          size_t b1 = 0;
          CK(cub::DeviceRadixSort::SortPairs(NULL, b1, (int *)0, (int *)0, (int *)0, (int *)0, (int)ecap, 0, 32));
          f.tmpbytes = std::max(b1, scan_room(ntcap, ncap)) + 256;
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
        acc_other(f);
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
          if (!plist[k].empty()) h2d_staged(d.list + (size_t)slice_of(nt, ndev, k) * g_lcap, o_plist[k], plist[k].size() * sizeof(int), st, "the lists of the particles solved by the CPU");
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
          k_eos<<<nblocks(nt, 256), 256, 0, st>>>(nt, d.out, f.u, g_eos.dmu, g_eos.drmu, g_eos.p, f.por2, g_eos.dtemp, g_eos.dlist, 0, prec);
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
        V.dw = f.dw; V.dg = f.dg; 
        V.prec = prec; V.cub = f.cub; V.pf = f.pf; V.vf = f.pf + 2 * f.ncap; V.cs = (float2 *)f.c; V.ct = (float2 *)f.c + f.ccap;
        V.P = P; V.P.ctab = d.ctab; V.P.c4 = 4.0 * d.ctab;
        V.c = f.c; V.key = f.ka; V.et = f.et; V.val = f.va; V.skey = f.kb; V.sval = f.vb;
        V.acc = f.acc; V.out = f.out; V.nlarge = f.nlarge; V.longq = f.longq;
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
          k_ftpar_r<<<nblocks(sl, 256), 256, 0, st>>>(sl, g_bs.nlow, g_bs.ch, g_lcap, d.out, f.tpar);
#else
          CK(cudaMemsetAsync(f.inv, 0xff, (size_t)nt * sizeof(int), st));
          k_finv<<<nblocks(sl, 256), 256, 0, st>>>(sl, g_bs.nlow, d.out, f.inv);
          V.inv = f.inv; V.sout = d.out; V.sch = g_bs.ch; V.lcap = g_lcap; V.ucap = g_ucap;
#endif
        }
        if (mk) mark("f places", st);
        if (ndev == 1)
        {
          // (what the tree of the gravity reads is there: see tsrc_ev)
          if (!tsrc_eva) CK(cudaEventCreateWithFlags(&tsrc_eva, cudaEventDisableTiming));
          CK(cudaEventRecord(tsrc_eva, st));
        }
        if (noent)
        {
          both_view(V, f, st);
          if (!psrec[k].empty()) k_rpatch<<<nblocks((int)psrec[k].size(), 128), 128, 0, st>>>(V, (int)psrec[k].size(), f.pidx);
          continue;
        }
        if (useb && ndev == 1) plain_lists(d, g_bs.ch, st);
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
        const bool light = f.fastdp > 0 || prec, lay = light && ndev == 1;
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
        if (light && !cmp)
        {
          k_fnogas<<<nblocks(n, 256), 256, 0, st>>>(n, f.vel, f.nlarge + 2);
          CK(cudaMemcpyAsync(f.hE + 2, f.nlarge + 2, sizeof(int), cudaMemcpyDeviceToHost, st));
        }
        if (mk) mark("f count+scan", st);
      }
      // the pressures and the temperatures that were made in advance, to the arrays of the CPU (see Direct).  (Not before: ahead_rest has had the CPU make some of them, in the same arrays)
      const bool dpres = g_dir.on && ahead;
      if (dpres && g_kp.state) g_kp.eos = true;
      else if (dpres)
      {
        CK(cudaSetDevice(g_dev[0].id));
        CK(cudaMemcpyAsync(g_dir.por2, g_fdev[0].por2, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
        CK(cudaMemcpyAsync(g_dir.temp, g_eos.dtemp, (size_t)n * 8, cudaMemcpyDeviceToHost, g_eos.st));
      }
      // the rest of the results straight to the arrays of the CPU too, if everything goes as it should: the copies that only the other way needs are left out, and made below when it does not
      // (g_eos.late: the gravity is queued behind the forces, below; a predicted one needs nothing)
      g_dir.now = g_dir.on && g_dir.ask && eos && (g_eos.late || g_it.arm.ngrav == 2) && useb && ndev == 1 && contig && !blocks && p0 == 1 && used[0] && nts[0] == nt && nt == n && g_fdev[0].acc2 && g_it.arm.armed &&
                  g_it.arm.n == n && (g_it.arm.ngrav == 1 ? g_it.gevery == 1 || g_it.gw == 0.0 || int_grav_held(n, 1) : g_it.arm.ngrav == 2 && int_grav_held(n, 0)) && (g_it.gevery == 1 || rate_enabled());
      if (!g_dir.now) keep_bring();
      g_en.valid = false;
      g_en.can = g_kp.want && keep_enabled() && g_dir.now && ahead && g_bs.nflag == 0 && g_eos.hlist[0] == 0 && g_eos.hlist[1] == 0;
      auto results_streams = [&](FDev &f) {
        if (f.evp) return;
        CK(cudaStreamCreateWithFlags(&f.stc, cudaStreamNonBlocking));
        CK(cudaEventCreateWithFlags(&f.evp, cudaEventDisableTiming));
        for (int q = 0; q < FSLICES; q++) CK(cudaEventCreateWithFlags(&f.evs[q], cudaEventDisableTiming));
      };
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
        if (V.both)
        {
          ent[k] = 1;
          if (!ahead) both_queue(V, true, st, false);
          if (mk) mark("f pairs", st);
          results_streams(f);
          CK(cudaEventRecord(f.evp, st));
          for (int q = 0; q < FSLICES; q++) CK(cudaEventRecord(f.evs[q], st));
          CK(cudaStreamWaitEvent(f.stc, f.evp, 0));
          if (!g_dir.now)
          {
            CK(cudaMemcpyAsync(f.hout, f.out, (size_t)nts[k] * sizeof(FOut), cudaMemcpyDeviceToHost, f.stc));
            CK(cudaMemcpyAsync(f.hacc, f.acc, 6 * (size_t)n * sizeof(double), cudaMemcpyDeviceToHost, f.stc));
          }
          CK(cudaMemcpyAsync(f.hnlarge, f.nlarge, sizeof(int), cudaMemcpyDeviceToHost, f.stc));
          if (mk) mark("f d2h", f.stc);
          continue;
        }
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
          V.cil = ((f.fastdp > 0 || prec) && ndev == 1 && V.vpack && ent[k] < 1000000000LL && f.hE[3] >= 0 && (size_t)f.hE[3] <= f.ccap) ? 1 : 0;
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
        if (!ahead && (f.fastdp || prec) && f.hE[2] == 0 && !blocks && !cmp && ent[k] > 0)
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
        else if (prec)
        {
          k_fpack_sp<<<nblocks(n, 256), 256, 0, st>>>(n, f.pos, f.vel, f.pf, f.pf + 2 * f.ncap);
          if (V.longq) k_fpair_long_sp<<<FLBLK, 32, 0, st>>>(V);
          k_fpair_sp<<<nblocks(nts[k], FTHR), FTHR, 0, st>>>(V);
        }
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
          results_streams(f);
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
            for (int sl = 0; sl < FSLICES; sl++)
            {
              V.q0 = (int)(((long long)n * sl) / FSLICES); V.q1 = (int)(((long long)n * (sl + 1)) / FSLICES);
              if (V.q1 > V.q0 && prec) k_fscat_sp<<<nblocks(V.q1 - V.q0, FTHR), FTHR, 0, st>>>(V);
              else if (V.q1 > V.q0) k_fscat<<<nblocks(V.q1 - V.q0, FTHR), FTHR, 0, st>>>(V);
              CK(cudaGetLastError());
              if (sl == FSLICES - 1 && mk) mark("f scatter", st);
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
            if (prec) k_fscat_sp<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
            else k_fscat<<<nblocks(n, FTHR), FTHR, 0, st>>>(V);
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
      if (!g_dir.now)
      {
        g_en.can = false;
        keep_bring();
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
      g_fa.prec = prec;
      g_fa.can = eos && useb && ndev == 1 && contig && !blocks && p0 == 1 && nt == n && ent[0] > 0;
      g_fa.P = P;
      g_fa.valid = false;
      // the gravity, if it was left for now (EosState::late), and the start of the integration behind both
      const bool late = eos && g_eos.late;
      if (late)
      {
        if (useb && ndev == 1 && !cmp && contig && !blocks && p0 == 1 && nt == n)
        {
          tsrc_n = n;
          tsrc_ev = !ahead ? tsrc_eva : g_fa.V.both ? g_eos.ev : g_fa.later ? g_fa.evp : 0;
        }
        gpu_tree_leave_(g_dir.now ? 1 : 0);
        (*g_eos.grav)();
        gpu_tree_leave_(0);
        tsrc_n = 0;
        if (!g_it.arm.armed) g_it.early_ok = false;
      }
      if (g_it.early_ok)
      {
        g_tview = views[0];
        int_early_queue();
        g_it.early_queued = g_it.pending;
        g_it.arm_used = true;
      }
      if (g_dir.now && !g_dir.got)
      {
        // the device does not make the accelerations of this step after all
        g_dir.now = false;
        g_en.valid = false;
        keep_bring();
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
      if (g_prec >= 2 && ndev == 1 && !noent) entries_free(g_fdev[0]);
      int_early_go(true);
      late_error_asked();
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
      if (g_it.arm_used && g_it.moved) g_ls.valid = false;      // (the device has gone on: the lists of this step, which the CPUs would need, are lost, and the run stops: gpu_sph_getlists_)
      if (g_eos.st) cudaStreamSynchronize(g_eos.st);            // (the pressures may still be on their way to the arrays of the CPU)
      g_dir.now = false;
      g_en.can = g_en.valid = false;
      keep_bring();      // (the CPU makes the forces)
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

  // the particles with more than CAP candidates that a block of threads solved, or tried to, all the particles that were left to the CPU, and those that k_huge was given
  void gpu_sph_many_stats_(long long *s)
  {
    s[0] = g_nmany;
    s[1] = g_nleft;
    s[2] = g_nhuge;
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
    if (g_kp.frc) keep_bring();
    cudaError_t e = *what == 2 ? cudaSuccess : direct_rest();
    if (e == cudaSuccess) e = cudaEventSynchronize(*what <= 1 ? g_dir.evV : *what == 2 ? g_dir.evW : g_dir.evG);
    if (e != cudaSuccess) direct_stop("the results", e);
    if (*what >= 3) direct_quiet();
  }

  // (SPHGPU_KEEPCHECK=1) the arrays that the CPU is not to read any more, with NaN (u keeps its zeros, which say who is a point particle; the potential stays if enout is still to add it up, because the
  // device has not made the sums of this step)
  static void keep_poison()
  {
    static const bool e = getenv("SPHGPU_KEEPCHECK") != NULL && atoi(getenv("SPHGPU_KEEPCHECK")) == 1;
    if (!e) return;
    const double bad = nan("");
    double *a[] = {g_dir.sv[0], g_dir.sv[1], g_dir.sv[2], g_dir.sv[3], g_dir.sv[4], g_dir.sv[5], g_dir.sv[7], g_dir.sv[8], g_dir.sv[9], g_dir.vdot[0], g_dir.vdot[1], g_dir.vdot[2], g_dir.g[0], g_dir.g[1],
                   g_dir.g[2], g_dir.g[3], g_dir.udot, g_dir.uij, g_dir.divv, g_dir.por2, g_dir.temp, g_kp.hp, g_kp.rho};
#pragma omp parallel for schedule(static)
    for (int i = 0; i < g_kp.n; i++)
    {
      for (size_t k = 0; k < sizeof a / sizeof a[0]; k++) if (a[k] != g_dir.g[3] || g_en.valid) a[k][i] = bad;
      if (g_dir.sv[6][i] != 0.0) g_dir.sv[6][i] = g_dir.sv[10][i] = bad;
      g_kp.nn[i] = 0;
    }
  }

  // yes=1: from now on the CPU can do without the arrays of the particles between the forces of a step and those of the next (see Keep).  Asked before the forces of every step
  void gpu_sph_keep_(int *yes) { g_kp.want = *yes != 0; }

  // yes=1: the particles and the results of the step that is being made are on the device only
  void gpu_sph_keep_now_(int *yes) { *yes = g_kp.state ? 1 : 0; }

  // same=1: they have not left the device since the last call of this function (the point particles among them are then those of that call).  Always 0 with SPHGPU_KEEPCHECK
  void gpu_sph_stayed_(int *same)
  {
    static const bool check = getenv("SPHGPU_KEEPCHECK") != NULL;
    static long stay = -1;
    *same = stayed(&stay) && !check ? 1 : 0;
  }

  // The CPU wants them after all: they are in its arrays when this returns (the accelerations, du/dt, uijmax and the gravity as gpu_sph_direct_wait_ says)
  void gpu_sph_bring_() { keep_bring(); }

  // the steps that were left to the device, and those of which the CPU wanted the arrays
  void gpu_sph_keep_stats_(long long *s) { s[0] = g_kp.n_step; s[1] = g_kp.n_bring; }

  // the sums of enout for this step (k_enout_end): yes=1 if the device makes them
  void gpu_sph_enout_on_(int *yes) { *yes = g_en.valid ? 1 : 0; }
  // waits for them.  ok=0: the device has not made them, or they are not right any more (gpu_sph_direct_undo_)
  void gpu_sph_enout_(double *v, int *ok)
  {
    *ok = 0;
    if (!g_en.valid) return;
    const cudaError_t e = cudaEventSynchronize(g_en.ev);
    if (e != cudaSuccess) direct_stop("the sums of the energies", e);
    memcpy(v, g_en.h, ENOUT * sizeof(double));
    *ok = 1;
  }

  // The state of the next step (Direct::sv), which the device has made with the step dt that the CPU found: ok=1 if it is on its way to the arrays of the CPU, which must not read or write them until
  // gpu_sph_state_wait_ says that they are there.  With ok=0 nothing has been done
  void gpu_sph_state_(int *n_, double *dt, int *ok)
  {
    *ok = 0;
    if (!g_dir.st_on || !g_dir.got || !g_dir.held || !g_it.pending || !g_it.early_started || g_it.n != *n_ || memcmp(dt, &g_it.early_dt, 8) != 0) return;
    g_few.old = false;      // (this step is over: a next one that never comes to the forces of the device must not find these sums)
    const Dev &d = g_dev[0];
    const FDev &f = g_fdev[0];
    // (what the device alone had of this step is not wanted any more)
    const bool still = g_kp.state;
    g_kp.state = g_kp.res = g_kp.eos = g_kp.frc = false;
    if (g_kp.want && g_kp.gone_st && g_kp.gone_h && keep_enabled())
    {
      // the next step stays on the device
      g_kp.gone_st = g_kp.gone_h = g_kp.gone_eos = false;
      g_kp.state = true;
      if (!still) g_kp.stay++;
      g_kp.n = *n_;
      g_kp.n_step++;
      g_dir.held = false;
      g_dir.n_state++;
      *ok = 1;
      keep_poison();
      return;
    }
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
    // (nfew>0: and what the smoothing lengths of the next step are looked for from, which the short steps have changed: a particle that the CPU has to solve starts from the same number wherever it
    // was kept)
    if (g_few.ran && e == cudaSuccess) e = cudaMemcpyAsync(g_kp.hp, d.hp, (size_t)*n_ * 8, cudaMemcpyDeviceToHost, g_dir.st);
    if (g_few.ran && e == cudaSuccess) e = cudaMemcpyAsync(g_dir.divv, d.divv, (size_t)*n_ * 8, cudaMemcpyDeviceToHost, g_dir.st);
    if (e == cudaSuccess) e = cudaEventRecord(g_dir.evAll, g_dir.st);
    if (e != cudaSuccess) direct_stop("the state", e);
    g_dir.held = false;
    g_dir.st_got = true;
    g_dir.n_state++;
    *ok = 1;
  }

  // Before the forces of a step whose results may stay on the device.  near: a snapshot may be due at its end (1: a light one, 2: a whole one): the positions have the time t, and the snapshot is due if t and
  // half of the next step reach tw.  ok=0: the device cannot give what a snapshot holds (it has no memory for it, or SPHGPU_NOFILE=1), and the CPU has to end the step; 2: it will, if near was not 0
  void gpu_sph_int_file_(int *near_, double *t, double *tw, int *ok)
  {
    IntArm &A = g_it.arm;
    static const char *e = getenv("SPHGPU_NOFILE");
    static const bool no = e && atoi(e) != 2;
    g_it.ffok = false;
    A.file = 0; A.ft = *t; A.ftw = *tw;
    *ok = no || g_it.ffoff || !g_dir.st_on ? 0 : 1;
    if (!*ok || !*near_) return;
    const int num = *near_ == 2 ? FFN : FFL;
    if (g_it.ffcap < g_it.cap || g_it.ffnum < num || !g_it.ff)
    {
      if (!g_it.cap) return;      // (the first step)
      cudaError_t e = cudaSetDevice(g_dev[0].id);
      if (e == cudaSuccess) e = cudaStreamSynchronize(g_dev[0].st);
      if (e == cudaSuccess && g_dir.st) e = cudaStreamSynchronize(g_dir.st);
      dfree(g_it.ff);
      g_it.ffcap = 0;
      if (e == cudaSuccess && !g_it.evMh) e = cudaEventCreateWithFlags(&g_it.evMh, cudaEventDisableTiming);
      if (e == cudaSuccess && !g_it.evM) e = cudaEventCreateWithFlags(&g_it.evM, cudaEventDisableTiming);
      if (e == cudaSuccess) e = cudaMalloc((void **)&g_it.ff, num * g_it.cap * 8);
      if (e != cudaSuccess)
      {
        cudaGetLastError();
        g_it.ff = 0;
        g_it.ffoff = true;
        fprintf(stderr, "StarSmasher (SPH on the GPU): no memory on the device to make the snapshots from what it holds: the CPU ends the step of each of them\n");
        *ok = 0;
        return;
      }
      g_it.ffcap = g_it.cap;
      g_it.ffnum = num;
    }
    A.file = *near_;
    *ok = 2;
  }

  // Behind the forces: ok=1 if gpu_sph_state_ will leave the next step on the device and gpu_sph_file_ can then give what a snapshot holds, the step after it being dt (the usual one).
  // SPHGPU_NOFILE=2 (tests): never, though gpu_sph_int_file_ has said that it would, and the device has gone on, with short steps maybe
  void gpu_sph_file_ok_(int *n_, double *dt, int *ok)
  {
    static const bool no = getenv("SPHGPU_NOFILE") != NULL;
    *ok = !no && g_it.ffok && (g_it.ffdt < 0.0 ? memcmp(dt, &g_it.early_dt, 8) == 0 : memcmp(dt, &g_it.ffdt, 8) == 0) && g_dir.st_on && g_dir.got && g_dir.held && g_it.pending && g_it.early_started &&
          g_it.n == *n_ && g_kp.want && g_kp.gone_st && g_kp.gone_h && keep_enabled() && g_dir.leftok;
    if (!*ok) return;
    g_it.ffleft.clear();
    for (int i : g_dir.left) g_it.ffleft.push_back({i, g_kp.hp[i], g_kp.rho[i]});
  }

  // Behind gpu_sph_state_: what a snapshot holds of the step that has ended is on its way to the arrays of the CPU, which does not read them for anything else (see Keep): the particles have gone on.
  // (gpu_sph_file_wait_ waits for it)
  void gpu_sph_file_(int *n_)
  {
    const size_t n = (size_t)*n_, cap = g_it.ffcap;
    const double *h = (const double *)g_kp.hrec, *w = g_it.ff;      // (the arrays of this step: int_launch_rest has put those of the next one in their places)
    const double *from[15] = {g_part.K.x, g_part.K.y, g_part.K.z, h, h + n, w, w + cap, w + 2 * cap, w + 3 * cap, g_dir.gd + 3 * g_dir.gcap, w + 4 * cap, w + 5 * cap, w + 6 * cap, w + 7 * cap, w + 8 * cap};
    double *to[15] = {g_dir.sv[0], g_dir.sv[1], g_dir.sv[2], g_kp.hp, g_kp.rho, g_dir.sv[3], g_dir.sv[4], g_dir.sv[5], g_dir.sv[6], g_dir.g[3], g_dir.vdot[0], g_dir.vdot[1], g_dir.vdot[2], g_dir.udot,
                      g_dir.divv};
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    if (e == cudaSuccess) e = cudaStreamWaitEvent(g_dir.st, g_it.evM, 0);
    for (int k = 0; k < (g_it.arm.file == 2 ? 15 : 10) && e == cudaSuccess; k++) e = cudaMemcpyAsync(to[k], from[k], n * 8, cudaMemcpyDeviceToHost, g_dir.st);
    if (e == cudaSuccess) e = cudaEventRecord(g_it.evMh, g_dir.st);
    if (e != cudaSuccess) direct_stop("a snapshot", e);
    g_it.n_file++;
  }
  void gpu_sph_file_wait_()
  {
    const cudaError_t e = cudaEventSynchronize(g_it.evMh);
    if (e != cudaSuccess) direct_stop("a snapshot", e);
    for (const IntState::Left &r : g_it.ffleft) { g_kp.hp[r.i] = r.h; g_kp.rho[r.i] = r.rho; }
  }
  void gpu_sph_file_stats_(long long *s) { *s = g_it.n_file; }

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
    keep_bring();
    g_en.valid = false;
    cudaError_t e = direct_rest();      // (du/dt and uijmax are right)
    if (e != cudaSuccess) direct_stop("the results", e);
    // (nor is the calculation of the gravity that was kept, see IntState::gh)
    const int s = g_it.gevery > 1 && g_it.arm.ngrav == 1 ? g_it.gslot(g_it.gnev) : -1;
    if (s >= 0) { g_it.ghid[s] = -1; g_it.ghok[s] = false; }
    g_it.gen = 0;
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
        keep_bring();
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

  // ngravevery>1: every how many steps the gravity is calculated, the number of the last calculation (that of this step, if it makes one), and the line of the step (gr_line, gr_a1, gr_a2 and gr_w in
  // gravrate.f90)
  void gpu_sph_int_grav_(int *every, int *nev, int *line, double *a1, double *a2, double *w)
  {
    g_it.gevery = *every;
    g_it.gnev = *nev;
    g_it.gline = *line != 0;
    g_it.ga1 = *a1;
    g_it.ga2 = *a2;
    g_it.gw = *w;
  }

  // ngravbal=1 (on): the net force and the net torque of the gravity are taken away from it
  void gpu_sph_int_bal_(int *on) { g_it.balon = *on != 0; }

  // nheatbal=1 (on): du/dt pays for the work of the pairs (heatbal.f90); on=2: it stays as it is, but u stays positive
  void gpu_sph_int_heat_(int *on) { g_it.heat = *on; }
  // the accelerations of this step from the pairs alone, for a step that the CPU ends and whose sums the device has (Direct)
  void gpu_sph_direct_hyd_(int *n_, double *hx, double *hy, double *hz)
  {
    double *o[3] = {hx, hy, hz};
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    for (int k = 0; k < 3 && e == cudaSuccess; k++) e = cudaMemcpy(o[k], g_dir.acc + (size_t)k * *n_, (size_t)*n_ * 8, cudaMemcpyDeviceToHost);
    std::vector<double> g((size_t)*n_);
    for (int k = 0; k < 3 && e == cudaSuccess; k++)
    {
      e = cudaMemcpy(g.data(), g_dir.acc + (size_t)(k + 3) * *n_, (size_t)*n_ * 8, cudaMemcpyDeviceToHost);
      for (int i = 0; i < *n_; i++) o[k][i] = o[k][i] + g[i];
    }
    if (e != cudaSuccess) direct_stop("the sums of the pairs", e);
  }

  // The CPU has not taken the gravity of the calculation nev, which is final: the device keeps it (IntState::ghok)
  void gpu_sph_int_gok_(int *nev)
  {
    const int s = g_it.gslot(*nev);
    if (s < 0)
    {
      fprintf(stderr, "StarSmasher (SPH on the GPU): the calculation %d of the gravity, for ngravevery, is not on the device\n", *nev);
      fflush(stderr);
      exit(EXIT_FAILURE);
    }
    g_it.ghok[s] = true;
  }

  // has the device compared the calculation of this step with the line through the two before it?  (Not if it does not hold these: the first steps of a run are made by the CPU)
  void gpu_sph_int_gmade_(int *yes) { *yes = g_it.gen > 0 ? 1 : 0; }

  // that comparison: the sums of the squared differences and of the squared accelerations (gr_e2 and gr_g2 in gravrate.f90)
  void gpu_sph_int_gerr_(double *e2, double *g2)
  {
    *e2 = *g2 = 0.0;
    if (!g_it.gen) return;
    const cudaError_t e = cudaEventSynchronize(g_it.evE);
    if (e != cudaSuccess) direct_stop("the error of the predicted gravity", e);
    for (int b = 0; b < g_it.gen; b++) { *e2 += g_it.ge[2 * b]; *g2 += g_it.ge[2 * b + 1]; }
    g_it.gen = 0;
  }

  // the gravity of the calculation nev (x y z of the acceleration and the potential of each particle), to g
  void gpu_sph_int_gget_(int *n_, int *nev, float *g)
  {
    gpu_sph_int_gok_(nev);
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    if (e == cudaSuccess) e = cudaStreamSynchronize(g_dev[0].st);
    if (e == cudaSuccess) e = cudaMemcpy(g, g_it.gh[g_it.gslot(*nev)], (size_t)*n_ * sizeof(float4), cudaMemcpyDeviceToHost);
    if (e != cudaSuccess) direct_stop("the last gravity", e);
  }

  // the same from g, if the device does not hold that calculation: the CPU made it, or made it again (gr_give).  (Without the room for it there is nothing to do: int_prepare makes that)
  void gpu_sph_int_gput_(int *n_, int *nev, const float *g)
  {
    if (!g_it.enabled || g_dev.empty() || (size_t)*n_ > g_it.ghcap || g_it.gslot(*nev) >= 0) return;
    const int s = g_it.gfree();
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    // (what still reads that place)
    if (e == cudaSuccess) e = cudaStreamSynchronize(g_dev[0].st);
    if (e == cudaSuccess && g_dir.st) e = cudaStreamSynchronize(g_dir.st);
    if (e == cudaSuccess) e = cudaMemcpy(g_it.gh[s], g, (size_t)*n_ * sizeof(float4), cudaMemcpyHostToDevice);
    if (e == cudaSuccess) e = cudaStreamSynchronize(0);      // (see copy_in)
    if (e != cudaSuccess) direct_stop("the last gravity", e);
    g_it.ghid[s] = *nev;
    g_it.ghok[s] = true;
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

  // ngpusphprec: 0 the sums in double precision, 1 the forces in single precision, 2 the smoothing lengths, the densities and the lists too
  void gpu_sph_prec_(int *prec)
  {
    g_prec = *prec;
    // (a test: the room for the lists, before there is any)
    if (g_prec >= 2 && getenv("SPHGPU_MANYROOM") && (g_dev.empty() || !g_dev[0].list))
    {
      const int r = atoi(getenv("SPHGPU_MANYROOM"));
      g_lcap = std::max(1, std::min(CAP, r));
      g_ucap = std::max(1, std::min(SG_ULIST, r / 4));
    }
  }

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

  // ntie>0 (tie.f90), before gpu_sph_int_arm_: the most particles that may go with their neighbours in the step that follows (0: it is not to be), what a light one is, and gi_tie_cb of gpusph.f90
  void gpu_sph_int_tie_(int *most, double *light, void (**cb)(double *, int *))
  {
    g_it.arm.tie = *most;
    g_it.arm.tielight = *light;
    g_it.arm.tcb = cb ? *cb : 0;
  }

  // nfew>0 (fewstep.f90), before gpu_sph_int_arm_: about how many particles make short steps (0: none), the longest step of the others over the shortest limit, the short steps over the shortest limit
  // of now; old=1: there were some in the interval that ends; start=1: a run that starts from a checkpoint begins near this step (see gi_few_cb), and what is kept from the steps before is forgotten;
  // cb: gi_few_cb of gpusph.f90
  void gpu_sph_int_few_(int *most, int *old, double *ratio, double *cour, int *start, void (**cb)(double *, int *, int *))
  {
    IntArm &A = g_it.arm;
    A.few = g_few.off ? 0 : *most; A.fewold = *old; A.fratio = *ratio; A.fcour = *cour;
    A.fcb = cb ? *cb : 0;
    if (*start) g_few.cut = 1.0;
    g_few.old = g_few.fresh = g_few.go = false;
  }
  // the CPU ends the step after an interval with short steps: the m particles of the cluster (from 1; those of F with a minus), what the interval has left of each (FEWG numbers), the last short step, and
  // the sums of the pairs of F at x(n) (4 for each).  made=0: there are no such sums, because the part of this step that the device makes ahead was refused or the device has had an error: the CPU makes them
  void gpu_sph_few_old_(int *room, int *m, int *who, double *p, double *lg, double *last, int *made)
  {
    FewState &T = g_few;
    const FewSet &Q = T.q[T.old ? T.oq : T.last];
    if (!T.cap || Q.nc > *room) direct_stop("the short steps", cudaErrorInvalidValue);
    *m = Q.nc;
    *made = T.old ? 1 : 0;
    cudaError_t e = cudaSetDevice(g_dev[0].id);
    if (e == cudaSuccess) e = cudaStreamSynchronize(g_dev[0].st);
    if (e == cudaSuccess) few_seen();
    std::vector<int> cf(Q.nc);
    if (e == cudaSuccess) e = cudaMemcpy(who, Q.ci, (size_t)Q.nc * sizeof(int), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess) e = cudaMemcpy(cf.data(), Q.cf, (size_t)Q.nc * sizeof(int), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess && T.old) e = cudaMemcpy(p, T.po, 4 * (size_t)Q.nc * sizeof(double), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess) e = cudaMemcpy(lg, Q.lg, FEWG * (size_t)Q.nc * sizeof(double), cudaMemcpyDeviceToHost);
    if (e == cudaSuccess) e = cudaMemcpy(last, Q.tl, sizeof(double), cudaMemcpyDeviceToHost);
    if (e != cudaSuccess) direct_stop("the sums of the pairs of the last interval", e);
    for (int k = 0; k < Q.nc; k++) who[k] = cf[k] >= 0 ? -(who[k] + 1) : who[k] + 1;
    T.old = false;
  }
  // The CPU ends the step though the device has gone on with short steps: that interval is as if it had not been
  void gpu_sph_few_undo_()
  {
    FewState &T = g_few;
    if (T.ran)
    {
      cudaSetDevice(g_dev[0].id);
      cudaStreamSynchronize(g_dev[0].st);
      T.n_part -= T.q[T.last].nf;
      T.n_clus -= T.q[T.last].nc;
      T.last = 1 - T.last;
      T.ran = false;
    }
    T.go = T.led = false;
  }
  // of the whole run, the sums over the steps with short ones of the particles that made them, of these and those around them, and of the short steps; how often u was at its rule in a short step; the
  // steps without short ones because the lists had no room; those whose last short step was longer than its limit
  void gpu_sph_few_stats_(long long *s)
  {
    const FewState &T = g_few;
    s[0] = T.n_part; s[1] = T.n_clus; s[2] = T.n_step; s[3] = T.n_rule; s[4] = T.n_bad; s[5] = T.n_forced;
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
    // (the square of the step that ends: the same number as in int_launch_rest, for the forces that are not made ahead)
    if (A.few > 0) g_few.stt = (float)((2.0 * A.dth) * (2.0 * A.dth));
  }

  // The step is over (the forces, the gravity and tstep are done: dt is the step of the next one): the device goes on by itself (see IntState): accelerations, corrector of this step,
  // predictor of the next, build of the tree of boxes and the kernel of the smoothing lengths of the next step, and the copies of its results if the call that collects them
  // will want them.  If the device went on from the candidates of dt in the middle of the step, this only checks that the dt tstep found is the one it used.  The arrays after ngrav are the
  // CPU's (see gpu_sph_int_arm_).  status: 0 queued, else the reason why not (see gpu_sph_int_stats_); nothing has changed on the device or on the CPU then.
  void gpu_sph_int_go_(int *n_, int *nlow_, int *nup_, double *dt_, double *dth_, double *dthnew_, double *skin_, int *skiplist_, double *hfloor_, int *nnopt_, int *nselfg_,
                       int *ngrav_, double *vxo, double *vyo, double *vzo, double *uo, double *vxdot, double *vydot, double *vzdot, double *udot, double *uijmax, double *divv,
                       int *ntied_, int *status)
  {
    *status = 0;
    int_env();
    try
    {
      if (*ntied_ < 0)
      {
        // (nfew>0: the CPU ends the step after an interval with short steps: the next one starts from its arrays)
        g_it.early_started = false;
        int_discard();
        g_it.adopt = g_it.tieq = g_it.f_ok = g_it.state_valid = false;
        g_it.n_ref[8]++;
        *status = 8;
        return;
      }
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
      g_it.tieq = false;
      IntArm &A = g_it.arm;
      if (*ntied_ > 0)
      {
        // (ntie>0: the CPU has tied some particles.  What they have instead of their own is with the device only if it has gone on with it: the next step starts from the arrays of the CPU)
        *status = 8;
        g_it.n_ref[8]++;
        g_it.state_valid = false;
        return;
      }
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
      // (a visit of the gravity that had to be made again: the device went on from results that were not the final ones, the sums say so and the call is dropped)
      if (g_it.check && !gpu_tree_again_())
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
