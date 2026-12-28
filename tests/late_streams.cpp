// For the test gpu_late: a library that is loaded before the program (LD_PRELOAD) and makes some of the streams of the GPU late.
//
// The kernels and the copies of one stream are made in order; those of two streams in any order, unless one waits for an event of the other.  A wait that is missing may do no harm in a thousand
// runs, because one of the two streams is nearly always the faster.  Here a function that sleeps is queued before some of the kernels and copies of the streams that are chosen: what does not wait
// for them then reads or writes too early, and the results have other bits.
//
//   LATE_STREAMS   the numbers of these streams with commas, in the order in which the program makes them (0: the default stream), or "all"
//                  With the default stream also cudaMemcpy to the device from ordinary memory, always: it returns when the data have left the memory of the host, and they may arrive later, which
//                  the streams that do not wait for the default one do not see
//   LATE_SEED      for the random numbers that choose the kernels, the copies and the times
//   LATE_US        the longest of these times in microseconds (800)
//   LATE_KERNEL    a part of the name of some kernels: 3 ms are waited before each of them
//
// At the end a line on the standard error says how many kernels there were, and how many kernels and copies each stream had.  (The declarations are those of cuda_runtime_api.h, which is not needed to compile this.)
#include <dlfcn.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>

struct dim3 { unsigned x, y, z; };
extern "C" int cudaLaunchHostFunc(void *stream, void (*f)(void *), void *arg);
extern "C" int cudaStreamSynchronize(void *stream);
extern "C" int cudaMallocHost(void **p, size_t n);
extern "C" int cudaMemcpyAsync(void *to, const void *from, size_t n, int kind, void *stream);
extern "C" int cudaPointerGetAttributes(void *attributes, const void *p);

namespace {
const int MOST = 64;
std::mutex lock;
std::map<void *, int> number;
std::map<const void *, const char *> name;
const char *chosen = nullptr;
long count[MOST], kernels = 0;
bool ready = false, late[MOST];
int longest = 800;
int nstream = 0;
unsigned long long state = 88172645463325252ULL;

void report()
{
  fprintf(stderr, "late_streams: %ld kernels;", kernels);
  for (int k = 0; k <= nstream && k < MOST; k++) fprintf(stderr, " %d:%ld", k, count[k]);
  fprintf(stderr, "\n");
}

void begin()
{
  if (ready) return;
  ready = true;
  const char *s = getenv("LATE_STREAMS"), *r = getenv("LATE_SEED");
  const bool all = s && !strcmp(s, "all");
  for (int k = 0; k < MOST; k++) late[k] = all;
  while (s && !all && *s)
  {
    char *e;
    const long k = strtol(s, &e, 10);
    if (e == s) break;
    if (k >= 0 && k < MOST) late[k] = true;
    s = *e ? e + 1 : e;
  }
  chosen = getenv("LATE_KERNEL");
  if (getenv("LATE_US") && atoi(getenv("LATE_US")) > 0) longest = atoi(getenv("LATE_US"));
  if (r) state ^= 0x9E3779B97F4A7C15ULL * (unsigned long long)(atoll(r) + 1);
  atexit(report);
}

unsigned draw()
{
  state ^= state << 13; state ^= state >> 7; state ^= state << 17;
  return (unsigned)(state >> 13);
}

void nap(void *us) { usleep((useconds_t)(size_t)us); }

void before(void *stream, const void *kernel)
{
  size_t us;
  {
    std::lock_guard<std::mutex> l(lock);
    begin();
    const auto i = number.find(stream);
    const int k = stream && i != number.end() ? i->second : 0;
    count[k]++;
    if (kernel) kernels++;
    if (chosen && kernel && name.count(kernel) && strstr(name[kernel], chosen)) us = 3000;
    else if (!late[k] || draw() % 2) return;
    else us = 1 + draw() % longest;
  }
  cudaLaunchHostFunc(stream, nap, (void *)us);
}
}

#define NEXT(f) static const auto next = (decltype(&f))dlsym(RTLD_NEXT, #f)

extern "C" {
// (called before main for each kernel of the program: f is what cudaLaunchKernel or __cudaGetKernel gets)
void __cudaRegisterFunction(void **fat, const char *f, char *device, const char *called, int limit, void *tid, void *bid, void *block, void *grid, int *w)
{
  NEXT(__cudaRegisterFunction);
  {
    std::lock_guard<std::mutex> l(lock);
    name[f] = called;
  }
  next(fat, f, device, called, limit, tid, bid, block, grid, w);
}
int cudaStreamCreateWithFlags(void **stream, unsigned flags)
{
  NEXT(cudaStreamCreateWithFlags);
  const int e = next(stream, flags);
  std::lock_guard<std::mutex> l(lock);
  begin();
  if (e == 0 && nstream < MOST - 1) number[*stream] = ++nstream;
  return e;
}
int cudaLaunchKernel(const void *f, dim3 grid, dim3 block, void **args, size_t shared, void *stream)
{
  NEXT(cudaLaunchKernel);
  before(stream, f);
  return next(f, grid, block, args, shared, stream);
}
// (newer versions of CUDA start a kernel with these two)
int __cudaGetKernel(void **kernel, const void *f)
{
  NEXT(__cudaGetKernel);
  const int e = next(kernel, f);
  std::lock_guard<std::mutex> l(lock);
  if (e == 0 && name.count(f)) name[*kernel] = name[f];
  return e;
}
int __cudaLaunchKernel(void *kernel, dim3 grid, dim3 block, void **args, size_t shared, void *stream)
{
  NEXT(__cudaLaunchKernel);
  before(stream, kernel);
  return next(kernel, grid, block, args, shared, stream);
}
int cudaMemcpy(void *to, const void *from, size_t n, int kind)
{
  NEXT(cudaMemcpy);
  long long a[32] = {0};      // (cudaPointerAttributes: the first int is the type of the memory, 0 for what CUDA does not know)
  {
    std::lock_guard<std::mutex> l(lock);
    begin();
  }
  void *h = nullptr;
  if (!late[0] || kind != 1 || n == 0 || cudaPointerGetAttributes(a, from) != 0 || *(int *)a != 0) return next(to, from, n, kind);
  int e = cudaStreamSynchronize(nullptr);
  if (e == 0) e = cudaMallocHost(&h, n);      // (it is not given back: there are few of these copies)
  if (e != 0) return e;
  memcpy(h, from, n);
  cudaLaunchHostFunc(nullptr, nap, (void *)(size_t)3000);
  return cudaMemcpyAsync(to, h, n, kind, nullptr);
}
int cudaMemcpyAsync(void *to, const void *from, size_t n, int kind, void *stream)
{
  NEXT(cudaMemcpyAsync);
  before(stream, nullptr);
  return next(to, from, n, kind, stream);
}
int cudaMemcpy2DAsync(void *to, size_t dto, const void *from, size_t dfrom, size_t w, size_t h, int kind, void *stream)
{
  NEXT(cudaMemcpy2DAsync);
  before(stream, nullptr);
  return next(to, dto, from, dfrom, w, h, kind, stream);
}
int cudaMemsetAsync(void *to, int v, size_t n, void *stream)
{
  NEXT(cudaMemsetAsync);
  before(stream, nullptr);
  return next(to, v, n, stream);
}
}
