// For the test gpu_alone: a library that is loaded before the program (LD_PRELOAD) and counts the parallel regions that are given to more than one thread (gfortran and g++ call these functions of
// libgomp for them; a region whose IF clause is false asks for one thread, and is not counted).  At the end the number is written on the standard error.
#include <dlfcn.h>
#include <cstdio>

namespace {
long teams = 0;
struct Say
{
  ~Say() { fprintf(stderr, "count_teams: %ld\n", teams); }
} say;
typedef void (*Region)(void *);
}

extern "C" void GOMP_parallel(Region f, void *data, unsigned threads, unsigned flags)
{
  typedef void (*F)(Region, void *, unsigned, unsigned);
  static const F real = (F)dlsym(RTLD_NEXT, "GOMP_parallel");
  if (threads != 1) teams++;
  real(f, data, threads, flags);
}

#define LOOP(name)                                                                                                    \
  extern "C" void name(Region f, void *data, unsigned threads, long from, long to, long by, long chunk, unsigned flags) \
  {                                                                                                                   \
    typedef void (*F)(Region, void *, unsigned, long, long, long, long, unsigned);                                    \
    static const F real = (F)dlsym(RTLD_NEXT, #name);                                                                 \
    if (threads != 1) teams++;                                                                                        \
    real(f, data, threads, from, to, by, chunk, flags);                                                               \
  }
LOOP(GOMP_parallel_loop_static)
LOOP(GOMP_parallel_loop_dynamic)
LOOP(GOMP_parallel_loop_guided)
LOOP(GOMP_parallel_loop_nonmonotonic_dynamic)
LOOP(GOMP_parallel_loop_nonmonotonic_guided)
