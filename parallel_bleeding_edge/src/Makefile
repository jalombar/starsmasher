# Makefile for StarSmasher (parallel_bleeding_edge)
#
# Everything below is detected from your environment. Nothing is hardcoded to a
# particular machine, CUDA version, or MPI installation. To see what was
# detected before building, run:
#
#     make config
#
# Any detected value can be overridden on the command line, e.g.
#     make CUDAPATH=/opt/cuda OLEVEL=-O2
#     make cpu            # build without GPU support

UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)
APPLE_SILICON := $(filter Darwin-arm64,$(UNAME_S)-$(UNAME_M))
.DEFAULT_GOAL := gpu

# ---------------------------------------------------------------- MPI --------
# mpif90 is used as both compiler and linker, so it supplies its own include
# paths and MPI libraries. Do not add -lmpi_mpifh or similar by hand: the right
# set differs between OpenMPI and MPICH, and mpif90 already knows it.
MPIF90 ?= mpif90
LD      = $(MPIF90)
LDFLAGS =

MPIF90_PATH := $(shell command -v $(MPIF90) 2>/dev/null)
ifeq ($(MPIF90_PATH),)
$(error Cannot find '$(MPIF90)' in PATH. Install an MPI implementation, or set MPIF90=/full/path/to/mpif90)
endif

# Which compiler is mpif90 wrapping? Determines the fixed-form flags we need.
MPI_VENDOR := $(shell $(MPIF90) --version 2>/dev/null | head -n1 | awk '{print $$1}')

ifeq ($(MPI_VENDOR),GNU)
  # gfortran. -fallow-argument-mismatch is required from gfortran 10 onward
  # (the MPI calls in this code pass different types to the same argument) but
  # does not exist before it, so probe rather than assume.
  ALLOW_MISMATCH := $(shell echo "PROGRAM T; END PROGRAM T" | \
      $(MPIF90) -fallow-argument-mismatch -x f95 -c -o /dev/null - 2>/dev/null \
      && echo -fallow-argument-mismatch)
  FORM_FLAGS = -ffixed-line-length-132 $(ALLOW_MISMATCH)
else
  # ifort/ifx and most others spell the fixed-form line length limit as -132.
  FORM_FLAGS = -132
endif

ifeq ($(UNAME_S),Darwin)
  SDKROOT ?= $(shell xcrun --show-sdk-path 2>/dev/null)
  MACOSX_DEPLOYMENT_TARGET ?= $(shell sw_vers -productVersion | awk -F. '{print $$1"."$$2}')
  BUILD_ENV = SDKROOT=$(SDKROOT) MACOSX_DEPLOYMENT_TARGET=$(MACOSX_DEPLOYMENT_TARGET)
  FC = env $(BUILD_ENV) $(MPIF90) $(FORM_FLAGS)
  LINK = env $(BUILD_ENV) $(LD)
  PLATFORM_FFLAGS = -frecursive
else
  FC = $(MPIF90) $(FORM_FLAGS)
  LINK = $(LD)
  PLATFORM_FFLAGS =
endif

# --------------------------------------------------------------- CUDA --------
# Derive the CUDA root from nvcc's location rather than naming a version.
NVCC_PATH := $(shell command -v nvcc 2>/dev/null)
ifneq ($(NVCC_PATH),)
  CUDAPATH ?= $(shell dirname $(shell dirname $(NVCC_PATH)))
endif

# The runtime library lives in lib64 on most installs, but CUDA 12+ may only
# provide targets/<arch>/lib. Take the first directory that actually exists.
ifneq ($(CUDAPATH),)
  CUDA_LIBDIR := $(firstword $(wildcard $(CUDAPATH)/lib64 \
                                        $(CUDAPATH)/targets/*/lib \
                                        $(CUDAPATH)/lib))
endif

# Apple Silicon uses Metal; other systems use CUDA when nvcc is available.
# GPU_BACKEND remains overridable for cross-builds and diagnostics.
GPU_BACKEND ?= auto
ifeq ($(GPU_BACKEND),auto)
  ifneq ($(APPLE_SILICON),)
    GPU_BACKEND := metal
  else ifneq ($(NVCC_PATH),)
    GPU_BACKEND := cuda
  else
    GPU_BACKEND := none
  endif
endif

# ------------------------------------------------------------- code model ----
# The static arrays in starsmasher.h are large: at the default nmax the block
# sits close to the 2 GB limit that -mcmodel=small imposes on x86-64, and
# raising nmax, nnmax, ntab or kdm pushes it over, giving a "relocation
# truncated" or "additional relocation overflows" error at link time that does
# not say what actually went wrong. Use the medium model where it is supported;
# it is not a valid option on every architecture, so probe for it.
ifeq ($(shell uname -m),x86_64)
  MCMODEL ?= $(shell echo "PROGRAM T; END PROGRAM T" | \
      $(MPIF90) -mcmodel=medium -x f95 -o /dev/null - >/dev/null 2>&1 \
      && echo -mcmodel=medium)
else
  MCMODEL ?=
endif

# ------------------------------------------------------------------ flags ----
OLEVEL   ?= -O4
# Hybrid MPI x OpenMP: make OPENMP=1.  The default is the plain MPI build.
# gfortran's -fopenmp implies -frecursive, which would put every local array on
# the stack, including the (nmax)-sized ones of the setup routines; with
# -fmax-stack-var-size the arrays above 64 kB are static again, as in the MPI
# build.  The routines that run inside parallel regions have no such arrays.
OPENMP   ?= 0
ifeq ($(OPENMP),1)
  ifeq ($(MPI_VENDOR),GNU)
    OMPFLAGS = -fopenmp -fmax-stack-var-size=65536
    OMPLINK  = -fopenmp
  else
    OMPFLAGS = -qopenmp
    OMPLINK  = -qopenmp
  endif
else
  OMPFLAGS =
  OMPLINK  =
endif
# MARCH=native (or the name of an architecture, e.g. MARCH=znver5) adds -march=$(MARCH) to the flags of every Fortran, C and C++ file, the
# host code of the CUDA library included, and replaces the -mavx2 -mfma of TREEFLAGS.  The default, empty, leaves the flags as they were.
# The bits of the results change with it (fused multiply-add, wider vectors), but not with the number of threads.
MARCH ?=
ifneq ($(MARCH),)
  MARCHFLAG = -march=$(MARCH)
else
  MARCHFLAG =
endif
FFLAGS    = $(OLEVEL) $(MCMODEL) $(PLATFORM_FFLAGS) $(OMPFLAGS) $(MARCHFLAG)
CFLAGS    = $(OLEVEL) $(MARCHFLAG)
CXXFLAGS  = $(OLEVEL) $(MARCHFLAG)
LDFLAGS  += $(OMPLINK)

LIBS = -lm

ifneq ($(MARCH),)
  TREEFLAGS ?= -march=$(MARCH) -fno-trapping-math
else ifeq ($(shell uname -m),x86_64)
  TREEFLAGS ?= -mavx2 -mfma -fno-trapping-math
else
  TREEFLAGS ?=
endif

# ------------------------------------------------------------------ HDF5 ----
# make HDF5=1 builds the writer of out*.h5 snapshots (nhdf5 in sph.input).
# Without it nothing changes: no new library, no C compiler, and a stand-in
# (hdf5_stub.f) makes a run that asks for nhdf5>0 stop with a message.
#
# The writer is in C (hdf5_dump.c) and uses the C API of HDF5 only, serial, so
# any HDF5 1.10 or later will do, serial or parallel flavour.  Where HDF5 lives:
#   make HDF5=1 HDF5ROOT=/path/to/hdf5     (the include and lib directories)
#   make HDF5=1 HDF5_CFLAGS='-I...' HDF5_LIBS='-L... -lhdf5'
# or leave both out and pkg-config is asked (hdf5-serial, hdf5, hdf5-openmpi).
# The C file is compiled with MPICC because the headers of a parallel HDF5
# include mpi.h.
HDF5 ?= 0
ifeq ($(HDF5),1)
  MPICC ?= mpicc
  MPICC_PATH := $(shell command -v $(MPICC) 2>/dev/null)
  ifeq ($(MPICC_PATH),)
    $(error HDF5=1 needs a C compiler for MPI, but '$(MPICC)' is not in PATH. Set MPICC=/full/path/to/mpicc)
  endif
  ifneq ($(HDF5ROOT),)
    HDF5_CFLAGS ?= -I$(HDF5ROOT)/include
    HDF5_LIBS   ?= -L$(HDF5ROOT)/lib -Wl,-rpath,$(HDF5ROOT)/lib -lhdf5
  else
    HDF5_PC := $(firstword $(foreach p,hdf5-serial hdf5 hdf5-openmpi,$(shell pkg-config --exists $(p) 2>/dev/null && echo $(p))))
    ifneq ($(HDF5_PC),)
      HDF5_CFLAGS ?= $(shell pkg-config --cflags $(HDF5_PC))
      HDF5_LIBS   ?= $(shell pkg-config --libs $(HDF5_PC))
    else
      HDF5_LIBS   ?= -lhdf5
    endif
  endif
  HDF5_OBJ = hdf5_dump.o
  LIBS += $(HDF5_LIBS)
else
  HDF5_OBJ = hdf5_stub.o
endif


ifeq ($(GPU_BACKEND),metal)
  GRAVLIB = SPHgrav_lib_metal
  GPU_GRAV_OBJ = gpu_grav_metal.o
  GPU_LIBS = -L$(GRAVLIB) -lSPHgrav -framework Foundation -framework Metal -lobjc -lc++
else ifeq ($(GPU_BACKEND),cuda)
  GRAVLIB = SPHgrav_lib2
  GPU_GRAV_OBJ = gpu_grav.o
  # libstdc++ last: with --as-needed (the default of Ubuntu) a library that comes before what needs it is dropped
  GPU_LIBS = -L$(GRAVLIB) -lSPHgrav -L$(CUDA_LIBDIR) -lcudart -lstdc++
else ifeq ($(GPU_BACKEND),none)
  GRAVLIB =
  GPU_GRAV_OBJ =
  GPU_LIBS =
else
  $(error Unknown GPU_BACKEND '$(GPU_BACKEND)'; use auto, metal, cuda, or none)
endif

LIMITS_FILE = starsmasher_limits.generated.h
ifneq ($(APPLE_SILICON),)
  DEFAULT_NMAX = 105000
  DEFAULT_NNMAX = 96
else
  DEFAULT_NMAX = 900000
  DEFAULT_NNMAX = 170
endif
# The kernel tables are read with linear interpolation, which at this size is
# more accurate than 10^7 entries read without it, and small enough to stay in
# the cache.
DEFAULT_NTAB = 200001

NMAX ?= $(DEFAULT_NMAX)
NNMAX ?= $(DEFAULT_NNMAX)
NTAB ?= $(DEFAULT_NTAB)

# ---------------------------------------------------------------- objects ----
FOBJS = omp_utils.o pairbuf.o treebuild.o gravpair.o gravtree.o gravrate.o gravbal.o velpred.o heatbal.o tie.o fewstep.o eos_table_data.o riemann_data.o kdtree2.o advance.o balAV3.o  \
        blockstep.o                                              \
        getderivs.o getTemperature.o                             \
        initialize_hyperbolic.o init.o kernels.o                 \
        main.o output.o pressure.o                               \
        ran1.o spline.o splint.o initialize_polyes.o             \
        initialize_polymces.o initialize_corotating.o            \
        relax.o zeroin.o resplintmu.o grav.o initialize_triple.o \
        temperaturefunction.o initialize_bps.o                   \
        initialize_bpbh.o calccom.o elements.o                   \
        initialize_smbh.o initialize_parent.o                    \
        initialize_multiequalmass.o initialize_rescale.o         \
        initialize_hyperbolic_binary_single.o skipahead.o        \
        compbest3.o changetf.o tstep.o initialize_grsph.o        \
        eatem.o useeostable.o hunt.o usekappatable.o             \
        initialize_asciiimage.o initialize_periodicbox.o \
        riemann.o $(HDF5_OBJ)

# neighbour search of the smoothing-length solve by groups of particles.  Its squared distances must be the sums the kd tree makes, bit
# for bit, so hgroup.f90 is compiled without fused multiply-add whatever else FFLAGS says.  It is also compiled for AVX2 on x86-64
# (HGFLAGS); hgcpu.f90, compiled for any x86-64, then checks that the processor has it before the groups are used (without it the run
# goes on without groups).  HGFLAGS= (empty) builds hgroup.f90 for any x86-64
ifeq ($(shell uname -m),x86_64)
  HGFLAGS ?= -mavx2
endif
HGDEFS = $(if $(findstring avx2,$(HGFLAGS)),-DHG_AVX2)
FOBJS += hgroup.o hgcpu.o gpusph.o
hgroup.o: FFLAGS += -ffp-contract=off $(HGFLAGS)
# gravrate.f90 (ngravevery>1): the gpu makes the same prediction with separate multiplications and additions, and the two must have the same bits.  (Without this
# line the file would take the -mfma of TREEFLAGS when it is compiled as a prerequisite of gravtree.o.)
gravrate.o: FFLAGS += -ffp-contract=off
gravrate.o: gravbal.o
# gravbal.f90 (ngravbal=1), for the same reasons
gravbal.o: FFLAGS += -ffp-contract=off
# velpred.f90 (nvpred=2 or 3) for the same reasons: the weights of the prediction are made here and on the gpu
velpred.o: FFLAGS += -ffp-contract=off
# heatbal.f90 (nheatbal=1) for the same reasons: the gpu makes the same du/dt
heatbal.o: FFLAGS += -ffp-contract=off
# and tie.f90 (ntie>0)
tie.o: FFLAGS += -ffp-contract=off
tie.o: omp_utils.o velpred.o
# and fewstep.f90 (nfew)
fewstep.o: FFLAGS += -ffp-contract=off
fewstep.o: omp_utils.o tie.o heatbal.o
hgcpu.o: FFLAGS += -cpp $(HGDEFS)
hgroup.o: kdtree2.o
advance.o: hgroup.o gpusph.o gravrate.o velpred.o
gpusph.o init.o output.o: velpred.o
gpusph.o: tie.o fewstep.o
advance.o: fewstep.o
balAV3.o gpusph.o gravtree.o init.o main.o output.o: gravrate.o
balAV3.o: gravbal.o heatbal.o
main.o: gpusph.o
tstep.o: dtlimit.inc gpusph.o
relax.o output.o: gpusph.o

CPUOBJS = $(FOBJS) cpu_grav.o
GPUOBJS = $(FOBJS) $(GPU_GRAV_OBJ)

# The executable is named after the directory holding src, so that a build in
# my_run/src produces my_run_gpu_sph, and is placed one level above src.
GPUEXEC = $(shell basename $(shell dirname $(shell pwd)))_gpu_sph
CPUEXEC = $(shell basename $(shell dirname $(shell pwd)))_cpu_sph

FORCE:

$(LIMITS_FILE): Makefile FORCE
	@tmp="$@.tmp"; \
	{ \
	  echo "      integer nmax,nnmax"; \
	  echo "      parameter(nmax=$(NMAX),nnmax=$(NNMAX))"; \
	  echo "      integer ntab"; \
	  echo "      parameter(ntab=$(NTAB))"; \
	  echo "! the compiler flags of this build (a change rebuilds every object): $(FFLAGS)"; \
	} > "$$tmp"; \
	if test -f "$@" && cmp -s "$$tmp" "$@"; then /bin/rm -f "$$tmp"; else mv "$$tmp" "$@"; fi

%.o: %.f starsmasher.h $(LIMITS_FILE)
	$(FC) -c $(FFLAGS) $<

%.o :: %.f90 starsmasher.h $(LIMITS_FILE)
	$(FC) -c $(FFLAGS) $<

initialize_parent.o initialize_polyes.o useeostable.o: eos_table_data.o
advance.o balAV3.o pressure.o riemann.o: riemann_data.o
advance.o balAV3.o blockstep.o kdtree2.o main.o output.o pressure.o relax.o resplintmu.o tstep.o grav.o pairbuf.o: omp_utils.o
balAV3.o: pairbuf.o riemann_data.o gpusph.o
kdtree2.o: treebuild.o
advance.o blockstep.o: kdtree2.o
gravtree.o: treebuild.o gravpair.o gpusph.o
# the tree gravity is vectorised for the machine it runs on; nothing else is compiled with these flags (the default gravity keeps
# its bits).  TREEFLAGS= (empty) for a processor without AVX2
gravtree.o gravpair.o: FFLAGS += $(TREEFLAGS)

# the flags of the C file change with MARCH too, so it follows the same file as the Fortran objects
hdf5_dump.o: hdf5_dump.c $(LIMITS_FILE)
	$(MPICC) $(CFLAGS) $(HDF5_CFLAGS) -c $<

# ----------------------------------------------------------------- targets ---
gpu: check-gpu-backend $(GPUOBJS)
	$(MAKE) -C $(GRAVLIB) CUDAPATH=$(CUDAPATH) OLEVEL=$(OLEVEL) $(if $(filter 1,$(OPENMP)),OMPCXX=-fopenmp) $(if $(MARCH),MARCH=$(MARCH))
	$(LINK) -o $(GPUEXEC) $(LDFLAGS) $(GPUOBJS) $(LIBS) $(GPU_LIBS)
	cp -p $(GPUEXEC) ..
	@echo "***MADE VERSION THAT USES GPUS***  ->  ../$(GPUEXEC)"

cpu: $(CPUOBJS)
	$(LINK) -o $(CPUEXEC) $(LDFLAGS) $(CPUOBJS) $(LIBS)
	cp -p $(CPUEXEC) ..
	@echo "***MADE VERSION THAT DOES NOT NEED GPUS***  ->  ../$(CPUEXEC)"

check-gpu-backend:
ifeq ($(GPU_BACKEND),none)
	@echo "ERROR: no GPU backend is available."; \
	echo "  - Apple Silicon uses Metal automatically."; \
	echo "  - Linux/NVIDIA systems require nvcc in PATH."; \
	echo "  - A CPU-only executable can be built with: make cpu"; \
	exit 1
else ifeq ($(GPU_BACKEND),cuda)
ifeq ($(NVCC_PATH),)
	@echo "ERROR: nvcc not found in PATH, so the GPU version cannot be built."; \
	echo "  - If CUDA is installed, add its bin directory to PATH, or pass"; \
	echo "    CUDAPATH=/path/to/cuda explicitly."; \
	echo "  - If you have no NVIDIA GPU, build the CPU version instead:  make cpu"; \
	exit 1
else ifeq ($(CUDA_LIBDIR),)
	@echo "ERROR: found nvcc at $(NVCC_PATH), but no CUDA runtime library"; \
	echo "  directory under $(CUDAPATH) (looked for lib64, targets/*/lib, lib)."; \
	echo "  Pass the correct root explicitly, e.g. make CUDAPATH=/opt/cuda"; \
	exit 1
else
	@:
endif
else
	@:
endif

config:
	@echo "Platform"
	@echo "  OS               $(UNAME_S)"
	@echo "  architecture     $(UNAME_M)"
	@echo "  GPU backend      $(GPU_BACKEND)"
	@echo "MPI"
	@echo "  mpif90          $(MPIF90_PATH)"
	@echo "  wrapping        $(MPI_VENDOR)"
	@echo "  fixed-form flag $(FORM_FLAGS)"
	@echo "CUDA (used only when GPU backend is cuda)"
	@echo "  nvcc            $(if $(NVCC_PATH),$(NVCC_PATH),NOT FOUND - only 'make cpu' will work)"
	@echo "  CUDAPATH        $(CUDAPATH)"
	@echo "  runtime libdir  $(CUDA_LIBDIR)"
	@echo "Compilation"
	@echo "  FFLAGS          $(FFLAGS)"
	@echo "  OpenMP          $(if $(filter 1,$(OPENMP)),ON  (OPENMP=1: $(OMPFLAGS)),off (OPENMP=0; make OPENMP=1 for the hybrid MPI x OpenMP build))"
	@echo "  code model      $(if $(MCMODEL),$(MCMODEL),default (small))"
	@echo "  nmax            $(NMAX)"
	@echo "  nnmax           $(NNMAX)"
	@echo "  ntab            $(NTAB)"
	@echo "  march           $(if $(MARCH),-march=$(MARCH),default (no -march))"
	@echo "HDF5 snapshots (make HDF5=1)"
	@echo "  HDF5            $(HDF5)"
	@if test "$(HDF5)" = 1; then \
	  echo "  mpicc           $(MPICC_PATH)"; \
	  echo "  HDF5_CFLAGS     $(HDF5_CFLAGS)"; \
	  echo "  HDF5_LIBS       $(HDF5_LIBS)"; \
	fi
	@echo "Output"
	@echo "  GPU executable  ../$(GPUEXEC)"
	@echo "  CPU executable  ../$(CPUEXEC)"

clean:
	/bin/rm -rf *.o *__*.f90 *.mod $(LIMITS_FILE) $(GPUEXEC) $(CPUEXEC) ../$(GPUEXEC) ../$(CPUEXEC)
	@if test -n "$(GRAVLIB)" && test -d "$(GRAVLIB)"; then \
	  $(MAKE) --no-print-directory clean -C "$(GRAVLIB)"; \
	fi

.PHONY: gpu cpu clean config check-gpu-backend FORCE
