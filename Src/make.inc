#
#   definition of the variables for the Makefile that makes the pw library.
#

#   If you are lucky the defaults for each type of CPU may work and give you a
#   fast functionning code.  But as that depends on the compilers and libraries
#   installed on your machine, nothing is assured.
#
#   You will find below alternatives that may work by switching commented
#   with uncommented lines.

#   Indicate what type of cpu you are using (uncomment one).  It will only suggest the best
#   compiler for the job.  "cat /proc/cpuinfo" will tell you what CPU is on your machine.

CPU=Intel
# CPU=AMD
# CPU=ARM


#   Suggestions for compilers.  Feel free to override the suggestions.

ifeq ($(CPU),Intel)
   F77=ifx
   # F77=gfortran
   # F77=nvfortran
   # F77=flang
else
   ifeq ($(CPU),AMD)
      F77=gfortran
      # F77=ifx
      # F77=nvfortran
   else
      F77=gfortran
   endif
endif


#   below this point you should have a good reason (fine tune debugging, curiosity) to change
#   the defaults.  Each compiler has its own section.


#   debugging option (true, false).  Use if the code throws a segmentation fault and you
#   do not feel like migrating to Quantum Espresso...
#   Uncomment also optional changes for debugging below for fine tuning...

DEBUG=false
# DEBUG=true


#   OpenMP parallelization (true, false).  The number of threads is set by the
#   environment variable OMP_NUM_THREADS (default: all cores).
#   The debugging executables are serial (remove the DEBUG test to debug with threads).

OPENMP=true
# OPENMP=false

ifeq ($(DEBUG),true)
   OPENMP=false
endif


#   Where esdf modules can be found

ESDFDIR=LIBS/esdf_read


#   suffix for executables if you want to compare compilers

SUFFIX:=_$(F77)
# SUFFIX=

ifeq ($(DEBUG),true)
   SUFFIX:=$(SUFFIX)_debug
endif


#   compatibility with older compilers, before fortran2008 (true/false)

PRE2008=false
# PRE2008=true



#  For Intel ifx compiler:

ifeq ($(F77),ifx)

   #   profiling option (-g,empty).  Use it for tunning the code.

   PROF=
   # PROF=-g

   #   The next three choices indicate how FFTS and linear algebra are dealt during execution.

   #   indicates if blas and lapack must be compiled (true/false), instead of relying on libraries.

   COMPBLAS=false
   # COMPBLAS=true

   # it is safer to use fortran dcg...

   # MKLEXTRALIB=false
   MKLEXTRALIB=true

   #   Choice of FFT package (ncar/vfft/fftw3/mkldfti).

   # FFT=vfft
   # FFT=ncar
   # FFT=fftw3
   FFT=mkldfti

   #   Choice of hk_psi implementation (reference, mkldfti, mklwf)
   #   mklwf: mkl 1D transforms with Goedecker's trick (hk_psi/mkl_wf)

   HKPSI=mklwf
   # HKPSI=mkldfti
   # HKPSI=reference

   ifeq ($(DEBUG),true)
      HKPSI=reference
   endif

   #   Compiling options and libraries.  If compiling for another machine beware of "-xHost",
   #   for example use -xCORE-AVX2 when cross compiling for an AVX2 machine.
   #   For an old fortran compiler use -mkl instead of -qmkl

   # LIBS=-mkl
   LIBS=-qmkl

   ifeq ($(DEBUG),false)
      FCOPTS=-xHost -O3 $(PROF)
      #  FCOPTS=-xCORE-AVX2 -O3 $(PROF)
   else
      # FCOPTS=-check all -warn all,nodec,interfaces,noexternal -gen-interfaces -traceback -fpe0 -g -O0
      FCOPTS=-check all -warn all,nodec,interfaces,noexternal -gen-interfaces -traceback -g -O0
   endif

   FCEXTRA=
   FCSAFE=-O0

endif




#  For gcc gfortran compiler:


ifeq ($(F77),gfortran)

   #   profiling option (-pg,empty).  Use it for tunning the code.

   PROF=
   # PROF=-pg

   #   The next three choices indicate how FFTS and linear algebra are dealt during execution.

   #   indicates if blas and lapack must be compiled (true/false), instead of relying on libraries.

   COMPBLAS=false
   # COMPBLAS=true

   # MKLEXTRALIB=false
   MKLEXTRALIB=true

   ifeq ($(DEBUG),true)
      COMPBLAS=true
   endif

   #   Choice of FFT package (ncar/vfft/fftw3/mkldfti).
   #   Beware of recent implementations of fftw3.   Seems they changed APIs...

   FFT=vfft
   # FFT=ncar
   # FFT=fftw3
   # FFT=mkldfti

   #   Choice of hk_psi implementation (reference, mkldfti)

   # HKPSI=mkldfti
   HKPSI=reference

   ifeq ($(DEBUG),true)
      HKPSI=reference
   endif

   #   Compiling options and libraries.  Must have the chosen library installed.

   ifeq ($(DEBUG),false)

      FCOPTS=-fomit-frame-pointer -O3 -mtune=native $(PROF)
      FCEXTRA=-funroll-all-loops -ffast-math

      # choose one set of libraries.  openblas seems to be the best

      # defaults
      # LIBS=-lblas -llapack -lgomp

      # MKL
      # LIBS=-lmkl_gf_lp64 -lmkl_core -lmkl_gnu_thread -lpthread -lm -lgomp

      # atlas  adjust LIBDIR
      # LIBDIR =/usr/local/lib
      # LIBS =-L$LIBDIR  -llapack -lf77blas -lcblas -latlas

      # openblas
      LIBS=-lopenblas -lpthread -lgomp

      # AMD-blis  adjust LIBDIR,  fftw3 has problems...
      # LIBDIR =/opt/AMD/aocl/aocl-linux-gcc-2.2.0/lib
      # LIBS=-L$LIBDIR -lflame -lblis
      # LIBS=-L$LIBDIR -lflame -lblis -lfftw3

   else

      # FCOPTS=-g -Wall -fbounds-check -pedantic-errors -ffpe-trap=zero,invalid,overflow,underflow
      FCOPTS=-g -Wall -fbounds-check -pedantic-errors -ffpe-trap=zero,invalid,overflow
      FCEXTRA=

      LIBS=

   endif

   FCSAFE=-O0

endif




#  For NVIDIA nvfortran compiler (formerly Portland Group pgfortran),
#  it is much less used than the previous, so beware.


ifneq ($(filter $(F77),nvfortran pgfortran),)

   #   Never tried profiling

   PROF=

   #   The next three choices indicate how FFTS and linear algebra are dealt during execution.

   #   indicates if blas and lapack must be compiled (true/false), instead of relying on libraries.

   COMPBLAS=false
   # COMPBLAS=true

   # MKLEXTRALIB=false
   MKLEXTRALIB=true

   #   Choice of FFT package (ncar/vfft/fftw3).

   FFT=vfft
   # FFT=ncar
   # FFT=fftw3

   #   Choice of hk_psi implementation (reference)

   HKPSI=reference

   #   Compiling options and libraries.  The blas and lapack libraries come with the
   #   NVIDIA HPC SDK.  The OpenMP flag is needed when linking (OpenMP runtime library).
   #   -Mbackslash: the backslash is a normal character in strings (standard Fortran),
   #   by default nvfortran takes it as an escape character.

   ifeq ($(DEBUG),false)
      FCOPTS=-fast -Mbackslash $(PROF)
   else
      FCOPTS=-g -O0 -Mbounds -traceback -Mbackslash
   endif

   LIBS=$(FCOMP) -llapack -lblas

   FCEXTRA=
   FCSAFE=-O0

endif




#  For LLVM flang compiler, used to double check the code, still a young compiler.  Any name with flang is accepted
#  (flang, flang-23, flang-new).  Tested with LLVM 23.  LLVM 18 (flang-new) gives wrong results with OpenMP.
#  If openblas is compiled with pthreads, its threads compete with OpenMP: export OPENBLAS_NUM_THREADS=1
#  -Ofast (-O3 -ffast-math) may change the results with respect to other compilers.


ifneq ($(findstring flang,$(F77)),)

   #   Never tried profiling

   PROF=

   #   The next three choices indicate how FFTS and linear algebra are dealt during execution.

   #   indicates if blas and lapack must be compiled (true/false), instead of relying on libraries.

   COMPBLAS=false
   # COMPBLAS=true

   # MKLEXTRALIB=false
   MKLEXTRALIB=true

   #   Choice of FFT package (ncar/vfft/fftw3).

   FFT=vfft
   # FFT=ncar
   # FFT=fftw3

   #   Choice of hk_psi implementation (reference)

   HKPSI=reference

   #   Compiling options and libraries.  Must have the chosen library installed.
   #   The OpenMP flag is needed when linking (OpenMP runtime library).

   ifeq ($(DEBUG),false)
      FCOPTS=-O3 $(PROF)
   else
      FCOPTS=-g -O0
   endif

   # openblas
   LIBS=$(FCOMP) -lopenblas

   # defaults
   # LIBS=$(FCOMP) -llapack -lblas

   # with COMPBLAS=true
   # LIBS=$(FCOMP)

   FCEXTRA=
   FCSAFE=-O0

endif



#  OpenMP flag FCOMP.  It is only used for the files with OpenMP directives
#  (omp, fft/_cfft, hk_psi), see their Makefiles, and in LIBS of nvfortran and
#  flang when linking the executables (OpenMP runtime library).  Empty if OPENMP=false.

FCOMP=
ifeq ($(OPENMP),true)
   ifeq ($(F77),gfortran)
      FCOMP=-fopenmp
   else ifneq ($(findstring flang,$(F77)),)
      FCOMP=-fopenmp
   else ifneq ($(filter $(F77),nvfortran pgfortran),)
      FCOMP=-mp
   else ifeq ($(F77),ifx)
      FCOMP=-qopenmp
   endif
endif
