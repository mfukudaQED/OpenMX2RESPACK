# Installation and build

[README](../README.md) · [Examples](../examples/README.md)

## Requirements

The reference build platform is Linux x86-64. The successful build stack was Intel oneAPI 2023.0.0; other installations must provide compatible compiler and library interfaces. The commands below are general environment templates, not a claim of tested portability to every OS or MPI distribution.

| Dependency | Purpose |
|---|---|
| C11 compiler, GNU make | Compilation |
| MPI C wrapper and matching launcher | Distributed computation |
| OpenMP compiler/runtime | Threading |
| Intel oneMKL LP64 with LAPACKE and CBLAS | Dense eigensolver and linear algebra |
| spglib C shared library | Runtime symmetry operations |
| OpenMX 4.0 + official patch 4.0.1 and its PAO/VPS data | Input generation, separate installation |
| Compatible RESPACK | Screening and W/J, separate installation |

Install these using your environment's package manager or upstream instructions. Relevant projects: [OpenMX](https://www.openmx-square.org/), [spglib](https://spglib.github.io/spglib/), [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html). The reference spglib version was 1.16.0. A compatible library must export spg_get_symmetry, spg_get_multiplicity and the three version functions. Specify the actual C shared-library filename in symmetry.spglib_library. A standalone C library is preferred to a Python extension; Python is not a normal runtime requirement.

## Default LAPACK build

Obtain the source from the project repository (once the initial publication is available), or use an existing local source directory.

```bash
git clone https://github.com/mfukudaQED/OpenMX2RESPACK.git
cd OpenMX2RESPACK
```

Activate your installed oneMKL and MPI environment using its installation instructions. For example, if the standard oneAPI environment script is installed at this path:

```bash
source /opt/intel/oneapi/setvars.sh
```

The actual path may differ. Ensure mpicc uses a C compiler compatible with -fopenmp (the default flags are GCC-style), and matches the runtime used by mpiexec. Then, in the source directory:

```bash
: "${MKLROOT:?Set MKLROOT to your oneMKL installation}"
command -v mpicc
make -j4 MPICC=mpicc
./omx2respack --help
ldd ./omx2respack
```

The default link uses LP64 sequential oneMKL and OpenMP in the converter. It expects MKLROOT/include and MKLROOT/lib/intel64. For installations with another library directory, override PROD_LAPACK_LIBS and PROD_LAPACK_CPPFLAGS. Example only, with MKL_LIBDIR set to the actual directory:

```bash
export MKL_LIBDIR=/path/to/mkl/lib
make -j4 MPICC=mpicc \
  PROD_LAPACK_CPPFLAGS="-I$MKLROOT/include" \
  PROD_LAPACK_LIBS="-L$MKL_LIBDIR -Wl,-rpath,$MKL_LIBDIR -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread"
```

When changing the compiler or ABI in an already built directory, run make production-clean before rebuilding. This target cleans build products; keep calculation data elsewhere. Set make -j to the available CPU allocation. Do not mix incompatible MPI or OpenMP runtimes in one executable. Normal builds do not require OpenSSL/libcrypto.

## Optional ELPA2 build

This is not needed for the default LAPACK workflow. Obtain compatible OpenMX ELPA 2018.05.001 objects separately using a matching Intel MPI, Intel Fortran, Intel OpenMP and LP64 MKL/ScaLAPACK stack. The reference uses mpiicc and mpiifort from oneAPI 2023.0.0; newer toolchains may require appropriate overrides and are not demonstrated here.

```bash
make -j4 production-elpa2 \
  ELPA2_MPICC=mpiicc ELPA2_MPIFC=mpiifort \
  ELPA2_DIR=/path/to/elpa_objects
./omx2respack-elpa2 --help
ldd ./omx2respack-elpa2
```

The Makefile's ELPA2_NAMES gives the exact 22-object list; use ELPA2_OBJECTS for an explicit compatible list/archive. Do not link the OpenMX main program. The external objects are not shipped; check their applicable licenses. Use the corresponding JSON solver: lapack for omx2respack, elpa2 for omx2respack-elpa2.

## Build variables

| Variable | Purpose |
|---|---|
| MPICC, PROD_CFLAGS, PROD_OMPFLAGS | C compiler and flags for LAPACK |
| PROD_LAPACK_CPPFLAGS, PROD_LAPACK_LIBS | Header and LP64 linear-algebra link options |
| PROD_LDLIBS | Other system libraries |
| ELPA2_MPICC, ELPA2_MPIFC | Matching C and Fortran MPI wrappers |
| ELPA2_CFLAGS, ELPA2_FFLAGS, ELPA2_OMPFLAGS | ELPA2 compiler flags |
| ELPA2_DIR, ELPA2_OBJECTS, ELPA2_LIBS | Compatible ELPA objects and link options |

## Running on clusters

Load the same compatible environment at build and run time. Use your scheduler's prescribed MPI launcher. [Generic Slurm example](../examples/run.sbatch) is a template; set partition, account, nodes, tasks, memory policy and time according to local rules. The separate [ohtaka SKILL](../skills/openmx2respack-ohtaka/SKILL.md) records the tested site-specific environment.

S8 source revision 239f1aa built both executables successfully in Job3235273. The source package and generic commands in this guide have not been rebuilt or tested outside the historical environment. A successful build does not guarantee numerical accuracy for every material.
