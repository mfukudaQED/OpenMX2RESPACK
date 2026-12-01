---
name: openmx2respack-ohtaka
description: Build and run OpenMX2RESPACK and the separate official RESPACK workflow on ISSP System B ohtaka with Intel oneAPI 2023.0.0 and Slurm.
---

# OpenMX2RESPACK on ohtaka

Scope: ISSP System B CPU nodes. This is site-specific, separate from the general installation and examples. Follow current ISSP rules, local AGENTS.md and the user's authorization. Check current module and partition availability; historical settings are not guaranteed to remain available. Do not apply this recipe to other clusters.

## Environment

Use an allocated compute node for compilation and substantial calculation. Keep source and important results in authorized persistent storage, scratch calculations in the user's allocated work area. Do not write temporary data to shared /tmp, /var/tmp or /dev/shm. Check current quota and points before substantial runs. Do not specify --mem-per-cpu in sbatch. Do not submit jobs or change protected outputs without approval.

```bash
source /usr/share/Modules/init/bash
module purge
module load oneapi_compiler/2023.0.0 oneapi_mkl/2023.0.0 oneapi_mpi/2023.0.0
export I_MPI_COLL_EXTERNAL=no I_MPI_FABRICS=shm:ofi FI_PROVIDER=psm3
export UCX_TLS='self,sm,ud'
export I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_STACKSIZE=256M
```

Use the same modules for build and run. Confirm MKLROOT and MPI wrappers. Use srun --mpi=pmi2 --cpu-bind=cores rather than mpiexec/mpirun. CPU nodes have 128 cores in the demonstrated system.

## Build

In an approved build allocation, using the source directory as the build working directory:

```bash
make -j4 MPICC=mpicc
make -j4 production-elpa2 ELPA2_MPICC=mpiicc ELPA2_MPIFC=mpiifort ELPA2_DIR=/path/to/elpa_objects
```

The second command is optional and requires the matching 22 external OpenMX ELPA 2018.05.001 objects. Both S8 builds succeeded on oneAPI 2023.0.0 (Job3235273). Do not link OpenMX main. Check exit status, executable presence and ldd/--help, without repeating unrelated tests.

Prefer an independent compatible spglib C library. Historical runs used a spglib 1.16.0 Python extension with LD_PRELOAD=/usr/lib64/libpython3.6m.so.1.0. That preload is only for the compatible extension on that installation; verify availability and dependencies before using it. Do not set it for normal standalone C libraries or other programs.

## OpenMX and conversion

For a 128-core node, 32 MPI × 4 OMP is an observed baseline for GaAs/La2CuO4 conversion, not a universal optimum. The OpenMX executable itself requires -nt matching OMP_NUM_THREADS. The converter takes only its JSON argument, not -nt. Set data and library paths in the supplied input and JSON before execution.

```bash
export OMP_NUM_THREADS=4
srun --mpi=pmi2 --cpu-bind=cores -n 32 -c 4 /path/to/openmx material.dat -nt 4 > openmx.stdout
srun --mpi=pmi2 --cpu-bind=cores -n 32 -c 4 /path/to/omx2respack-elpa2 converter.covariant.json
```

Use a suitable allocation (i8cpu is a short debug queue, historically 30 minutes; use production partitions for longer work). [Site-specific batch template](run.sbatch) is for conversion only and must be adapted to actual inputs, time and partition. The older 8-rank baseline is also valid as a starting example. Do not copy old absolute user paths. Require exit status 0 and COMPLETE.

## RESPACK

Follow the same input/output separation as the general example. Use matching official RESPACK binaries and their supported MPI/OpenMP environment. Historical ordinary resource baselines: SrVO3 static 128 MPI × 4 OMP / 4 qcomm, GaAs 30 × 4 / 10, La2CuO4 28 × 4 / 7. The larger Job3235609 used 256/120/112 ranks respectively; SrVO3 was slower (5845 vs 3205 s), while GaAs and La2CuO4 improved, with symmetry and MPI changes combined. Use actual q-point distribution, divisibility and available resources to choose ranks. W3D/J3D each used 1 MPI × 128 OMP. Prefer separate properly allocated 128-CPU/task steps or jobs; a parent allocation with 4 CPU/task triggered a Slurm warning (128 > 4) in Job3235609 despite successful execution. Do not assume this is portable.

Use srun inside allocated resources, keep each W/J stage in a separate directory, create dir-model and use the matching new dir-eps. For example, in a W3D allocation with one task and 128 CPUs/task:

```bash
export OMP_NUM_THREADS=128 OMP_PROC_BIND=spread
srun --mpi=pmi2 --cpu-bind=cores -n 1 -c 128 /path/to/calc_w3d < input.in > stdout 2> stderr
```

J3D analogously. Use sufficient time and never oversubscribe nodes. Check exit codes, output files, and sacct for elapsed time and MaxRSS. MaxRSS is maximum task memory, not total. Preserve results, inputs and logs before scratch expiry. The examples are configuration guidance, not newly executed tests; no job is automatically submitted.
