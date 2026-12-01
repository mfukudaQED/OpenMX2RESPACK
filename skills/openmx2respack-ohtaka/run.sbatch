#!/usr/bin/env bash
#SBATCH --job-name=openmx2respack
#SBATCH --partition=i8cpu
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=converter-%j.out
#SBATCH --error=converter-%j.err

# ohtaka conversion template; adjust resources and paths to the approved job.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
BIN=${BIN:-./omx2respack}
CONFIG=${CONFIG:-converter.covariant.json}
mkdir -m 700 "tmp_${SLURM_JOB_ID:?}"
export TMPDIR="$PWD/tmp_$SLURM_JOB_ID" TMP="$PWD/tmp_$SLURM_JOB_ID" TEMP="$PWD/tmp_$SLURM_JOB_ID"
source /usr/share/Modules/init/bash
module purge
module load oneapi_compiler/2023.0.0 oneapi_mkl/2023.0.0 oneapi_mpi/2023.0.0
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_STACKSIZE=256M
export I_MPI_COLL_EXTERNAL=no I_MPI_FABRICS=shm:ofi FI_PROVIDER=psm3
export UCX_TLS='self,sm,ud' I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 "$BIN" "$CONFIG"
