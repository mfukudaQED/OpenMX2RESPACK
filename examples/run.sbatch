#!/usr/bin/env bash
#SBATCH --job-name=openmx2respack
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --output=converter-%j.out
#SBATCH --error=converter-%j.err

# Generic Slurm template. Add the site-specific account, partition and MPI flags.
# Activate the matching compiler/MPI/oneMKL environment before submission.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
BIN=${BIN:-./omx2respack}
CONFIG=${CONFIG:-converter.covariant.json}
mkdir -m 700 "tmp_${SLURM_JOB_ID:?}"
export TMPDIR="$PWD/tmp_$SLURM_JOB_ID"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" MKL_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
# Adjust srun MPI options to your site's supported MPI implementation.
srun "$BIN" "$CONFIG"
