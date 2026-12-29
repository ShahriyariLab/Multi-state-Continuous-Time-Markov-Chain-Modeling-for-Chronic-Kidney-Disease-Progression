#!/bin/bash
#SBATCH --job-name=ckd-cv-repeat
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Submit from the repository root with an activated R environment.
set -euo pipefail
ROOT="${ROOT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$ROOT"
test -f scripts/ckd_msm_M1.R
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

OUT_DIR="${ROOT}/results/cv_10x5"
PANEL_FILE="${ROOT}/data_processed/ckd_panel_dx_nothin.csv"

mkdir -p "${OUT_DIR}"
export OUT_DIR
export PANEL_FILE
export MSM_FINAL_RDS="${ROOT}/results/M1dx_msm_hom.rds"
export N_REPEATS=10
export N_FOLDS=5
export MC_CORES="${SLURM_CPUS_PER_TASK:-10}"
# Each fold uses one process; prevent threaded math libraries from oversubscribing.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

echo "Starting 10 x 5-fold CV with ${MC_CORES} CPUs at $(date)"
Rscript scripts/ckd_msm_M1_cv.R
echo "Finished 10 x 5-fold CV at $(date)"
