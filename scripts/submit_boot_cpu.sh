#!/bin/bash
#SBATCH --job-name=ckd-boot-ci
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Submit from the repository root with an activated R environment.
set -euo pipefail
R2="${REVISE2_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$R2"
test -f scripts/ckd_msm_M1.R
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

export BOOT_B=200
export BOOT_CORES=8

Rscript scripts/boot_patient_level_ci.R
