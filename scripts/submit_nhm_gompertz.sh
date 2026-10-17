#!/bin/bash
#SBATCH --job-name=ckd-nhm-gompertz
#SBATCH --partition=cpu
#SBATCH --constraint=amd9654
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Submit from the repository root with an activated R environment. One CPU type (AMD EPYC 9654) is
# requested so that the reported fitting times refer to known hardware. nhm solves one ODE
# system per covariate pattern (four: sex x hypertension), so NCORES=4; the remaining cores
# leave room for the msm fit and the Hessian.
set -euo pipefail
R2="${REVISE2_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$R2"
test -f scripts/nhm_gompertz.R
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NCORES="${NCORES:-4}"

Rscript scripts/nhm_gompertz.R
