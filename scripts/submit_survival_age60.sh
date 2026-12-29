#!/bin/bash
#SBATCH --job-name=ckd-surv60
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Submit from the repository root with an activated R environment.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript scripts/survival_age60.R
# finer integration grid
NPT=6001 OUT_TAG=_npt6001 Rscript scripts/survival_age60.R
# upper limit of integration at age 260 instead of 210, same step
HORIZON=200 NPT=4001 OUT_TAG=_h200 Rscript scripts/survival_age60.R
