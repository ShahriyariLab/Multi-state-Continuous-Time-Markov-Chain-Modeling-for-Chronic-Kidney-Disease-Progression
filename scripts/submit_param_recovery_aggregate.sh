#!/bin/bash
#SBATCH --job-name=ckd-param-recovery-agg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Combines results/param_recovery_reps/ into results/param_recovery_summary.csv,
# param_recovery_replicates.csv, param_recovery_transition_counts.csv and param_recovery.log.
# Safe to rerun at any time; it reports how many replicates are missing.
set -euo pipefail
ROOT="${ROOT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$ROOT"
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export SIM_MODE=aggregate SIM_N_REPS=500
Rscript scripts/sim_parameter_recovery.R
