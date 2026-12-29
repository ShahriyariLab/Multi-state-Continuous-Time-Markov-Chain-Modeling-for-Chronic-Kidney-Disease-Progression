#!/bin/bash
#SBATCH --job-name=ckd-param-recovery
#SBATCH --array=1-10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/slurm/%x_%A_%a.out
#SBATCH --error=logs/slurm/%x_%A_%a.err

# Parameter recovery (Appendix C.4): 500 replicates on the full cohort, 50 per array task.
# Submit from the repository root with an activated R environment:
#   JOB=$(sbatch --parsable scripts/submit_param_recovery.sh)
#   sbatch --dependency=afterany:$JOB scripts/submit_param_recovery_aggregate.sh
# A task that is cut off can be resubmitted (e.g. sbatch --array=3 ...): finished replicates are skipped.
set -euo pipefail
ROOT="${ROOT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$ROOT"
test -f scripts/sim_parameter_recovery.R
test -f results/M1dx_msm_hom.rds
test -f data_processed/ckd_panel_dx_nothin.csv
mkdir -p logs/slurm results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

PER_TASK=50
export SIM_MODE=run
export SIM_N_PATIENTS=0
export SIM_N_REPS=500
export SIM_REP_FROM=$(( (SLURM_ARRAY_TASK_ID - 1) * PER_TASK + 1 ))
export SIM_REP_TO=$(( SLURM_ARRAY_TASK_ID * PER_TASK ))
export SIM_CORES="${SLURM_CPUS_PER_TASK:-16}"

echo "Task ${SLURM_ARRAY_TASK_ID}: replicates ${SIM_REP_FROM}-${SIM_REP_TO} on ${SIM_CORES} CPUs, start $(date)"
Rscript scripts/sim_parameter_recovery.R
echo "Task ${SLURM_ARRAY_TASK_ID}: finished $(date)"
