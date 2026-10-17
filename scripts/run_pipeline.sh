#!/bin/bash
# Run from the supplied all-visit panel. Preprocessing is a separate raw-data step.
set -euo pipefail
R2="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
S="$R2/scripts"
mkdir -p "$R2/logs" "$R2/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
START="${START:-1}"
END="${END:-10}"
run() {
  local n=$1 label=$2
  shift 2
  if (( n < START || n > END )); then return 0; fi
  echo "[$n] $label: $(date)"
  "$@" > "$R2/logs/step_${n}_${label}.log" 2>&1
}
run 1 M1 Rscript "$S/ckd_msm_M1.R"                                   # Tables 4, 5, 9; Figure 5
run 2 homogeneous_gof Rscript "$S/diag_stratified_gof.R"             # Table C4
run 3 full_gompertz Rscript "$S/nhm_gompertz.R"                      # Table 7; ~6 h with nhm (on a Slurm cluster: sbatch scripts/submit_nhm_gompertz.sh)
run 4 gompertz_gof Rscript "$S/diag_gompertz_gof.R"                  # Table C5
run 5 cv Rscript "$S/ckd_msm_M1_cv.R"                                # Tables 6, C6, C7 (Figure C1 is drawn in step 7)
run 6 prevalence Rscript "$S/prevalence_gompertz.R"                  # Figures 3-4, Table 8 (Figure 3's band uses step 5's output)
run 7 cv_figures bash -c 'Rscript "$1" && Rscript "$2"' _ "$S/plot_cv_ll.R" "$S/plot_cv_forest.R"   # Figure 2; Figure C1 (forest plots)
run 8 bootstrap Rscript "$S/boot_patient_level_ci.R"                 # Table C2
run 9 external_oe Rscript "$R2/external_validation/scripts/check_B_oe_transitions.R"   # Tables 10-11 (needs step 3 output: Gompertz predictions)
run 10 param_recovery Rscript "$S/sim_parameter_recovery.R"          # Appendix C.4, Table C3 (parameter recovery, full cohort x 500; ~2.5 h on 8 local cores; on a Slurm cluster use submit_param_recovery.sh)
echo "Selected steps completed: $(date)"
