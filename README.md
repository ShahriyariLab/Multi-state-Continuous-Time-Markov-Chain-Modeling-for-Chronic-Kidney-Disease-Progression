# Code and data for "Multi-state Continuous-Time Markov Chain Modeling for Chronic Kidney Disease Progression"

Everything used to produce the numbers, tables and figures of the manuscript and its appendices,
together with the data. The manuscript itself is not included.

This is version 2 of the archive. It contains everything in version 1 and the analyses listed under
"Additional analyses (version 2)". Results of version 1 are unchanged. Six scripts of version 1 were
edited: `ckd_msm_M1.R` and `preprocess_dx.py` gained the options listed below (their defaults give the
version-1 outputs), and `run_pipeline.sh` and three `submit_*.sh` use a renamed root variable. In the
logs, absolute paths were replaced by `./`; some logs were written by earlier versions of the scripts
and differ from a rerun in messages only. `synthea_output/` and `synthea_v4.0.0.jar` are the same as in
version 1. The jar reports build version `v3.4.0-18-ga07a65555`, the commit directly before the v4.0.0
tag, which changes only the version number.

## Contents

| Directory / file | What it holds |
|---|---|
| `synthea_output/csv/` | Raw Synthea export of the main cohort: `patients.csv`, `conditions.csv`, `observations.csv` (about 76 GiB, uncompressed, exactly as written by Synthea). **Not in the GitHub repository**; archived on Zenodo (see below) |
| `synthea_output/metadata/` | Synthea run metadata (JSON) |
| `synthea_v4.0.0.jar` | The Synthea release used (v4.0.0). **Not in the GitHub repository**; archived on Zenodo and available from the Synthea releases page |
| `logs/synthea_fullhist_200k_20260917_141225.log` | Synthea generation log |
| `data_processed/ckd_panel_dx_nothin.csv.gz` | Analytic panel built from the raw export by `scripts/preprocess_dx.py`, gzip-compressed (unpack before running, see Running) |
| `data_processed/ckd_panel_dx_nodxegfr.csv.gz` | The same panel without the stage-diagnosis dates and the eGFR measurements recorded on the same dates, gzip-compressed |
| `masterplan_dataset/` | MASTERPLAN and NephroTest files as released with van den Brand et al. (2019), with their codebook and readme |
| `external_validation/` | External-cohort preprocessing and observed-versus-expected check: `scripts/`, processed panels in `data/`, outputs in `results/` |
| `scripts/` | Preprocessing, model fitting, cross-validation, bootstrap, prevalence, parameter recovery, figures |
| `checks/` | Scripts that compute numbers quoted in the text but not written by the pipeline, with their outputs |
| `results/` | Fitted-model objects (`.rds`) and all analysis outputs |
| `logs/` | Pipeline step logs and Slurm job logs of the runs reported in the manuscript |

All paths are relative to this directory; run every command below from here.

The raw Synthea export and the Synthea jar exceed GitHub's file-size limit and are archived on Zenodo
(DOI [10.5281/zenodo.23441480](https://doi.org/10.5281/zenodo.23441480)); place them at the paths above to rerun the
preprocessing or the checks that need the raw export. Everything else is in this repository.

## Data

The synthetic cohort was generated with Synthea v4.0.0, seed 1219, target population 200,000,
Massachusetts, complete patient histories (`exporter.years_of_history = 0`). The export contains
230,285 individuals (200,000 alive at the end of the simulation, 30,285 deceased).

`scripts/preprocess_dx.py` builds the analytic panel from `conditions.csv`, `patients.csv` and
`observations.csv`. Each eGFR observation time and each diagnosis date is assigned the most recent
recorded CKD diagnosis (Stages 1–4 from the stage diagnoses, Stage 5 from end-stage renal disease);
observations and deaths on or after a renal transplant are removed (the patient is censored at
transplant); every patient must have at least two records. All observation times are kept (no
thinning) and stages are not modified. The resulting panel has 22,360 patients, 2,571,952 records,
2,549,592 consecutive observation pairs and 3,882 deaths, with no backward stage changes and no
non-positive time intervals within a patient.

SHA-256 of `data_processed/ckd_panel_dx_nothin.csv` (after unpacking):
`b857d5431435c9271152bb5ac9d21b5daa48799905d4cbe73c1db1ec8dc9a57a`.
Rebuilding the panel from the raw export reproduces this checksum.

The external cohorts are the MASTERPLAN (training file) and NephroTest (validation file) data of
van den Brand et al. (2019), DANS doi:10.17026/dans-znb-th2w, CC BY-NC 4.0.
`external_validation/data/validation_long_parsed.csv` is `validation.long.tab` converted to a plain CSV.

## Environment

- R 4.4 or later with `msm`, `nhm`, `expm`, `parallel` (the server runs used R 4.4.0, msm 1.8.2, nhm 0.1.2, expm 1.0.0; the local runs of version 2 used R 4.5.3)
- Python 3 with `pandas` and `numpy` (`verify_closed_forms.py` also uses `scipy`)
- Java 17, only to regenerate the cohort with Synthea
- A Unix shell (bash, grep, cut) for `run_pipeline.sh`, the Slurm scripts and the eGFR extraction in `preprocess_dx.py`

## Scripts

### Pipeline (`scripts/run_pipeline.sh`, steps 1–10)

| Step | Script | What it does | Outputs | Manuscript |
|---|---|---|---|---|
| 1 | `ckd_msm_M1.R` | Fits the homogeneous model M1 (covariates sex and hypertension at cohort entry) with `msm`; baseline rates, hazard ratios, mean sojourn times, survival curves | `results/M1dx_msm_hom.rds`, `results/M1dx_params_*.csv`, `results/M1dx_sojourn_4profiles.csv`, `results/M1dx_survival_*.pdf`, `results/M1dx.log` | Tables 4, 5; Table 9 estimates (intervals: `survival_ci.R`) |
| 2 | `diag_stratified_gof.R` | Observed versus expected transitions under M1, stratified by age, interval length, starting state and covariate group | `results/M1dx_gof_stratified_*` | Table C4 |
| 3 | `nhm_gompertz.R` | Fits the age-dependent (Gompertz) extension, λ_ij(t; z) = a_ij exp(b_ij (t − 60) + β_ij′z) for all nine transitions, with `nhm` (forward Kolmogorov equations solved numerically); starting values from M1; likelihood-ratio test and AIC against M1; times both fits on the same node | `results/Mgompertz_nhm.rds`, `results/Mgompertz_nhm_*.csv`, `results/Mgompertz_nhm.log` | Table 7 |
| 4 | `diag_gompertz_gof.R` | Observed versus expected transitions under the Gompertz model, compared with M1, by age and interval length | `results/Mgompertz_gof_vs_hom_*.csv`, `results/Mgompertz_gof.log` | Table C5 |
| 5 | `ckd_msm_M1_cv.R` | 10 × 5-fold cross-validation (folds stratified by initial stage, seed 42 + r for repeat r); fits M1 and the no-covariate model M0 on each training set; held-out log-likelihood per pair, stratified and patient-level comparisons, out-of-sample prevalences, per-split parameters | `results/cv_10x5/` | Tables 6, C8, C9 |
| 6 | `prevalence_gompertz.R` | Observed and predicted state prevalences at ages 40, 45, …, 85 under M1 and the Gompertz model; calibration | `results/prev_cmp_*` (figures as PDF and EPS) | Figures 3–4, Table 8 |
| 7 | `plot_cv_ll.R`, `plot_cv_forest.R` | Figures from the saved cross-validation results, without refitting: held-out log-likelihood of M0 and M1 per split; forest plots of the M1 hazard ratios (full model and mean ± 1 SD over the 50 splits) | `results/cv_10x5/M1dx_cv_ll.{pdf,eps}`, `results/cv_10x5/M1dx_hr_{sex,htn}.pdf` | Figure 2, Figure C1 |
| 8 | `boot_patient_level_ci.R` | Patient-level bootstrap (200 resamples of whole patients) of the M1 parameters, compared with the Wald intervals | `results/boot_patient_level_*` | Table C2 (width ratios: `checks/boot_width_ratio.R`) |
| 9 | `external_validation/scripts/check_B_oe_transitions.R` | Observed versus expected stage transitions over consecutive eGFR pairs in MASTERPLAN and NephroTest, predicted by the Synthea-fitted M1 and Gompertz models without refitting; one scenario per hypertension value | `external_validation/results/` | Tables 10–11 |
| 10 | `sim_parameter_recovery.R` | Parameter recovery: 500 panels simulated from the fitted M1 on the cohort's own covariates and observation times, each refitted with the same `msm` call | `results/param_recovery_*` | Table C3 |

Helper: `gompertz_rates.R` computes the Gompertz transition rates from the `nhm` fit and is sourced
by steps 4 and 6.

### Other scripts

| Script | What it does |
|---|---|
| `scripts/preprocess_dx.py` | Builds `data_processed/ckd_panel_dx_nothin.csv` from the raw export (see Data) |
| `external_validation/scripts/preprocess_external.py` | Builds the external panels in `external_validation/data/` from `masterplan_dataset/` (see External cohorts) |
| `scripts/verify_closed_forms.py` | Checks every closed-form transition probability of Appendices A and B against the matrix exponential for random admissible generators |
| `scripts/submit_*.sh` | Slurm job scripts for the long runs: Gompertz fit, cross-validation, bootstrap, parameter recovery (array of runs, then `submit_param_recovery_aggregate.sh`); submit from this directory with an activated R environment |
| `checks/manuscript_numbers.R` | Numbers quoted in the text from the saved models and panel: cross-validation summary, survival, prevalence denominators (Table C10), visit spacing by stage (Table C1), aggregate O/E, follow-up length → `checks/manuscript_numbers.log` |
| `checks/manuscript_numbers.py` | Numbers quoted in the text that are not in a results table: hypertension at entry and later onset, patients censored at transplant (needs the raw export), and the patient-level cross-validation summary (Table C8) → `checks/manuscript_numbers_py.log` |
| `checks/manuscript_tables_from_model.R` | LaTeX rows for the baseline-rate and hazard-ratio tables (Tables 4–5) from `results/M1dx_msm_hom.rds` → `checks/manuscript_tables_from_model.tex` |
| `checks/param_recovery_table.R` | LaTeX rows for Table C3 from `results/param_recovery_summary.csv` → `checks/param_recovery_table.log` |
| `checks/pearson_gof.R` | Pearson-type goodness-of-fit statistic for M1 (`pearson.msm` with `pval = FALSE`) → `checks/pearson_gof.csv`, `checks/pearson_M1dx.rds` |
| `checks/m1_deathexact.R` | Refits M1 treating death as observed at an exact time (`deathexact`) and compares with the main fit → `checks/m1_deathexact_compare.csv` (Table C6) |
| `checks/stage5_death_timing.py` | Time from Stage 5 entry to death in the panel and in the raw export → `checks/stage5_death_timing.log`, `checks/stage5_hazard_by_time_since_entry.csv` |

## Additional analyses (version 2)

| Script | What it does | Outputs | Manuscript |
|---|---|---|---|
| `scripts/preprocess_dx.py` with `DROP_DX_EGFR=1` | Builds the panel without the observations recorded on the dates of stage diagnoses (the diagnosis dates and the eGFR measurements on the same dates) | `data_processed/ckd_panel_dx_nodxegfr.csv`, `data_processed/preprocess_dx_nodxegfr_summary.csv` | Appendix C.6 |
| `scripts/ckd_msm_M1.R`, `scripts/diag_stratified_gof.R` with `PANEL_FILE`, `FIT_PREFIX`, `GOF_PREFIX` | M1 and the stratified observed-versus-expected check on that panel | `results/M1dx_nodxegfr_*` | Tables C6, C7 |
| `scripts/compare_nodxegfr.R` | Compares the two fits (from the fitted objects) and the interval-length check | `results/compare_nodxegfr_*.csv` | Tables C6, C7 |
| `scripts/gompertz_table7_identifiability.R` | Estimates and 95% intervals of the age-dependent model; Hessian eigenvalues and correlations | `results/gompertz_params_ci.csv`, `results/gompertz_identifiability.csv` | Table 7, Section 4.4 |
| `scripts/survival_age60.R` | Sojourn times, expected years until death and median survival from Stage 1 for entry at age 60, under M1 and the age-dependent model; grid and truncation checks | `results/survival_age60*.csv` | Appendix C.9 |
| `scripts/survival_ci.R` | Simulation intervals for these quantities (Slurm array of 25 tasks) | `results/survival_ci/` | Appendix C.10 |
| `scripts/survival_ci_aggregate.R` | Combines the tasks, median survival intervals, Figure 5 | `results/survival_ci_table.csv`, `results/survival_ci_curves.csv`, `results/M1_survival_{time,curve}_ci.{pdf,eps}` | Figure 5, Table C11 |
| `scripts/m1_elasticity.R` | Elasticities of the expected years until death under M1 and the delta-method variance by group of rates | `results/m1_elasticity*.csv` | Table C12 |
| `scripts/masterplan_fit.R` | Fits the model directly to MASTERPLAN (ESKD and death as absorbing states, sex as covariate) | `results/masterplan_fit.rds` | Appendix C.12 |
| `scripts/masterplan_summary.R` | Estimates, identifiability (in the parametrisation of the paper), Pearson-type test (settings of Section 4.3) and predicted eGFR pairs of that fit | `results/masterplan_*.csv` | Table C13 |
| `scripts/make_tables_9_c11_c12.py`, `scripts/make_table_c13.R` | LaTeX rows of Tables 9, C11, C12 and C13 | `results/tab_*.tex` | Tables 9, C11–C13 |
| `checks/external_errors_pp.R` | RMSE and MAE of Section 4.6, in percentage points | `checks/external_errors_pp.*` | Section 4.6 |
| `checks/boot_width_ratio.R` | Bootstrap-to-Wald width ratios against the main M1 fit | `checks/boot_width_ratio.*` | Section 4.2, Table C2 |

```bash
# Panel without the observations recorded on the dates of stage diagnoses, M1 and the stratified check on it
RAW_DIR=synthea_output/csv DROP_DX_EGFR=1 python scripts/preprocess_dx.py
PANEL_FILE=data_processed/ckd_panel_dx_nodxegfr.csv FIT_PREFIX=M1dx_nodxegfr Rscript scripts/ckd_msm_M1.R
PANEL_FILE=data_processed/ckd_panel_dx_nodxegfr.csv GOF_PREFIX=M1dx_nodxegfr_gof_stratified \
  MODEL_RDS=results/M1dx_nodxegfr_msm_hom.rds Rscript scripts/diag_stratified_gof.R
Rscript scripts/compare_nodxegfr.R

# Age-dependent model: Table 7, entry at age 60, intervals (needs nhm; run on the cluster)
Rscript scripts/gompertz_table7_identifiability.R
sbatch scripts/submit_survival_age60.sh
sbatch scripts/submit_survival_ci.sh                # then:
Rscript scripts/survival_ci_aggregate.R

# Elasticities, MASTERPLAN fit, table rows
Rscript scripts/m1_elasticity.R
Rscript scripts/masterplan_fit.R
Rscript scripts/masterplan_summary.R
python scripts/make_tables_9_c11_c12.py
Rscript checks/external_errors_pp.R
Rscript checks/boot_width_ratio.R
Rscript scripts/make_table_c13.R
```

Notes on the reported runs:

- Removing the observations recorded on the dates of stage diagnoses (53,794 eGFR measurements before the other
  filters, and the diagnosis dates) leaves 2,506,325 records from 22,059 patients; the largest relative
  change in the 27 parameters of M1 is 3.3%.
- `survival_age60.R` and `survival_ci.R` were run with R 4.4.0, msm 1.8.2 and nhm 0.1.2 (Slurm logs in
  `logs/slurm/`). In nhm 0.1.2, `state_life_expectancy()` needs a global `times`, and `sim = TRUE`
  needs the Hessian symmetrised; both are handled in the scripts and do not change the model.
- The MASTERPLAN fit converged (code 0) with 12 free parameters in about 3 minutes.

## External cohorts

`preprocess_external.py` maps each eGFR value to a stage with the thresholds 90, 60, 30 and 15
(same-timestamp duplicates take the more severe stage); identifies oscillating runs (readings
confined to one pair of adjacent stages that return from the more to the less severe stage at least
twice); outside those runs, replaces the middle reading of an A–B–A triple of adjacent stages by A;
applies a cumulative maximum to the remaining reversals; and keeps patients with at least two
readings. No readings are removed by thinning. In the output panels `state_raw` is the eGFR stage,
`state_local` the stage after the single-reading correction, and `state` the stage used.

`check_B_oe_transitions.R` reads `results/M1dx_msm_hom.rds` and `results/Mgompertz_nhm.rds`; nothing
is fitted on the external data. For each pair it computes the transition probabilities from the full
six-state generator and conditions them on ending in Stages 1–4, so that every pair contributes one
observed and a total of one expected count. The cohorts have no hypertension variable, so results are
reported for each hypertension value; the two scenarios use the same pairs and are not a confidence
interval. Outputs: `ext_oe_transitions.csv` (unrounded expected counts, by cohort, model and
hypertension value), `ext_oe_errors.csv` (RMSE and MAE over the informative cells), and the logs.

## Running

```bash
# Unpack the analytic panels (required before any of the steps below)
gunzip -k data_processed/ckd_panel_dx_nothin.csv.gz data_processed/ckd_panel_dx_nodxegfr.csv.gz

# Rebuild the analytic panel from the raw export (optional; the panel is supplied)
RAW_DIR=synthea_output/csv python scripts/preprocess_dx.py

# All ten steps; overwrites the outputs in results/ (the Gompertz fit, cross-validation,
# bootstrap and parameter recovery take hours)
bash scripts/run_pipeline.sh

# A range of steps, e.g. only the figures drawn from the saved cross-validation results
START=7 END=7 bash scripts/run_pipeline.sh

# External cohorts
python external_validation/scripts/preprocess_external.py > external_validation/results/preprocess_external.log
Rscript external_validation/scripts/check_B_oe_transitions.R

# Numbers quoted in the text
Rscript checks/manuscript_numbers.R
RAW_DIR=synthea_output/csv python checks/manuscript_numbers.py
```

The pipeline stops at the first error and writes `logs/step_<n>_<name>.log`. Step 6 uses the
out-of-sample prevalences written by step 5, and step 9 uses the Gompertz fit of step 3. The number
of parallel workers is set with `MC_CORES` (cross-validation), `BOOT_CORES` and `BOOT_B`
(bootstrap), and `SIM_CORES`, `SIM_N_REPS` (parameter recovery). The preprocessing script caches the
eGFR times in `data_processed/cache/`; use a new `PROCESSED_DIR` when switching to a different raw
export.

On a Slurm cluster, from this directory and with the R environment activated:

```bash
mkdir -p logs/slurm
sbatch scripts/submit_nhm_gompertz.sh
sbatch scripts/submit_ckd_cv_repeats.sh
sbatch scripts/submit_boot_cpu.sh
sbatch scripts/submit_param_recovery.sh            # then:
sbatch scripts/submit_param_recovery_aggregate.sh
```

Approximate run times of the reported runs: M1 about 2 minutes; Gompertz with `nhm` about 6.2 hours
(4 cores, AMD EPYC 9654); cross-validation about 2.7 hours (10 workers); bootstrap about 10 hours;
parameter recovery about 2.5 hours on 8 cores. The Slurm logs of these runs are in `logs/slurm/`.

## Notes on the reported runs

- Cross-validation: the optimizer converged (return code 0) for M1 and M0 in all 50 splits. In 9
  splits the numerically computed Hessian of the M1 fit is not positive definite; their point
  estimates are kept in `results/cv_10x5/M1dx_cv_params.csv` with missing interval columns
  (`m1_foundse = FALSE`). Which splits are affected can differ across platforms.
- Bootstrap: 199 of the 200 refits returned an estimate; one failed in `msm`.
- Parameter recovery: all 500 fits converged; the Hessian was not positive definite in 3, so coverage
  uses the remaining 497.
