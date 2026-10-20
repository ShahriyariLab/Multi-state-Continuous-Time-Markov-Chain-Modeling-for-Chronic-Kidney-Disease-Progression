# Code and data for "Multi-state Continuous-Time Markov Chain Modeling for Chronic Kidney Disease Progression"

Everything used to produce the numbers, tables and figures of the manuscript and its appendices,
together with the data. The manuscript itself is not included.

## Contents

| Directory / file | What it holds |
|---|---|
| `synthea_output/csv/` | Raw Synthea export of the main cohort: `patients.csv`, `conditions.csv`, `observations.csv` (about 76 GiB, uncompressed, exactly as written by Synthea). **Not in this GitHub repository**; archived on Zenodo (see below) |
| `synthea_output/metadata/` | Synthea run metadata (JSON) |
| `synthea_v4.0.0.jar` | The Synthea release used (v4.0.0). **Not in this GitHub repository**; archived on Zenodo and available from the Synthea releases page |
| `logs/synthea_fullhist_200k_20260917_141225.log` | Synthea generation log |
| `data_processed/ckd_panel_dx_nothin.csv.gz` | Analytic panel built from the raw export by `scripts/preprocess_dx.py`, gzip-compressed (unpack before running, see Running) |
| `masterplan_dataset/` | MASTERPLAN and NephroTest files as released with van den Brand et al. (2019), with their codebook and readme |
| `external_validation/` | External-cohort preprocessing and observed-versus-expected check: `scripts/`, processed panels in `data/`, outputs in `results/` |
| `scripts/` | Preprocessing, model fitting, cross-validation, bootstrap, prevalence, parameter recovery, figures |
| `checks/` | Scripts that compute numbers quoted in the text but not written by the pipeline, with their outputs |
| `results/` | Fitted-model objects (`.rds`) and all analysis outputs |
| `logs/` | Pipeline step logs and Slurm job logs of the runs reported in the manuscript |

All paths are relative to this directory; run every command below from here.

The raw Synthea export and the Synthea jar exceed GitHub's file-size limit and are archived with
this release on Zenodo (DOI [10.5281/zenodo.23441480](https://doi.org/10.5281/zenodo.23441480)); place them at the paths above to rerun the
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

- R 4.4 with `msm`, `nhm`, `expm`, `parallel` (the server runs used R 4.4.0, msm 1.8.2, expm 1.0.0)
- Python 3 with `pandas` and `numpy` (`verify_closed_forms.py` also uses `scipy`)
- Java 17, only to regenerate the cohort with Synthea

## Scripts

### Pipeline (`scripts/run_pipeline.sh`, steps 1–10)

| Step | Script | What it does | Outputs | Manuscript |
|---|---|---|---|---|
| 1 | `ckd_msm_M1.R` | Fits the homogeneous model M1 (covariates sex and hypertension at cohort entry) with `msm`; baseline rates, hazard ratios, mean sojourn times, survival curves | `results/M1dx_msm_hom.rds`, `results/M1dx_params_*.csv`, `results/M1dx_sojourn_4profiles.csv`, `results/M1dx_survival_*.pdf`, `results/M1dx.log` | Tables 4, 5, 9; Figure 5 |
| 2 | `diag_stratified_gof.R` | Observed versus expected transitions under M1, stratified by age, interval length, starting state and covariate group | `results/M1dx_gof_stratified_*` | Table C4 |
| 3 | `nhm_gompertz.R` | Fits the age-dependent (Gompertz) extension, λ_ij(t; z) = a_ij exp(b_ij (t − 60) + β_ij′z) for all nine transitions, with `nhm` (forward Kolmogorov equations solved numerically); starting values from M1; likelihood-ratio test and AIC against M1; times both fits on the same node | `results/Mgompertz_nhm.rds`, `results/Mgompertz_nhm_*.csv`, `results/Mgompertz_nhm.log` | Table 7 |
| 4 | `diag_gompertz_gof.R` | Observed versus expected transitions under the Gompertz model, compared with M1, by age and interval length | `results/Mgompertz_gof_vs_hom_*.csv`, `results/Mgompertz_gof.log` | Table C5 |
| 5 | `ckd_msm_M1_cv.R` | 10 × 5-fold cross-validation (folds stratified by initial stage, seed 42 + r for repeat r); fits M1 and the no-covariate model M0 on each training set; held-out log-likelihood per pair, stratified and patient-level comparisons, out-of-sample prevalences, per-split parameters | `results/cv_10x5/` | Tables 6, C6, C7 |
| 6 | `prevalence_gompertz.R` | Observed and predicted state prevalences at ages 40, 45, …, 85 under M1 and the Gompertz model; calibration | `results/prev_cmp_*` (figures as PDF and EPS) | Figures 3–4, Table 8 |
| 7 | `plot_cv_ll.R`, `plot_cv_forest.R` | Figures from the saved cross-validation results, without refitting: held-out log-likelihood of M0 and M1 per split; forest plots of the M1 hazard ratios (full model and mean ± 1 SD over the 50 splits) | `results/cv_10x5/M1dx_cv_ll.{pdf,eps}`, `results/cv_10x5/M1dx_hr_{sex,htn}.pdf` | Figure 2, Figure C1 |
| 8 | `boot_patient_level_ci.R` | Patient-level bootstrap (200 resamples of whole patients) of the M1 parameters, compared with the Wald intervals | `results/boot_patient_level_*` | Table C2 |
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
| `checks/manuscript_numbers.R` | Numbers quoted in the text from the saved models and panel: cross-validation summary, survival, prevalence denominators (Table C8), visit spacing by stage (Table C1), aggregate O/E, follow-up length → `checks/manuscript_numbers.log` |
| `checks/manuscript_numbers.py` | Numbers quoted in the text that are not in a results table: hypertension at entry and later onset, patients censored at transplant (needs the raw export), and the patient-level cross-validation summary (Table C6) → `checks/manuscript_numbers_py.log` |
| `checks/manuscript_tables_from_model.R` | LaTeX rows for the baseline-rate and hazard-ratio tables (Tables 4–5) from `results/M1dx_msm_hom.rds` → `checks/manuscript_tables_from_model.tex` |
| `checks/param_recovery_table.R` | LaTeX rows for Table C3 from `results/param_recovery_summary.csv` → `checks/param_recovery_table.log` |
| `checks/pearson_gof.R` | Pearson-type goodness-of-fit statistic for M1 (`pearson.msm` with `pval = FALSE`) → `checks/pearson_gof.csv`, `checks/pearson_M1dx.rds` |
| `checks/m1_deathexact.R` | Refits M1 treating death as observed at an exact time (`deathexact`) and compares with the main fit → `checks/m1_deathexact_compare.csv` |
| `checks/stage5_death_timing.py` | Time from Stage 5 entry to death in the panel and in the raw export → `checks/stage5_death_timing.log`, `checks/stage5_hazard_by_time_since_entry.csv` |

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
# Unpack the analytic panel (required before any of the steps below)
gunzip -k data_processed/ckd_panel_dx_nothin.csv.gz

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
