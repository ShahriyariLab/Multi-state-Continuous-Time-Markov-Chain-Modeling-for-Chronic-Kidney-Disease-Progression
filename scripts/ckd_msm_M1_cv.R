# ckd_msm_M1_cv.R
# ─────────────────────────────────────────────────────────────────────────────
# Repeated 5-fold cross-validation for Model M1 (homogeneous CTMC, CKD progression)
#
# Setup:
#   - 10 repeats × 5 folds = 50 (train, val) splits.
#   - Each repeat regenerates a fresh stratified split by initial CKD stage.
#   - All 50 (repeat, fold) tasks run in parallel via parallel::mclapply.
#   - Per task: fit M1 (with covariates) and M0 (no covariates); record
#     M1 train LL/n, M1 test LL/n, M0 test LL/n; extract 27 parameters from M1;
#     compute M1 expected prevalence on the val set.
#
# Outputs (results/cv_10x5/):
#   - M1dx_cv_metrics.csv : 50 rows + mean/sd summary rows (Figure 2 is drawn from it by plot_cv_ll.R)
#   - M1dx_cv_params.csv  : M1 parameter estimates of every split (interval columns NA where the Hessian is not
#                           positive definite), optimizer code and Hessian status, + mean/sd + full-model rows
#   - M1dx_cv_stratified_{outcome,startstate,horizon}.csv : held-out LL/pair by group
#   - M1dx_cv_patient_level.csv, M1dx_cv_patient_level_summary.csv : patient-level comparison
#   - M1dx_cv_oos_prevalence_summary.csv : mean and SD of the out-of-sample prevalences over the 50 splits
#   The forest plots (Figure C1) are drawn from M1dx_cv_params.csv by plot_cv_forest.R.
#
# Robustness:
#   - compute_prev: strict baseline alignment, LOCF, no look-ahead: the
#     "observed state near t_target" window is backward-only, [t_target-window, t_target].
#   - Final model loaded from M1dx_msm_hom.rds (fit on full dataset by ckd_msm_M1.R).

suppressPackageStartupMessages({
  library(msm)
  library(parallel)
})

# ── 0. Setup ──────────────────────────────────────────────────────────────────
cat("CKD M1 — Repeated cross-validation\n")

script_dir <- tryCatch(
  normalizePath(dirname(sub("--file=", "", commandArgs()[grep("--file=", commandArgs())]))),
  error = function(e) getwd()
)
data_dir <- file.path(dirname(script_dir), "data_processed")
out_dir  <- Sys.getenv("OUT_DIR", unset = file.path(dirname(script_dir), "results", "cv_10x5"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, "M1dx_cv.log"), split = TRUE)
# Full-data M1 (written by ckd_msm_M1.R); checked here so that a missing file stops the run before the fits
rds_path <- Sys.getenv("MSM_FINAL_RDS", unset = file.path(dirname(script_dir), "results", "M1dx_msm_hom.rds"))
if (!file.exists(rds_path)) stop(rds_path, " not found. Run ckd_msm_M1.R first.")

# Knobs ───────────────────────────────────────────────────────────────────────
N_REPEATS <- as.integer(Sys.getenv("N_REPEATS", unset = "10"))
N_FOLDS   <- as.integer(Sys.getenv("N_FOLDS", unset = "5"))
BASE_SEED <- as.integer(Sys.getenv("BASE_SEED", unset = "42"))
stopifnot(!is.na(N_REPEATS), N_REPEATS >= 1L,
          !is.na(N_FOLDS), N_FOLDS >= 2L, !is.na(BASE_SEED))
N_TASKS <- N_REPEATS * N_FOLDS
allocated_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
requested_cpus <- as.integer(Sys.getenv("MC_CORES", unset = as.character(allocated_cpus)))
stopifnot(!is.na(allocated_cpus), allocated_cpus >= 1L,
          !is.na(requested_cpus), requested_cpus >= 1L)
MC_CORES <- min(requested_cpus, N_TASKS)
if (nzchar(Sys.getenv("SLURM_JOB_ID"))) MC_CORES <- min(MC_CORES, allocated_cpus)

cat(sprintf("Repeats: %d | folds: %d | tasks: %d | parallel workers: %d | base seed: %d\n",
            N_REPEATS, N_FOLDS, N_TASKS, MC_CORES, BASE_SEED))

# ── 1. Load data ──────────────────────────────────────────────────────────────
cat("Loading data...\n")
panel_file <- Sys.getenv("PANEL_FILE", unset = file.path(data_dir, "ckd_panel_dx_nothin.csv"))
dat <- read.csv(panel_file, stringsAsFactors = FALSE)
dat$state <- as.integer(dat$state)
dat <- dat[order(dat$patient_id, dat$age), ]
cat(sprintf("  Rows: %d | Patients: %d\n", nrow(dat), length(unique(dat$patient_id))))

# ── 2. Shared model components ────────────────────────────────────────────────
V_init <- rbind(
  c(0,    0.05, 0,    0,    0,    0.005),
  c(0,    0,    0.05, 0,    0,    0.005),
  c(0,    0,    0,    0.05, 0,    0.005),
  c(0,    0,    0,    0,    0.05, 0.005),
  c(0,    0,    0,    0,    0,    0.05 ),
  c(0,    0,    0,    0,    0,    0    )
)

ref_cov   <- list(sex = 0, htn_baseline = 0)
age_times <- seq(40, 85, by = 5)

TRANS <- list(
  list(name="1->2", i=1L, j=2L), list(name="2->3", i=2L, j=3L),
  list(name="3->4", i=3L, j=4L), list(name="4->5", i=4L, j=5L),
  list(name="1->6", i=1L, j=6L), list(name="2->6", i=2L, j=6L),
  list(name="3->6", i=3L, j=6L), list(name="4->6", i=4L, j=6L),
  list(name="5->6", i=5L, j=6L)
)
COV_NAMES <- c("sex", "htn_baseline")

# ── Helper: observed and expected prevalence matrices ──────────────────────────
compute_prev <- function(msm_obj, dat_list, age_times, window = 2.5) {
  n_s     <- 6L
  obs_mat <- matrix(0, nrow = length(age_times), ncol = n_s)
  exp_mat <- matrix(0, nrow = length(age_times), ncol = n_s)

  for (k in seq_along(age_times)) {
    t_target <- age_times[k]

    for (subj in dat_list) {
      past_records <- subj[subj$age < (t_target - window), , drop = FALSE]
      if (nrow(past_records) == 0L) next

      ref <- past_records[nrow(past_records), ]
      t0  <- ref$age
      sk  <- ref$state

      obs_state <- NA
      if (any(subj$state == n_s & subj$age <= t_target)) {
        obs_state <- n_s
      } else {
        if (max(subj$age) < (t_target - window)) next

        # Backward-looking only: the most recent record at or before t_target,
        # no more than `window` years stale. Never use a record after t_target
        # (that would be look-ahead leakage into the "observed" target).
        near <- subj[subj$age <= t_target & subj$age >= (t_target - window) &
                       subj$state != n_s, , drop = FALSE]
        if (nrow(near) > 0) {
          obs_state <- near$state[which.max(near$age)]
        } else {
          obs_state <- sk
        }
      }

      obs_mat[k, obs_state] <- obs_mat[k, obs_state] + 1L

      if (sk == n_s) {
        exp_mat[k, n_s] <- exp_mat[k, n_s] + 1L
      } else {
        dt <- max(t_target - t0, 0)
        P <- tryCatch(
          pmatrix.msm(msm_obj, t = dt, covariates = list(sex=ref$sex, htn_baseline=ref$htn_baseline)),
          error = function(e) NULL
        )
        if (!is.null(P)) exp_mat[k, ] <- exp_mat[k, ] + P[sk, ]
      }
    }

    ot <- sum(obs_mat[k, ]); et <- sum(exp_mat[k, ])
    if (ot > 0) obs_mat[k, ] <- 100 * obs_mat[k, ] / ot
    if (et > 0) exp_mat[k, ] <- 100 * exp_mat[k, ] / et
  }
  rownames(obs_mat) <- rownames(exp_mat) <- as.character(age_times)
  colnames(obs_mat) <- colnames(exp_mat) <- paste0("State ", 1:n_s)
  list(obs = obs_mat, exp = exp_mat)
}

# ── Helper: per-pair held-out log-likelihood, tagged by patient/state/horizon ─
# One row per consecutive observation pair: patient_id, start_state, end_state,
# dt (years), log_p = log P(end_state | start_state, dt). Used to build
# stratified scores (same-state/progression/death, by starting state, by
# prediction-horizon quartile) and patient-level uncertainty, all without
# refitting anything -- these are the same pmatrix.msm evaluations compute_llpern
# would make, just retained individually instead of pre-averaged into one number.
compute_pair_ll <- function(msm_obj, dat_list) {
  pid_l <- s0_l <- s1_l <- dt_l <- lp_l <- vector("list", length(dat_list))

  for (i in seq_along(dat_list)) {
    subj <- dat_list[[i]]
    if (nrow(subj) < 2L) next
    cov_l   <- list(sex = subj$sex[1], htn_baseline = subj$htn_baseline[1])
    n_pairs <- nrow(subj) - 1L
    pid_v <- character(n_pairs); s0_v <- integer(n_pairs); s1_v <- integer(n_pairs)
    dt_v  <- numeric(n_pairs);   lp_v <- numeric(n_pairs)
    m <- 0L
    for (r in seq_len(n_pairs)) {
      dt <- subj$age[r + 1L] - subj$age[r]
      if (dt <= 0) next
      P <- tryCatch(
        pmatrix.msm(msm_obj, t = dt, covariates = cov_l),
        error = function(e) NULL
      )
      if (is.null(P)) next
      m <- m + 1L
      pid_v[m] <- subj$patient_id[1]
      s0_v[m]  <- subj$state[r]
      s1_v[m]  <- subj$state[r + 1L]
      dt_v[m]  <- dt
      lp_v[m]  <- log(max(P[subj$state[r], subj$state[r + 1L]], 1e-300))
    }
    if (m == 0L) next
    pid_l[[i]] <- pid_v[seq_len(m)]; s0_l[[i]] <- s0_v[seq_len(m)]
    s1_l[[i]]  <- s1_v[seq_len(m)];  dt_l[[i]] <- dt_v[seq_len(m)]
    lp_l[[i]]  <- lp_v[seq_len(m)]
  }

  data.frame(
    patient_id  = unlist(pid_l, use.names = FALSE),
    start_state = unlist(s0_l,  use.names = FALSE),
    end_state   = unlist(s1_l,  use.names = FALSE),
    dt          = unlist(dt_l,  use.names = FALSE),
    log_p       = unlist(lp_l,  use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

# ── Helper: held-out log-likelihood per observation ────────────────────────────
compute_llpern <- function(msm_obj, dat_list) {
  ll_total <- 0
  n_trans  <- 0L

  for (subj in dat_list) {
    if (nrow(subj) < 2L) next
    cov_l <- list(sex = subj$sex[1], htn_baseline = subj$htn_baseline[1])
    for (r in seq_len(nrow(subj) - 1L)) {
      dt <- subj$age[r + 1L] - subj$age[r]
      if (dt <= 0) next
      P <- tryCatch(
        pmatrix.msm(msm_obj, t = dt, covariates = cov_l),
        error = function(e) NULL
      )
      if (is.null(P)) next
      p_ij <- P[subj$state[r], subj$state[r + 1L]]
      ll_total <- ll_total + log(max(p_ij, 1e-300))
      n_trans  <- n_trans + 1L
    }
  }
  if (n_trans == 0L) return(NA_real_)
  ll_total / n_trans
}

# ── Helper: extract parameters from a fitted msm object ───────────────────────
# When the Hessian is not positive definite (foundse = FALSE), hazard.msm returns only the HR column;
# the point estimates are kept and the interval columns are NA.
extract_params <- function(msm_obj, ref_cov, TRANS, COV_NAMES) {
  V_ref   <- qmatrix.msm(msm_obj, covariates = ref_cov, ci = "none")
  if (is.list(V_ref)) V_ref <- V_ref$estimates
  hr_list <- hazard.msm(msm_obj)

  params <- c(m1_convergence = msm_obj$opt$convergence, m1_foundse = as.numeric(isTRUE(msm_obj$foundse)))
  for (tr in TRANS) {
    params[paste0("a_", tr$name)] <- V_ref[tr$i, tr$j]

    trans_key <- sprintf("State %d - State %d", tr$i, tr$j)
    for (cv in COV_NAMES) {
      if (cv %in% names(hr_list)) {
        hr_mat <- as.matrix(hr_list[[cv]])
        if (trans_key %in% rownames(hr_mat)) {
          hr_val <- hr_mat[trans_key, "HR"]
          hr_lo  <- if ("L" %in% colnames(hr_mat)) hr_mat[trans_key, "L"] else NA_real_
          hr_hi  <- if ("U" %in% colnames(hr_mat)) hr_mat[trans_key, "U"] else NA_real_
        } else {
          hr_val <- hr_lo <- hr_hi <- NA_real_
        }
      } else {
        hr_val <- hr_lo <- hr_hi <- NA_real_
      }
      params[paste0("HR_",         tr$name, "_", cv)] <- hr_val
      params[paste0("beta_",       tr$name, "_", cv)] <- log(hr_val)
      params[paste0("beta_lower_", tr$name, "_", cv)] <- log(hr_lo)
      params[paste0("beta_upper_", tr$name, "_", cv)] <- log(hr_hi)
    }
  }
  params
}

# ── 3. Generate 10 stratified 5-fold partitions ───────────────────────────────
cat(sprintf("\nGenerating %d stratified %d-fold partitions...\n", N_REPEATS, N_FOLDS))
pt_df <- dat[!duplicated(dat$patient_id), c("patient_id", "sex", "htn_baseline", "state")]
names(pt_df)[names(pt_df) == "state"] <- "init_state"

# fold_assign[[r]] is a named integer vector: patient_id -> fold (1..5)
fold_assign <- vector("list", N_REPEATS)
for (r in seq_len(N_REPEATS)) {
  set.seed(BASE_SEED + r)
  assignment <- integer(nrow(pt_df))
  for (s in unique(pt_df$init_state)) {
    idx <- which(pt_df$init_state == s)
    idx <- sample(idx)
    assignment[idx] <- ((seq_along(idx) - 1L) %% N_FOLDS) + 1L
  }
  names(assignment)  <- as.character(pt_df$patient_id)
  fold_assign[[r]]   <- assignment
}

# Quick sanity check on the first partition
cat("Repeat 1 fold × initial-stage distribution:\n")
print(table(Fold = fold_assign[[1]], InitStage = pt_df$init_state))

# ── 4. Worker: fit M1 + M0 for one (repeat, fold) pair ────────────────────────
fit_one <- function(task) {
  r <- task$repeat_idx
  k <- task$fold

  assignment <- fold_assign[[r]]
  pids       <- names(assignment)

  train_ids <- pids[assignment != k]
  val_ids   <- pids[assignment == k]

  train_dat <- dat[as.character(dat$patient_id) %in% train_ids, ]
  train_dat <- train_dat[order(train_dat$patient_id, train_dat$age), ]
  val_sub   <- dat[as.character(dat$patient_id) %in% val_ids, ]
  val_sub   <- val_sub[order(val_sub$patient_id, val_sub$age), ]

  train_dat_list <- split(train_dat, train_dat$patient_id)
  val_dat_list   <- split(val_sub,   val_sub$patient_id)

  result <- list(
    repeat_idx      = r,
    fold            = k,
    n_train         = length(train_ids),
    n_val           = length(val_ids),
    llpern_m1_train = NA_real_,
    llpern_m1       = NA_real_,
    llpern_m0       = NA_real_,
    params          = NULL,
    exp_val         = NULL,
    pairs_m1        = NULL,
    pairs_m0        = NULL,
    m1_ok           = FALSE,
    m0_ok           = FALSE,
    msg             = ""
  )

  # Try a sequence of inits, stop on first success. Failed folds usually have
  # data that makes msm's likelihood either overflow (init too large) or
  # underflow (init too small) — sweep a few scales of V_init to find a safe one.
  fit_msm <- function(use_cov) {
    cov_arg <- if (use_cov) ~ sex + htn_baseline else NULL
    ctl     <- list(fnscale = 4000, maxit = 1500, reltol = 1e-7)

    attempts <- list(
      list(label = "gen.inits=TRUE",   qmat = V_init,       gen = TRUE),
      list(label = "V_init x1",        qmat = V_init,       gen = FALSE),
      list(label = "V_init x2",        qmat = V_init * 2,   gen = FALSE),
      list(label = "V_init x0.5",      qmat = V_init * 0.5, gen = FALSE),
      list(label = "V_init x5",        qmat = V_init * 5,   gen = FALSE),
      list(label = "V_init x0.2",      qmat = V_init * 0.2, gen = FALSE)
    )

    msgs <- character(0)
    for (att in attempts) {
      res <- tryCatch(
        msm(state ~ age, subject = patient_id, data = train_dat,
            qmatrix = att$qmat, covariates = cov_arg, gen.inits = att$gen,
            control = ctl),
        error = function(e) e
      )
      if (!inherits(res, "error")) {
        msg <- if (length(msgs) > 0L)
          sprintf("OK on '%s' after: %s", att$label, paste(msgs, collapse = " | "))
        else ""
        return(list(fit = res, msg = msg))
      }
      msgs <- c(msgs, sprintf("%s: %s", att$label, conditionMessage(res)))
    }
    list(fit = NULL, msg = paste(msgs, collapse = " | "))
  }

  m1_attempt <- fit_msm(use_cov = TRUE)
  msm_m1 <- m1_attempt$fit
  if (nchar(m1_attempt$msg) > 0L) result$msg <- paste0("M1: ", m1_attempt$msg)

  if (!is.null(msm_m1)) {
    result$m1_ok           <- TRUE
    result$llpern_m1_train <- compute_llpern(msm_m1, train_dat_list)
    pairs_m1               <- compute_pair_ll(msm_m1, val_dat_list)
    pairs_m1$repeat_idx    <- r
    pairs_m1$fold          <- k
    result$pairs_m1        <- pairs_m1
    result$llpern_m1       <- if (nrow(pairs_m1) > 0L) mean(pairs_m1$log_p) else NA_real_
    result$exp_val         <- compute_prev(msm_m1, val_dat_list, age_times)$exp
    result$m1_convergence  <- msm_m1$opt$convergence
    result$m1_foundse      <- isTRUE(msm_m1$foundse)
    p_or_err <- tryCatch(extract_params(msm_m1, ref_cov, TRANS, COV_NAMES),
                         error = function(e) conditionMessage(e))
    if (is.character(p_or_err)) {
      result$msg <- paste0(result$msg, if (nchar(result$msg) > 0L) " || " else "",
                           "M1 parameter extraction failed: ", p_or_err)
    } else result$params <- p_or_err
  }

  m0_attempt <- fit_msm(use_cov = FALSE)
  msm_m0 <- m0_attempt$fit
  if (nchar(m0_attempt$msg) > 0L)
    result$msg <- paste0(result$msg, if (nchar(result$msg) > 0L) " || " else "", "M0: ", m0_attempt$msg)

  if (!is.null(msm_m0)) {
    result$m0_ok        <- TRUE
    result$m0_convergence <- msm_m0$opt$convergence
    pairs_m0            <- compute_pair_ll(msm_m0, val_dat_list)
    pairs_m0$repeat_idx <- r
    pairs_m0$fold       <- k
    result$pairs_m0     <- pairs_m0
    result$llpern_m0    <- if (nrow(pairs_m0) > 0L) mean(pairs_m0$log_p) else NA_real_
  }

  result
}

# ── 5. Build task list and run in parallel ────────────────────────────────────
tasks <- vector("list", N_TASKS)
ix <- 1L
for (r in seq_len(N_REPEATS)) {
  for (k in seq_len(N_FOLDS)) {
    tasks[[ix]] <- list(repeat_idx = r, fold = k)
    ix <- ix + 1L
  }
}

cat(sprintf("\nRunning %d tasks across %d workers...\n", N_TASKS, MC_CORES))
t_start <- Sys.time()
RNGkind("L'Ecuyer-CMRG")
set.seed(BASE_SEED)

results <- mclapply(tasks, fit_one, mc.cores = MC_CORES, mc.preschedule = FALSE)

t_end <- Sys.time()
cat(sprintf("Parallel fitting done in %.1f s (wall clock).\n",
            as.numeric(difftime(t_end, t_start, units = "secs"))))

# A worker that crashed (e.g. killed for memory) returns an error object or NULL instead of a result list
bad <- !vapply(results, function(x) is.list(x) && !is.null(x$repeat_idx), logical(1))
if (any(bad)) stop("Worker failure in task(s) ", paste(which(bad), collapse = ", "), ": ",
                   paste(vapply(results[bad], function(x) paste(as.character(x), collapse = " "), ""), collapse = " | "))

# Brief summary of any failures
n_m1_ok <- sum(sapply(results, function(x) isTRUE(x$m1_ok)))
n_m0_ok <- sum(sapply(results, function(x) isTRUE(x$m0_ok)))
cat(sprintf("M1 returned fits: %d / %d   |   M0 returned fits: %d / %d\n",
            n_m1_ok, N_TASKS, n_m0_ok, N_TASKS))
# A returned fit is not necessarily converged: report the optimizer return code (0 = converged)
# and whether the Hessian is positive definite (standard errors available)
m1_conv <- vapply(results, function(x) if (is.null(x$m1_convergence)) NA_real_ else x$m1_convergence, 0)
m0_conv <- vapply(results, function(x) if (is.null(x$m0_convergence)) NA_real_ else x$m0_convergence, 0)
m1_pd   <- vapply(results, function(x) isTRUE(x$m1_foundse), TRUE)
cat(sprintf("Optimizer return code 0: M1 %d / %d, M0 %d / %d | M1 positive-definite Hessian: %d / %d\n",
            sum(m1_conv == 0, na.rm = TRUE), N_TASKS, sum(m0_conv == 0, na.rm = TRUE), N_TASKS, sum(m1_pd), N_TASKS))
if (any(!m1_pd)) cat("  M1 splits without a positive-definite Hessian (point estimates kept, no standard errors):",
                     paste(vapply(results[!m1_pd], function(x) sprintf("(%d,%d)", x$repeat_idx, x$fold), ""), collapse = " "), "\n")
for (res in results) {
  if (nchar(res$msg) > 0L)
    cat(sprintf("  (repeat=%d, fold=%d) %s\n", res$repeat_idx, res$fold, res$msg))
}

# ── 6. Aggregate metrics and parameters ───────────────────────────────────────
cv_metrics_df <- do.call(rbind, lapply(results, function(x) {
  data.frame(
    repeat_idx      = x$repeat_idx,
    fold            = x$fold,
    llpern_m1_train = x$llpern_m1_train,
    llpern_m1       = x$llpern_m1,
    llpern_m0       = x$llpern_m0,
    stringsAsFactors = FALSE
  )
}))
cv_metrics_df <- cv_metrics_df[order(cv_metrics_df$repeat_idx, cv_metrics_df$fold), ]
rownames(cv_metrics_df) <- NULL

cat("\nPer-task metrics (first 10 rows):\n")
print(head(cv_metrics_df, 10))

# ── Split-level comparison (descriptive; the splits are not independent) ─────
m1_vals <- cv_metrics_df$llpern_m1
m0_vals <- cv_metrics_df$llpern_m0
paired_ok <- is.finite(m1_vals) & is.finite(m0_vals)
cat(sprintf("\nM1 > M0 in %d / %d splits\n", sum(m1_vals[paired_ok] > m0_vals[paired_ok]), sum(paired_ok)))

# ── Stratified prediction scores: same-state / progression /
#    death, by starting state, by prediction-horizon quartile -- all computed
#    from the per-pair records collected during CV, no refitting needed ──────
all_pairs_m1 <- do.call(rbind, lapply(results, function(x) x$pairs_m1))
all_pairs_m0 <- do.call(rbind, lapply(results, function(x) x$pairs_m0))

outcome_type <- function(s0, s1) ifelse(s1 == 6L, "death", ifelse(s1 == s0, "same-state", "progression"))
all_pairs_m1$outcome <- outcome_type(all_pairs_m1$start_state, all_pairs_m1$end_state)
all_pairs_m0$outcome <- outcome_type(all_pairs_m0$start_state, all_pairs_m0$end_state)

# Prediction-horizon quartiles of dt, shared cutpoints for M1 and M0 (dt itself
# does not depend on which model is being scored).
dt_breaks <- unique(quantile(all_pairs_m1$dt, probs = seq(0, 1, 0.25), na.rm = TRUE))
all_pairs_m1$horizon_q <- cut(all_pairs_m1$dt, breaks = dt_breaks, include.lowest = TRUE)
all_pairs_m0$horizon_q <- cut(all_pairs_m0$dt, breaks = dt_breaks, include.lowest = TRUE)

summarize_by <- function(df_m1, df_m0, by_col) {
  agg <- function(df) {
    s <- split(df$log_p, df[[by_col]])
    data.frame(group = names(s), n = sapply(s, length), ll_per_obs = sapply(s, mean),
               stringsAsFactors = FALSE)
  }
  merge(agg(df_m1), agg(df_m0), by = "group", suffixes = c("_m1", "_m0"))
}

strat_outcome <- summarize_by(all_pairs_m1, all_pairs_m0, "outcome")
strat_start   <- summarize_by(all_pairs_m1, all_pairs_m0, "start_state")
strat_horizon <- summarize_by(all_pairs_m1, all_pairs_m0, "horizon_q")
strat_outcome$ll_diff <- strat_outcome$ll_per_obs_m1 - strat_outcome$ll_per_obs_m0
strat_start$ll_diff   <- strat_start$ll_per_obs_m1   - strat_start$ll_per_obs_m0
strat_horizon$ll_diff <- strat_horizon$ll_per_obs_m1 - strat_horizon$ll_per_obs_m0

cat("\n=== Stratified held-out LL/observation: by outcome type ===\n")
print(strat_outcome)
cat("\n=== Stratified held-out LL/observation: by starting state ===\n")
print(strat_start)
cat("\n=== Stratified held-out LL/observation: by prediction-horizon quartile ===\n")
print(strat_horizon)

write.csv(strat_outcome, file.path(out_dir, "M1dx_cv_stratified_outcome.csv"), row.names = FALSE)
write.csv(strat_start,   file.path(out_dir, "M1dx_cv_stratified_startstate.csv"), row.names = FALSE)
write.csv(strat_horizon, file.path(out_dir, "M1dx_cv_stratified_horizon.csv"), row.names = FALSE)
cat("Saved: M1dx_cv_stratified_{outcome,startstate,horizon}.csv\n")

# ── Patient-level comparison: collapse each patient's held-out pairs (across
#    the repeats) to one difference, because the 50 splits are not independent ─
pt_ll_m1 <- aggregate(log_p ~ patient_id, all_pairs_m1, mean)
pt_ll_m0 <- aggregate(log_p ~ patient_id, all_pairs_m0, mean)
names(pt_ll_m1)[2] <- "ll_m1"; names(pt_ll_m0)[2] <- "ll_m0"
pt_ll <- merge(pt_ll_m1, pt_ll_m0, by = "patient_id")
pt_ll$diff <- pt_ll$ll_m1 - pt_ll$ll_m0
n_pt <- nrow(pt_ll)

set.seed(BASE_SEED)
B <- 2000L
boot_means <- replicate(B, mean(pt_ll$diff[sample.int(n_pt, n_pt, replace = TRUE)]))
boot_ci <- quantile(boot_means, c(0.025, 0.975))

cat(sprintf("\n=== Patient-level comparison (n = %d patients) ===\n", n_pt))
cat(sprintf("  Mean per-patient (M1-M0) LL/observation advantage: %.5f\n", mean(pt_ll$diff)))
cat(sprintf("  Patients with M1 > M0 on average: %d / %d (%.1f%%)\n",
            sum(pt_ll$diff > 0), n_pt, 100 * mean(pt_ll$diff > 0)))
cat(sprintf("  Patient-level bootstrap (%d resamples) 95%% CI for mean advantage: [%.5f, %.5f]\n",
            B, boot_ci[1], boot_ci[2]))

write.csv(pt_ll, file.path(out_dir, "M1dx_cv_patient_level.csv"), row.names = FALSE)
patient_level_summary <- data.frame(
  n_patients        = n_pt,
  mean_diff         = mean(pt_ll$diff),
  pct_m1_better     = 100 * mean(pt_ll$diff > 0),
  boot_ci_lo        = unname(boot_ci[1]),
  boot_ci_hi        = unname(boot_ci[2])
)
write.csv(patient_level_summary, file.path(out_dir, "M1dx_cv_patient_level_summary.csv"), row.names = FALSE)
cat("Saved: M1dx_cv_patient_level.csv, M1dx_cv_patient_level_summary.csv\n")

cv_params_list <- lapply(results, function(x) {
  if (is.null(x$params)) return(NULL)
  c(repeat_idx = x$repeat_idx, fold = x$fold, x$params)
})
cv_params_list <- Filter(Negate(is.null), cv_params_list)
cv_params_df <- if (length(cv_params_list) > 0L) {
  do.call(rbind, lapply(cv_params_list,
                        function(x) as.data.frame(t(x), check.names = FALSE,
                                                  stringsAsFactors = FALSE)))
} else NULL
if (!is.null(cv_params_df)) {
  cv_params_df <- cv_params_df[order(cv_params_df$repeat_idx, cv_params_df$fold), ]
  rownames(cv_params_df) <- NULL
}

# Expected-prevalence array: (n_age_times × 6 × n_valid)
exp_val_list <- lapply(results, function(x) x$exp_val)
exp_val_list <- Filter(Negate(is.null), exp_val_list)

# ── 7. Load final model (fit on full dataset by ckd_msm_M1.R) ─────────────────
cat(sprintf("\nLoading final model from %s\n", rds_path))
msm_final <- readRDS(rds_path)

final_params <- extract_params(msm_final, ref_cov, TRANS, COV_NAMES)

# ── 8. Save CSV outputs ───────────────────────────────────────────────────────
metric_num_cols <- setdiff(names(cv_metrics_df), c("repeat_idx", "fold"))
mean_m <- sapply(metric_num_cols, function(c) round(mean(cv_metrics_df[[c]], na.rm = TRUE), 6))
sd_m   <- sapply(metric_num_cols, function(c) round(sd  (cv_metrics_df[[c]], na.rm = TRUE), 6))

metrics_out <- cv_metrics_df
metrics_out$repeat_idx <- as.character(metrics_out$repeat_idx)
metrics_out$fold       <- as.character(metrics_out$fold)
mean_row <- as.data.frame(c(list(repeat_idx = "mean", fold = ""), as.list(mean_m)), stringsAsFactors = FALSE)
sd_row   <- as.data.frame(c(list(repeat_idx = "sd",   fold = ""), as.list(sd_m)),   stringsAsFactors = FALSE)
metrics_out <- rbind(metrics_out, mean_row, sd_row)
write.csv(metrics_out, file.path(out_dir, "M1dx_cv_metrics.csv"), row.names = FALSE)
cat(sprintf("Saved: %s  (%d rows + mean/sd)\n",
            file.path(out_dir, "M1dx_cv_metrics.csv"), nrow(cv_metrics_df)))

if (!is.null(cv_params_df)) {
  param_num_cols <- setdiff(names(cv_params_df), c("repeat_idx", "fold"))
  mean_p <- sapply(param_num_cols, function(p) round(mean(cv_params_df[[p]], na.rm = TRUE), 6))
  sd_p   <- sapply(param_num_cols, function(p) round(sd  (cv_params_df[[p]], na.rm = TRUE), 6))
  full_p <- round(final_params, 6)

  params_out <- cv_params_df
  params_out$repeat_idx <- as.character(params_out$repeat_idx)
  params_out$fold       <- as.character(params_out$fold)

  make_summary_row <- function(label, vec) {
    row <- c(list(repeat_idx = label, fold = ""), as.list(vec))
    as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
  }
  mean_pr <- make_summary_row("mean",       mean_p)
  sd_pr   <- make_summary_row("sd",         sd_p)
  full_pr <- make_summary_row("full_model", full_p)

  # Align column order/names explicitly to avoid rbind name-mismatch errors
  mean_pr <- mean_pr[, names(params_out), drop = FALSE]
  sd_pr   <- sd_pr  [, names(params_out), drop = FALSE]
  full_pr <- full_pr[, names(params_out), drop = FALSE]
  params_out <- rbind(params_out, mean_pr, sd_pr, full_pr)

  write.csv(params_out, file.path(out_dir, "M1dx_cv_params.csv"), row.names = FALSE)
  cat(sprintf("Saved: %s  (%d rows + mean/sd + full)\n",
              file.path(out_dir, "M1dx_cv_params.csv"), nrow(cv_params_df)))
}

# ── Out-of-sample prevalence: mean and SD over the 50 held-out fits (reported in the text) ──
{
  n_valid <- length(exp_val_list)
  if (n_valid > 0) {
    fold_arr <- array(unlist(exp_val_list), dim = c(length(age_times), 6L, n_valid))
    cv_mean  <- apply(fold_arr, c(1, 2), mean, na.rm = TRUE)
    cv_sd    <- apply(fold_arr, c(1, 2), sd,   na.rm = TRUE)
    write.csv(data.frame(age = age_times,
                         setNames(as.data.frame(round(cv_mean, 4)), paste0("mean_State", 1:6)),
                         setNames(as.data.frame(round(cv_sd, 4)),   paste0("sd_State", 1:6))),
              file.path(out_dir, "M1dx_cv_oos_prevalence_summary.csv"), row.names = FALSE)
    cat("Saved: M1dx_cv_oos_prevalence_summary.csv\n")
  }
}

cat("===== Done =====\n")
sink()
