# sim_parameter_recovery.R
# Parameter recovery for M1: simulate from the fitted M1 on the real cohort's covariates and
# observation times, and refit each simulated panel with the same msm call as the main analysis.
#   - reads data_processed/ckd_panel_dx_nothin.csv; truth from results/M1dx_msm_hom.rds (unrounded);
#   - default is the full analytic cohort (SIM_N_PATIENTS=0) and 500 replicates;
#   - independent L'Ecuyer-CMRG random-number streams, one per replicate (Morris et al. 2019);
#   - P(dt | z) precomputed once per covariate profile and interval length: intervals in the panel
#     are whole days (age = days / 365.25), so this is exact, and states are simulated for all
#     patients at once, one visit index at a time;
#   - each replicate is written to results/param_recovery_reps/ when it finishes; a rerun skips
#     replicates already on disk, so an interrupted run resumes;
#   - a fit whose Hessian is not positive definite (foundse = FALSE) is kept with NA intervals;
#   - summary adds empirical SE, mean model SE (on the log a / beta scale of the Wald intervals),
#     and Monte Carlo SEs of bias and coverage.
# Environment: SIM_N_PATIENTS (0 = all), SIM_N_REPS, SIM_CORES,
#   SIM_MODE = both (default: run, then aggregate) | run | aggregate,
#   SIM_REP_FROM / SIM_REP_TO = replicates run by this process (default 1..SIM_N_REPS).
# On a Slurm cluster: scripts/submit_param_recovery.sh (array of runs), then
#   scripts/submit_param_recovery_aggregate.sh.
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(msm)
  library(expm)
  library(parallel)
})

script_dir <- tryCatch(
  normalizePath(dirname(sub("--file=", "", commandArgs()[grep("--file=", commandArgs())]))),
  error = function(e) getwd()
)
data_dir <- file.path(dirname(script_dir), "data_processed")
out_dir  <- file.path(dirname(script_dir), "results")
rep_dir  <- file.path(out_dir, "param_recovery_reps")
dir.create(rep_dir, showWarnings = FALSE, recursive = TRUE)

N_PATIENTS <- as.integer(Sys.getenv("SIM_N_PATIENTS", "0"))
N_REPS     <- as.integer(Sys.getenv("SIM_N_REPS", "500"))
N_CORES    <- as.integer(Sys.getenv("SIM_CORES", "6"))
SIM_MODE   <- Sys.getenv("SIM_MODE", "both")
REP_FROM   <- as.integer(Sys.getenv("SIM_REP_FROM", "1"))
REP_TO     <- min(as.integer(Sys.getenv("SIM_REP_TO", as.character(N_REPS))), N_REPS)
SEED_BASE  <- 20260829L
stopifnot(SIM_MODE %in% c("both", "run", "aggregate"))

# Array tasks (SIM_MODE=run) each write their own log; the aggregate step writes param_recovery.log
log_path <- if (SIM_MODE == "run") {
  dir.create(file.path(out_dir, "param_recovery_logs"), showWarnings = FALSE)
  file.path(out_dir, "param_recovery_logs", sprintf("run_%03d_%03d.log", REP_FROM, REP_TO))
} else file.path(out_dir, "param_recovery.log")
log_con <- file(log_path, open = "a")
sink(log_con, split = TRUE)

cat(sprintf("\n==== %s | mode=%s, replicates %d-%d of %d, N_PATIENTS=%s, cores=%d ====\n",
            format(Sys.time()), SIM_MODE, REP_FROM, REP_TO, N_REPS,
            if (N_PATIENTS > 0) N_PATIENTS else "all", N_CORES))
cat(sprintf("%s; msm %s; expm %s; host %s\n", R.version.string, packageVersion("msm"),
            packageVersion("expm"), Sys.info()[["nodename"]]))

# ── 1. Ground truth: the fitted M1dx estimates ───────────────────────────────
allowed <- list(
  c(1,2), c(1,6), c(2,3), c(2,6), c(3,4), c(3,6), c(4,5), c(4,6), c(5,6)
)
trans_lbl <- sapply(allowed, function(x) sprintf("%d->%d", x[1], x[2]))

m1 <- readRDS(file.path(out_dir, "M1dx_msm_hom.rds"))
Q0 <- qmatrix.msm(m1, covariates = list(sex = 0, htn_baseline = 0), ci = "none")
Q0 <- if (is.list(Q0)) Q0$estimates else Q0
true_a <- setNames(sapply(allowed, function(x) Q0[x[1], x[2]]), trans_lbl)
hr_true <- hazard.msm(m1)
lbl_of  <- function(rn) sub("^State ([0-9]+) - State ([0-9]+)$", "\\1->\\2", rn)
true_beta_sex <- setNames(log(hr_true$sex[, "HR"]),          lbl_of(rownames(hr_true$sex)))[trans_lbl]
true_beta_htn <- setNames(log(hr_true$htn_baseline[, "HR"]), lbl_of(rownames(hr_true$htn_baseline)))[trans_lbl]
stopifnot(!anyNA(true_a), !anyNA(true_beta_sex), !anyNA(true_beta_htn))
rm(m1)
cat("Truth (reference-group rates and log-HRs, from M1dx_msm_hom.rds):\n")
print(data.frame(transition = trans_lbl, a = signif(true_a, 6),
                 beta_sex = round(true_beta_sex, 4), beta_htn = round(true_beta_htn, 4)),
      row.names = FALSE)

true_lookup <- rbind(
  data.frame(transition = trans_lbl, param = "a_ij", truth = as.numeric(true_a)),
  data.frame(transition = trans_lbl, param = "beta_sex", truth = as.numeric(true_beta_sex)),
  data.frame(transition = trans_lbl, param = "beta_htn_baseline", truth = as.numeric(true_beta_htn))
)

build_Q <- function(sex, htn) {
  Q <- matrix(0, 6, 6)
  for (k in seq_along(allowed)) {
    i <- allowed[[k]][1]; j <- allowed[[k]][2]
    Q[i, j] <- true_a[k] * exp(true_beta_sex[k] * sex + true_beta_htn[k] * htn)
  }
  diag(Q) <- -rowSums(Q)
  Q
}

rep_file <- function(r, what) file.path(rep_dir, sprintf("%s_%03d.csv", what, r))

if (SIM_MODE != "aggregate") {
# ── 2. Real cohort schedules + covariates (fixed design across replicates) ────
dat_real <- read.csv(file.path(data_dir, "ckd_panel_dx_nothin.csv"), stringsAsFactors = FALSE)
dat_real$state <- as.integer(dat_real$state)
dat_real <- dat_real[order(dat_real$patient_id, dat_real$age), ]
all_ids <- unique(dat_real$patient_id)
if (N_PATIENTS > 0 && N_PATIENTS < length(all_ids)) {
  set.seed(SEED_BASE)
  dat_real <- dat_real[dat_real$patient_id %in% sample(all_ids, N_PATIENTS), ]
}
design <- dat_real[, c("patient_id", "age", "sex", "htn_baseline", "state")]
rm(dat_real); invisible(gc())

n_des   <- nrow(design)
first   <- c(TRUE, design$patient_id[-1] != design$patient_id[-n_des])
pid_int <- cumsum(first)
visit_k <- ave(seq_len(n_des), pid_int, FUN = seq_along)
prof    <- 1L + design$sex + 2L * design$htn_baseline           # 1..4
days    <- c(0, round(diff(design$age) * 365.25)); days[first] <- 0
stopifnot(all(days >= 0))
cat(sprintf("Design: %d of %d patients, %d observation times (real ages/covariates; only the first observed state is reused)\n",
            sum(first), length(all_ids), n_des))
cat(sprintf("  male %.1f%%, htn_baseline %.1f%%; first state: %s\n",
            100 * mean(design$sex[first]), 100 * mean(design$htn_baseline[first]),
            paste(names(table(design$state[first])), table(design$state[first]), sep = ":", collapse = " ")))

# Cumulative transition probabilities cumA[profile, day-index, from, to] (exact: intervals are whole days)
day_vals <- sort(unique(days))
day_idx  <- match(days, day_vals)
cumA <- array(0, dim = c(4, length(day_vals), 6, 6))
for (p in 1:4) {
  Q <- build_Q(sex = (p - 1) %% 2, htn = (p - 1) %/% 2)
  for (di in seq_along(day_vals)) {
    P <- if (day_vals[di] == 0) diag(6) else expm::expm(Q * day_vals[di] / 365.25)
    P[P < 0] <- 0
    cumA[p, di, , ] <- t(apply(P / rowSums(P), 1, cumsum))
  }
}
cat(sprintf("  %d distinct interval lengths (days); max visits per patient %d\n", length(day_vals), max(visit_k)))
rows_at <- split(seq_len(n_des), visit_k)   # rows at visit index k, k = 1..max

# ── 3. Simulate one replicate's TRUE panel given the design ───────────────────
simulate_panel <- function() {
  s <- integer(n_des)
  s[rows_at[[1]]] <- design$state[rows_at[[1]]]   # condition on the real first-observed state
  for (k in seq_along(rows_at)[-1]) {
    r <- rows_at[[k]]; prev <- s[r - 1L]
    u <- runif(length(r))
    jump <- integer(length(r))
    for (j in 1:5) jump <- jump + (u > cumA[cbind(prof[r], day_idx[r], prev, j)])
    s[r] <- 1L + jump
  }
  # Truncate at the first absorption into state 6 (single death row, as in the real panel)
  dead_before <- ave(as.integer(s == 6L), pid_int, FUN = function(x) c(0L, head(cumsum(x), -1L)))
  keep <- dead_before == 0L
  panel <- data.frame(patient_id = design$patient_id[keep], age = design$age[keep], state = s[keep],
                      sex = design$sex[keep], htn_baseline = design$htn_baseline[keep])
  counts <- table(panel$patient_id)
  panel[panel$patient_id %in% names(counts[counts >= 2]), ]
}

count_transitions <- function(p) {
  same <- c(p$patient_id[-1] == p$patient_id[-nrow(p)], FALSE)
  from <- p$state[same]; to <- p$state[which(same) + 1L]
  ref  <- (p$sex[same] == 0 & p$htn_baseline[same] == 0)
  do.call(rbind, lapply(allowed, function(x) data.frame(
    transition = sprintf("%d->%d", x[1], x[2]),
    n_all = sum(from == x[1] & to == x[2]),
    n_ref = sum(from == x[1] & to == x[2] & ref))))
}

# ── 4. Fit M1 (identical call to ckd_msm_M1.R) to a simulated panel ───────────
V_init <- rbind(
  c(0,    0.05, 0,    0,    0,    0.005),
  c(0,    0,    0.05, 0,    0,    0.005),
  c(0,    0,    0,    0.05, 0,    0.005),
  c(0,    0,    0,    0,    0.05, 0.005),
  c(0,    0,    0,    0,    0,    0.05 ),
  c(0,    0,    0,    0,    0,    0    )
)

fit_one <- function(sim_dat) {
  msm(
    state ~ age, subject = patient_id, data = sim_dat, qmatrix = V_init,
    covariates = ~ sex + htn_baseline, gen.inits = TRUE,
    control = list(fnscale = 4000, maxit = 3000, reltol = 1e-8)
  )
}

extract_estimates <- function(fit) {
  has_se <- isTRUE(fit$foundse)
  V_ref <- qmatrix.msm(fit, covariates = list(sex = 0, htn_baseline = 0), ci = if (has_se) "delta" else "none")
  V_est <- if (is.list(V_ref)) V_ref$estimates else V_ref
  a_rows <- do.call(rbind, lapply(seq_along(allowed), function(k) {
    i <- allowed[[k]][1]; j <- allowed[[k]][2]
    data.frame(transition = trans_lbl[k], param = "a_ij", est = V_est[i, j],
               lo = if (has_se) V_ref$L[i, j] else NA_real_,
               hi = if (has_se) V_ref$U[i, j] else NA_real_)
  }))
  hr <- hazard.msm(fit)
  beta_rows <- do.call(rbind, lapply(names(hr), function(cv) {
    hm <- as.matrix(hr[[cv]])
    data.frame(transition = lbl_of(rownames(hm)), param = paste0("beta_", cv),
               est = log(hm[, "HR"]),
               lo = if (has_se) log(hm[, "L"]) else NA_real_,
               hi = if (has_se) log(hm[, "U"]) else NA_real_)
  }))
  out <- rbind(a_rows, beta_rows)
  out$foundse <- has_se
  out
}

# ── 5. Replicate loop: one RNG stream per replicate, results written as they finish ─
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED_BASE)
streams <- vector("list", N_REPS); streams[[1]] <- .Random.seed
if (N_REPS > 1) for (r in 2:N_REPS) streams[[r]] <- nextRNGStream(streams[[r - 1]])

rng <- if (REP_FROM <= REP_TO) REP_FROM:REP_TO else integer(0)
todo <- Filter(function(r) !file.exists(rep_file(r, "est")) && !file.exists(rep_file(r, "fail")), rng)
cat(sprintf("Replicates %d-%d: %d already on disk; %d to run.\n", REP_FROM, REP_TO, length(rng) - length(todo), length(todo)))

run_rep <- function(r) {
  assign(".Random.seed", streams[[r]], envir = .GlobalEnv)
  t0 <- Sys.time()
  sim_dat <- simulate_panel()
  tc <- count_transitions(sim_dat); tc$replicate <- r
  write.csv(tc, rep_file(r, "counts"), row.names = FALSE)
  t_sim <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit <- tryCatch(fit_one(sim_dat), error = function(e) conditionMessage(e))
  est <- if (is.character(fit)) fit else tryCatch(extract_estimates(fit), error = function(e) conditionMessage(e))
  t_all <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  if (is.character(est)) {
    write.csv(data.frame(replicate = r, error = est), rep_file(r, "fail"), row.names = FALSE)
    return(sprintf("Replicate %3d: FAILED (%s) after %.1f min", r, est, t_all))
  }
  est$replicate <- r; est$convergence <- fit$opt$convergence
  est$rows <- nrow(sim_dat); est$minutes <- t_all
  write.csv(est, rep_file(r, "est"), row.names = FALSE)
  sprintf("Replicate %3d: rows=%d | sim %.1f min, total %.1f min | convergence=%d foundse=%s | %s",
          r, nrow(sim_dat), t_sim, t_all, fit$opt$convergence, isTRUE(fit$foundse), format(Sys.time(), "%H:%M"))
}

if (length(todo) > 0) {
  msgs <- mclapply(todo, function(r) {
    m <- tryCatch(run_rep(r), error = function(e) sprintf("Replicate %3d: worker error %s", r, conditionMessage(e)))
    cat(m, "\n", file = sub("\\.log$", "_progress.txt", log_path), append = TRUE)
    m
  }, mc.cores = N_CORES, mc.preschedule = FALSE, mc.set.seed = FALSE)
  cat(paste(unlist(msgs), collapse = "\n"), "\n")
}
}  # end SIM_MODE != "aggregate"

if (SIM_MODE == "run") {
  cat(sprintf("Run finished %s (aggregation skipped in run mode)\n", format(Sys.time())))
  sink(); close(log_con); quit(save = "no")
}

# ── 6. Aggregate ──────────────────────────────────────────────────────────────
read_all <- function(what) {
  f <- rep_file(seq_len(N_REPS), what); f <- f[file.exists(f)]
  if (length(f)) do.call(rbind, lapply(f, read.csv, stringsAsFactors = FALSE)) else NULL
}
all_est <- read_all("est"); all_tc <- read_all("counts"); all_fail <- read_all("fail")
write.csv(all_est, file.path(out_dir, "param_recovery_replicates.csv"), row.names = FALSE)
write.csv(all_tc,  file.path(out_dir, "param_recovery_transition_counts.csv"), row.names = FALSE)

cat(sprintf("Replicates on disk: %d with estimates, %d failed, %d missing (of %d)\n",
            length(unique(all_est$replicate)), if (is.null(all_fail)) 0L else nrow(all_fail),
            N_REPS - length(unique(c(all_est$replicate, all_fail$replicate))), N_REPS))
n_ret <- length(unique(all_est$replicate))
ok_reps <- unique(all_est$replicate[all_est$convergence == 0])
n_ok <- length(ok_reps)
cat(sprintf("\n%d/%d replicates returned a fit (%d failed); %d with optimizer convergence code 0, of which %d have a positive-definite Hessian.\n",
            n_ret, N_REPS, if (is.null(all_fail)) 0L else nrow(all_fail), n_ok,
            length(unique(all_est$replicate[all_est$convergence == 0 & all_est$foundse]))))
if (!is.null(all_est)) cat(sprintf("Minutes per replicate (wall, per worker): median %.1f, range %.1f-%.1f\n",
                                   median(unique(all_est[, c("replicate", "minutes")])$minutes),
                                   min(all_est$minutes), max(all_est$minutes)))

cat("\n--- Simulated transition counts per replicate, all patients / reference group (female, no HTN) ---\n")
tc_sum <- do.call(rbind, lapply(split(all_tc, all_tc$transition), function(d) data.frame(
  transition = d$transition[1],
  all_mean = mean(d$n_all), all_min = min(d$n_all), all_max = max(d$n_all),
  ref_mean = mean(d$n_ref), ref_min = min(d$n_ref), ref_max = max(d$n_ref),
  ref_zero_reps = sum(d$n_ref == 0))))
print(tc_sum, row.names = FALSE)

if (n_ok >= 2) {
  e <- merge(all_est[all_est$replicate %in% ok_reps, ], true_lookup, by = c("transition", "param"))
  stopifnot(nrow(e) == n_ok * 3L * length(trans_lbl))
  is_a <- e$param == "a_ij"
  e$w    <- ifelse(is_a, log(pmax(e$est, 1e-300)), e$est)                 # estimation scale
  e$w_se <- ifelse(is_a, (log(pmax(e$hi, 1e-300)) - log(pmax(e$lo, 1e-300))), e$hi - e$lo) / (2 * qnorm(0.975))
  e$covered <- ifelse(e$foundse, e$truth >= e$lo & e$truth <= e$hi, NA)
  summary_tbl <- do.call(rbind, lapply(split(e, list(e$param, e$transition), drop = TRUE), function(d) {
    n <- nrow(d); cov <- mean(d$covered, na.rm = TRUE); n_ci <- sum(!is.na(d$covered))
    data.frame(
      transition = d$transition[1], param = d$param[1], truth = d$truth[1], n = n,
      mean_est = mean(d$est), median_est = median(d$est), sd_est = sd(d$est),
      min_est = min(d$est), max_est = max(d$est),
      bias = mean(d$est) - d$truth[1], mcse_bias = sd(d$est) / sqrt(n),
      emp_se_w = sd(d$w), model_se_w = mean(d$w_se, na.rm = TRUE),
      n_ci = n_ci, covered = cov, mcse_cov = sqrt(cov * (1 - cov) / n_ci))
  }))
  summary_tbl$rel_bias_pct <- 100 * summary_tbl$bias / summary_tbl$truth
  summary_tbl$bias_over_sd <- summary_tbl$bias / summary_tbl$sd_est
  summary_tbl$se_ratio     <- summary_tbl$model_se_w / summary_tbl$emp_se_w
  summary_tbl <- summary_tbl[order(match(summary_tbl$param, c("a_ij", "beta_sex", "beta_htn_baseline")),
                                   summary_tbl$transition), ]
  cat("\n--- Parameter recovery summary ---\n")
  print(summary_tbl[, c("transition", "param", "truth", "mean_est", "bias", "mcse_bias", "rel_bias_pct",
                        "bias_over_sd", "se_ratio", "covered", "mcse_cov")], row.names = FALSE, digits = 4)
  cat(sprintf("\nCoverage: mean %.4f, range %.4f-%.4f | SE ratio: median %.3f, range %.3f-%.3f | |bias|/SD max %.3f | |bias|>2 MCSE: %d of %d\n",
              mean(summary_tbl$covered), min(summary_tbl$covered), max(summary_tbl$covered),
              median(summary_tbl$se_ratio), min(summary_tbl$se_ratio), max(summary_tbl$se_ratio),
              max(abs(summary_tbl$bias_over_sd)), sum(abs(summary_tbl$bias) > 2 * summary_tbl$mcse_bias),
              nrow(summary_tbl)))
  write.csv(summary_tbl, file.path(out_dir, "param_recovery_summary.csv"), row.names = FALSE)
  cat(sprintf("Saved: %s\n", file.path(out_dir, "param_recovery_summary.csv")))
} else {
  cat("Fewer than 2 converged replicates; skipping aggregation.\n")
}
cat(sprintf("Finished %s\n", format(Sys.time())))
sink(); close(log_con)
