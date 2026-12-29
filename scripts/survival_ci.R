# Simulation intervals for the survival quantities (Appendix C.10; Figure 5, Table C11).
# B parameter vectors are drawn from the asymptotic normal distribution of the estimates, each quantity
# is recomputed, and the 2.5% and 97.5% quantiles are taken (msm: ci = "normal"; nhm: sim = TRUE).
# nhm delta-method intervals (ci = TRUE) are also written, for comparison.
# One Slurm array task per piece (TASK = SLURM_ARRAY_TASK_ID):
#   1-20   age-dependent model, entry at 60: profile (TASK-1) %/% 5 + 1, starting stage (TASK-1) %% 5 + 1;
#          sojourn time and expected years until death (state_life_expectancy)
#   21-24  age-dependent model, entry at 60: survival curve from Stage 1 for profile TASK-20
#   25     M1, all profiles: sojourn.msm, efpt.msm, and the survival curve from Stage 1 (pmatrix.msm)
# nhm 0.1.2: state_life_expectancy() needs a global `times` (see survival_age60.R), and sim = TRUE fails
# because the numerical Hessian is not exactly symmetric (relative asymmetry about 1e-5), so the
# simulation uses a copy with hess <- (hess + t(hess)) / 2.
# Output: results/survival_ci/task_XX.csv (and task_XX_curve.csv), logs/survival_ci/task_XX.log
suppressPackageStartupMessages({library(msm); library(nhm)})
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
fit_dir <- Sys.getenv("FIT_DIR", file.path(root, "results"))
task <- as.integer(Sys.getenv("TASK", Sys.getenv("SLURM_ARRAY_TASK_ID", "25")))
B    <- as.integer(Sys.getenv("SIM_B", "1000"))
npt  <- 3001                                   # as in survival_age60.R
out  <- file.path(root, "results", "survival_ci"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "logs", "survival_ci"), recursive = TRUE, showWarnings = FALSE)
sink(file.path(root, "logs", "survival_ci", sprintf("task_%02d.log", task)), split = TRUE)
set.seed(20261212 + task)
cat(sprintf("task %d | B = %d | %s | msm %s | nhm %s | %s\n", task, B, R.version.string, packageVersion("msm"),
            packageVersion("nhm"), Sys.info()[["nodename"]]))

prof <- data.frame(sex = c(0, 1, 0, 1), htn = c(0, 0, 1, 1),
                   label = c("Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN"))
age0 <- 60; horizon <- 150
times <- age0 + horizon
grid_g <- seq(0, 80, by = 0.05)                 # years after age 60
grid_m <- seq(0, 60, by = 0.1)                  # years since Stage 1, M1 curve
e <- function(i) replace(numeric(6), i, 1)
tic <- proc.time()[3]

if (task <= 24) {
  gf <- readRDS(file.path(fit_dir, "Mgompertz_nhm.rds"))
  gs <- gf; gs$hess <- (gf$hess + t(gf$hess)) / 2
  cat(sprintf("Hessian relative asymmetry: %.3g\n", max(abs(gf$hess - t(gf$hess))) / max(abs(gf$hess))))
}

if (task <= 20) {
  p <- (task - 1) %/% 5 + 1; i <- (task - 1) %% 5 + 1; cv <- c(prof$sex[p], prof$htn[p])
  cat(sprintf("age-dependent model | %s | start Stage %d\n", prof$label[p], i))
  u <- c(1, 1, 1, 1, 1, 0)
  dl <- state_life_expectancy(gf, covvalue = cv, tstart = age0, tmax = age0 + horizon, initp = e(i), npt = npt,
                              utilities = u, ci = TRUE)
  sm <- state_life_expectancy(gs, covvalue = cv, tstart = age0, tmax = age0 + horizon, initp = e(i), npt = npt,
                              utilities = u, ci = TRUE, sim = TRUE, B = B)
  res <- data.frame(model = "age-dependent (entry 60)", profile = prof$label[p], start = i,
                    quantity = c("sojourn", "surv"),
                    est = c(sm$est[i], sm$qaly_est), low = c(sm$est_low[i], sm$qaly_low), high = c(sm$est_high[i], sm$qaly_high),
                    delta_low = c(dl$est_low[i], dl$qaly_low), delta_high = c(dl$est_high[i], dl$qaly_high))
} else if (task <= 24) {
  p <- task - 20; cv <- c(prof$sex[p], prof$htn[p])
  cat(sprintf("age-dependent model | %s | survival from Stage 1\n", prof$label[p]))
  dl <- state_occupation_probability.nhm(gf, covvalue = cv, time0 = age0, times = age0 + grid_g, initp = e(1), ci = TRUE)
  sm <- state_occupation_probability.nhm(gs, covvalue = cv, time0 = age0, times = age0 + grid_g, initp = e(1),
                                         ci = TRUE, sim = TRUE, B = B)
  # P(alive) = 1 - P(State 6)
  res <- data.frame(model = "age-dependent (entry 60)", profile = prof$label[p], t = grid_g,
                    est = 1 - sm$ests[, 6], low = 1 - sm$ests_high[, 6], high = 1 - sm$ests_low[, 6],
                    delta_low = 1 - dl$ests_high[, 6], delta_high = 1 - dl$ests_low[, 6])
} else {
  m1 <- readRDS(file.path(fit_dir, "M1dx_msm_hom.rds"))
  rows <- list(); curves <- list()
  for (p in 1:4) {
    cl <- list(sex = prof$sex[p], htn_baseline = prof$htn[p])
    sj <- sojourn.msm(m1, covariates = cl, ci = "normal", B = B)
    sd <- sojourn.msm(m1, covariates = cl, ci = "delta")
    ef <- efpt.msm(m1, tostate = 6, covariates = cl, ci = "normal", B = B)
    rows[[p]] <- data.frame(model = "M1", profile = prof$label[p], start = rep(1:5, 2),
                            quantity = rep(c("sojourn", "surv"), each = 5),
                            est = c(sj$estimates, ef[1, 1:5]), low = c(sj$L, ef[2, 1:5]), high = c(sj$U, ef[3, 1:5]),
                            delta_low = c(sd$L, rep(NA, 5)), delta_high = c(sd$U, rep(NA, 5)))
    pm <- lapply(grid_m, function(t) pmatrix.msm(m1, t = t, covariates = cl, ci = "normal", B = B))
    curves[[p]] <- data.frame(model = "M1", profile = prof$label[p], t = grid_m,
                              est = sapply(pm, function(x) 1 - x$estimates[1, 6]),
                              low = sapply(pm, function(x) 1 - x$U[1, 6]), high = sapply(pm, function(x) 1 - x$L[1, 6]))
    cat(sprintf("M1 | %s done (%.0f s)\n", prof$label[p], proc.time()[3] - tic))
  }
  res <- do.call(rbind, rows)
  write.csv(do.call(rbind, curves), file.path(out, "task_25_curve.csv"), row.names = FALSE)
}
write.csv(res, file.path(out, sprintf("task_%02d%s.csv", task, if (task %in% 21:24) "_curve" else "")), row.names = FALSE)
if (!(task %in% 21:24)) print(res, row.names = FALSE, digits = 4)
cat(sprintf("elapsed %.0f s\n", proc.time()[3] - tic))
sink()
