# nhm_gompertz.R -- non-homogeneous (Gompertz-in-age) extension of M1, fitted with nhm.
#
# Model: lambda_ij(t; z) = a_ij * exp(b_ij * (t - 60) + beta_ij' z), t = age in years, so a_ij is
# the rate at age 60 for the reference profile (female, no hypertension) and exp(10 b_ij) is the
# hazard ratio per decade of age. nhm obtains P(tau, t) by solving the forward Kolmogorov
# equations numerically (deSolve::lsoda), so the rates vary continuously with age within each
# observation interval. M1 is the special case b_ij = 0 (9 constraints): likelihood-ratio test
# on 9 df. Death enters as an observation of state 6 at the recorded date, as in M1.
#
# The script also refits M1 with msm (same call as ckd_msm_M1.R) on the same node, so that the
# two fitting times reported in the paper are measured on the same hardware. The Gompertz fit
# starts from the M1 estimates with b_ij = 0.
#
# Reads  data_processed/ckd_panel_dx_nothin.csv
# Writes results/<prefix>.rds, <prefix>_params.csv, <prefix>_vs_M1.csv, <prefix>_timing.csv,
#        <prefix>.log   (prefix: MODEL_PREFIX, default "Mgompertz_nhm")
# Environment: NCORES (default 4; nhm solves one ODE system per covariate pattern, and there are
#              four: sex x hypertension), SUBSET_N (optional: random subset of patients, for tests).
suppressPackageStartupMessages({ library(msm); library(nhm) })
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
root    <- dirname(script_dir)
out_dir <- file.path(root, "results")
prefix  <- Sys.getenv("MODEL_PREFIX", "Mgompertz_nhm")
output  <- function(suffix) file.path(out_dir, paste0(prefix, suffix))
ncores  <- as.integer(Sys.getenv("NCORES", "4"))
sink(output(".log"), split = TRUE)

dat <- read.csv(file.path(root, "data_processed", "ckd_panel_dx_nothin.csv"), stringsAsFactors = FALSE)
dat$state <- as.integer(dat$state)
subset_n <- as.integer(Sys.getenv("SUBSET_N", "0"))
if (subset_n > 0) {
  set.seed(1)
  dat <- dat[dat$patient_id %in% sample(unique(dat$patient_id), subset_n), ]
}
dat <- dat[order(dat$patient_id, dat$age), ]
dat$id <- as.integer(factor(dat$patient_id))   # nhm needs a numeric subject identifier
cat(sprintf("Rows: %d | Patients: %d | Ages %.2f-%.2f\n",
            nrow(dat), length(unique(dat$id)), min(dat$age), max(dat$age)))

cpu <- tryCatch(sub(".*:\\s*", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1]),
                error = function(e) NA_character_)
cat(sprintf("Node: %s | CPU: %s | cores used by nhm: %d | R %s | msm %s | nhm %s | deSolve %s\n",
            Sys.info()[["nodename"]], cpu, ncores, getRversion(), packageVersion("msm"),
            packageVersion("nhm"), packageVersion("deSolve")))

# ── M1 with msm (same specification as ckd_msm_M1.R) ─────────────────────────
V_init <- rbind(c(0, 0.05, 0, 0, 0, 0.005), c(0, 0, 0.05, 0, 0, 0.005), c(0, 0, 0, 0.05, 0, 0.005),
                c(0, 0, 0, 0, 0.05, 0.005), c(0, 0, 0, 0, 0, 0.05), rep(0, 6))
t0 <- Sys.time()
m1 <- msm(state ~ age, subject = patient_id, data = dat, qmatrix = V_init,
          covariates = ~ sex + htn_baseline, gen.inits = TRUE,
          control = list(fnscale = 4000, maxit = 3000, reltol = 1e-8))
time_m1 <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\nM1 (msm): -2LL = %.3f | %.2f min | converged: %s\n",
            m1$minus2loglik, time_m1, m1$opt$convergence == 0))

# ── Gompertz with nhm ─────────────────────────────────────────────────────────
tr <- matrix(0, 6, 6)
for (k in seq_len(9)) {
  ij <- list(c(1, 2), c(1, 6), c(2, 3), c(2, 6), c(3, 4), c(3, 6), c(4, 5), c(4, 6), c(5, 6))[[k]]
  tr[ij[1], ij[2]] <- k
}
mod <- model.nhm(state ~ age, data = dat, subject = id, covariates = c("sex", "htn_baseline"),
                 type = "gompertz", trans = tr, nonh = tr, centre_time = 60,
                 covm = list(sex = tr, htn_baseline = tr + 9 * (tr > 0)))
pn <- mod$parnames
ib <- grep("^Base", pn); it <- grep("^Trend", pn)
ic_sex <- grep("^Covariate: sex", pn); ic_htn <- grep("^Covariate: htn_baseline", pn)

# Initial values: M1 at the reference profile (msm centres covariates, so read the reference
# rates from qmatrix.msm) and b_ij = 0.
# Transitions in the order of their labels in tr (1->2, 1->6, 2->3, ..., 5->6).
cells <- cbind(row(tr)[tr > 0], col(tr)[tr > 0])[order(tr[tr > 0]), ]
Q_ref <- qmatrix.msm(m1, covariates = list(sex = 0, htn_baseline = 0), ci = "none")
init <- numeric(length(pn))
init[ib]     <- log(unclass(Q_ref)[cells])
init[ic_sex] <- m1$Qmatrices$sex[cells]            # log hazard ratios
init[ic_htn] <- m1$Qmatrices$htn_baseline[cells]
# A transition never observed (possible only in a small SUBSET_N test) has an M1 rate of zero.
bad <- !is.finite(init)
if (any(bad)) {
  cat("Non-finite initial values replaced (log rate -> log(1e-3), effect -> 0):", pn[bad], "\n")
  init[bad & seq_along(init) %in% ib] <- log(1e-3); init[!is.finite(init)] <- 0
}

t0 <- Sys.time()
fg <- nhm(mod, initial = init,
          control = nhm.control(splits = seq(5, 105, 5), ncores = ncores, print.level = 2))
time_g <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(fg, output(".rds"))
m2ll_g <- 2 * fg$value
cov_g  <- solve(fg$hess)
ev     <- eigen(fg$hess, symmetric = TRUE, only.values = TRUE)$values
cat(sprintf("\nGompertz (nhm): -2LL = %.3f | %.2f min | max |gradient| = %.2e | min Hessian eigenvalue = %.3g\n",
            m2ll_g, time_g, max(abs(fg$grad)), min(ev)))
if (fg$singular || min(ev) <= 0) stop("Hessian not positive definite; inspect the saved fit")

# ── Tables ────────────────────────────────────────────────────────────────────
se <- sqrt(diag(cov_g)); z <- qnorm(0.975)
trans <- sub("^Trend: ", "", pn[it])
b <- data.frame(transition = trans,
                b_per_year = fg$par[it], b_lower = fg$par[it] - z * se[it], b_upper = fg$par[it] + z * se[it])
b$HR_per_decade <- exp(10 * b$b_per_year)
b$HR_lower <- exp(10 * b$b_lower); b$HR_upper <- exp(10 * b$b_upper)
b$age_CI_covers_0 <- b$b_lower <= 0 & b$b_upper >= 0
for (cv in list(list("sex", ic_sex), list("htn_baseline", ic_htn))) {
  ix <- cv[[2]]
  b[[paste0("HR_", cv[[1]])]]          <- exp(fg$par[ix])
  b[[paste0("HR_", cv[[1]], "_lower")]] <- exp(fg$par[ix] - z * se[ix])
  b[[paste0("HR_", cv[[1]], "_upper")]] <- exp(fg$par[ix] + z * se[ix])
}
b$rate_age60_ref <- exp(fg$par[ib])
write.csv(b, output("_params.csv"), row.names = FALSE)

n1 <- length(m1$estimates); n2 <- length(fg$par)
lr <- m1$minus2loglik - m2ll_g
cmp <- data.frame(model = c("M1 homogeneous (msm)", "Full-transition Gompertz (nhm)"),
                  minus2loglik = c(m1$minus2loglik, m2ll_g), n_par = c(n1, n2))
cmp$AIC <- cmp$minus2loglik + 2 * cmp$n_par
cmp$LR_vs_M1 <- c(NA, lr); cmp$df_vs_M1 <- c(NA, n2 - n1)
cmp$p_vs_M1  <- c(NA, pchisq(lr, n2 - n1, lower.tail = FALSE))
write.csv(cmp, output("_vs_M1.csv"), row.names = FALSE)

timing <- data.frame(model = c("M1 (msm)", "Gompertz (nhm)"), minutes = c(time_m1, time_g),
                     node = Sys.info()[["nodename"]], cpu = cpu, nhm_cores = c(NA, ncores),
                     patients = length(unique(dat$id)), rows = nrow(dat))
write.csv(timing, output("_timing.csv"), row.names = FALSE)

print(b, row.names = FALSE, digits = 6)
print(cmp, row.names = FALSE, digits = 9)
print(timing, row.names = FALSE)
sink()
