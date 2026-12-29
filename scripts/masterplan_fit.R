# Fit of the model directly to MASTERPLAN (Appendix C.12).
# Data: the MASTERPLAN panel of Appendix C.11 (external_validation/data/masterplan_panel_ext.csv) and the
# outcome in masterplan_dataset/train.long.csv (time_event_ckd5 in months; event_ckd5 = 1 ESKD,
# 2 death before ESKD, 0 none).
#   - ESKD and death are added as observations of state 5 and state 6 at the event time. Follow-up ends
#     at either event, so state 5 (ESKD) is absorbing.
#   - Measurements at or after the event time are dropped. Event times are stored in months, so times
#     are compared to within 1e-6 years.
#   - Without an event, the end of follow-up (if after the last measurement) is a censored observation
#     known to be in Stages 1-4 (censor = 99).
# Model: transitions i -> i+1 and i -> 6 (i = 1..4), lambda_ij = a_ij exp(beta_ij sex), with
# a_16 = a_26 and one sex effect for the four death transitions.
# Output: results/masterplan_fit.rds, logs/masterplan_fit.log
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
dir.create(file.path(root, "results"), showWarnings = FALSE); dir.create(file.path(root, "logs"), showWarnings = FALSE)
sink(file.path(root, "logs", "masterplan_fit.log"), split = TRUE)
cat(sprintf("%s | msm %s\n", R.version.string, packageVersion("msm")))

pan <- read.csv(file.path(root, "external_validation", "data", "masterplan_panel_ext.csv"))
raw <- read.csv(file.path(root, "masterplan_dataset", "train.long.csv"))
ev  <- raw[!duplicated(raw$pid), c("pid", "time_event_ckd5", "event_ckd5")]
stopifnot(all(tapply(raw$time_event_ckd5, raw$pid, function(x) length(unique(x))) == 1),
          all(tapply(raw$event_ckd5,      raw$pid, function(x) length(unique(x))) == 1))
pan <- pan[order(pan$patient_id, pan$t_fu), ]
age0 <- tapply(pan$age - pan$t_fu, pan$patient_id, mean)           # age at baseline (t_fu = 0)
ev  <- ev[ev$pid %in% pan$patient_id, ]
ev$t_ev <- ev$time_event_ckd5 / 12
cat(sprintf("Panel: %d patients, %d measurements | events: ESKD %d, death %d, none %d\n",
            length(age0), nrow(pan), sum(ev$event_ckd5 == 1), sum(ev$event_ckd5 == 2), sum(ev$event_ckd5 == 0)))

rows <- list()
n_drop <- 0; n_cens <- 0; pid_drop <- c()
tol <- 1e-6
for (k in seq_len(nrow(ev))) {
  id <- ev$pid[k]; e <- ev$event_ckd5[k]; te <- ev$t_ev[k]
  m  <- pan[pan$patient_id == id, c("patient_id", "t_fu", "state", "sex")]
  if (e %in% 1:2) {
    n_drop <- n_drop + sum(m$t_fu > te - tol); if (any(m$t_fu > te - tol)) pid_drop <- c(pid_drop, id)
    m <- m[m$t_fu <= te - tol, ]
    m <- rbind(m, data.frame(patient_id = id, t_fu = te, state = if (e == 1) 5 else 6, sex = m$sex[1]))
  } else if (te > max(m$t_fu) + tol) {
    m <- rbind(m, data.frame(patient_id = id, t_fu = te, state = 99, sex = m$sex[1])); n_cens <- n_cens + 1
  }
  m$age <- age0[as.character(id)] + m$t_fu
  rows[[k]] <- m
}
dat <- do.call(rbind, rows)
dat <- dat[order(dat$patient_id, dat$age), ]
cat(sprintf("Measurements dropped at or after the event time: %d, from %d patients (%s) | censored end-of-follow-up rows: %d\n",
            n_drop, length(pid_drop), paste(pid_drop, collapse = " "), n_cens))
cat(sprintf("Fit data: %d rows, %d patients\n", nrow(dat), length(unique(dat$patient_id))))
print(table(dat$state))
cat("Last state before death or ESKD:\n")
prev <- ave(dat$state, dat$patient_id, FUN = function(s) c(NA, head(s, -1)))
print(table(previous = prev[dat$state %in% 5:6], outcome = dat$state[dat$state %in% 5:6]))
cat("\nState table (msm):\n"); print(statetable.msm(state, patient_id, data = dat))

# Initial values from crudeinits.msm. No death is observed from Stage 1, so the crude 1 -> 6 rate is 0;
# it is set to the crude 2 -> 6 rate.
Qa <- rbind(c(0, 1, 0, 0, 0, 1), c(0, 0, 1, 0, 0, 1), c(0, 0, 0, 1, 0, 1), c(0, 0, 0, 0, 1, 1),
            c(0, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 0, 0))
Q0 <- crudeinits.msm(state ~ age, patient_id, data = dat, qmatrix = Qa, censor = 99, censor.states = 1:4)
Q0[1, 6] <- Q0[2, 6]; Q0[1, 1] <- -sum(Q0[1, -1])
cat("\nInitial values:\n"); print(round(Q0, 4))
# Constraints (transitions in the order 1-2 1-6 2-3 2-6 3-4 3-6 4-5 4-6):
# a_16 = a_26, and one sex effect shared by the four death transitions.
qcon <- c(1, 2, 3, 2, 4, 5, 6, 7)
ccon <- list(sex = c(1, 2, 3, 2, 4, 2, 5, 2))
t0 <- proc.time()[3]
fit <- msm(state ~ age, subject = patient_id, data = dat, qmatrix = Q0, covariates = ~ sex,
           censor = 99, censor.states = 1:4, qconstraint = qcon, constraint = ccon,
           control = list(fnscale = 2000, maxit = 3000, reltol = 1e-8))
cat(sprintf("\nfit time %.0f s\n", proc.time()[3] - t0))
saveRDS(fit, file.path(root, "results", "masterplan_fit.rds"))
cat(sprintf("\nconvergence code %d | -2 log-likelihood %.3f | covmeans: sex %.4f\n",
            fit$opt$convergence, fit$minus2loglik, fit$qcmodel$covmeans))
cat("\nRates for females (reference), per year:\n"); print(qmatrix.msm(fit, covariates = list(sex = 0)))
cat("\nSex hazard ratios (male vs female):\n"); print(hazard.msm(fit))

H <- fit$paramdata$opt$hessian
ev_H <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
cat(sprintf("\nHessian: %d x %d, eigenvalues %.4g to %.4g, condition number %.4g\n",
            nrow(H), ncol(H), min(ev_H), max(ev_H), max(ev_H) / min(ev_H)))
se <- sqrt(diag(fit$covmat))
print(data.frame(par = names(fit$estimates), est = round(fit$estimates, 4), se = round(se, 4)))
sink()
