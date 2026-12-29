# Estimates, identifiability and calibration of the MASTERPLAN fit (Appendix C.12, Table C13).
# Reads results/masterplan_fit.rds (masterplan_fit.R); nothing is refitted.
#   (1) rates for females with 95% CIs, and sex hazard ratios;
#   (2) eigenvalues and condition number of the observed information, standard errors and correlations of the
#       free parameters, in the parametrisation of the paper (log a_ij for women, beta_ij); msm centres sex
#       at its mean, so its estimates are converted with log a_ij = log q_ij - beta_ij * mean(sex);
#   (3a) pearson.msm with the settings of Section 4.3 (timegroups = 4; censored observations handled as in
#        Titman and Sharples 2008);
#   (3b) observed and predicted consecutive eGFR pairs, computed as in Table 10 (check_B_oe_transitions.R).
# Output: results/masterplan_params.csv, results/masterplan_identifiability.csv, results/masterplan_oe.csv,
#         logs/masterplan_summary.log
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
sink(file.path(root, "logs", "masterplan_summary.log"), split = TRUE)
fit <- readRDS(file.path(root, "results", "masterplan_fit.rds"))
cat(sprintf("%s | msm %s | -2 log L %.3f | optim convergence %d\n", R.version.string, packageVersion("msm"),
            fit$minus2loglik, fit$opt$convergence))

# (1) estimates
arcs <- rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 5), c(1, 6), c(2, 6), c(3, 6), c(4, 6))
qf <- qmatrix.msm(fit, covariates = list(sex = 0), ci = "delta")
hr <- hazard.msm(fit)$sex
lab <- sprintf("%d->%d", arcs[, 1], arcs[, 2])
hr_row <- sprintf("State %d - State %d", arcs[, 1], arcs[, 2])
par <- data.frame(transition = lab,
                  rate_female = qf$estimates[arcs], rate_low = qf$L[arcs], rate_high = qf$U[arcs],
                  hr_sex = hr[hr_row, "HR"], hr_low = hr[hr_row, "L"], hr_high = hr[hr_row, "U"])
cat("\n(1) Rates for females (per year) and sex hazard ratios, 95% CIs:\n")
print(par, row.names = FALSE, digits = 4)
write.csv(par, file.path(root, "results", "masterplan_params.csv"), row.names = FALSE)

# (2) identifiability
opt <- fit$paramdata$optpars
np <- length(fit$estimates); nq <- np / 2
J <- diag(np); for (k in 1:nq) J[k, nq + k] <- -fit$qcmodel$covmeans    # (log q, beta) -> (log a, beta)
V <- (J %*% fit$covmat %*% t(J))[opt, opt]
est <- as.numeric(J %*% fit$estimates)[opt]
ev <- eigen(solve(V), symmetric = TRUE, only.values = TRUE)$values
cat(sprintf("\n(2) Free parameters: %d | observed information eigenvalues %.4g to %.4g, condition number %.4g\n",
            length(opt), min(ev), max(ev), max(ev) / min(ev)))
pn <- c(paste0("log a ", lab[c(1, 5, 2, 6, 3, 7, 4, 8)]), paste0("beta_sex ", lab[c(1, 5, 2, 6, 3, 7, 4, 8)]))[opt]
R <- cov2cor(V); dimnames(R) <- list(pn, pn)
se <- sqrt(diag(V))
cat("    Free parameters (log a_ij for women, beta_ij), estimate and SE:\n")
print(data.frame(parameter = pn, estimate = round(est, 4), se = round(se, 4)), row.names = FALSE)
Ro <- R; diag(Ro) <- NA
ij <- which(abs(Ro) == max(abs(Ro), na.rm = TRUE), arr.ind = TRUE)[1, ]
cat(sprintf("    Largest |correlation| between estimates: %.3f (%s, %s)\n", Ro[ij[1], ij[2]], pn[ij[1]], pn[ij[2]]))
cat("    Correlation matrix:\n"); print(round(R, 2))
idf <- data.frame(quantity = c("free_parameters", "information_min_eigen", "information_max_eigen", "condition_number",
                               "max_abs_correlation", "optim_convergence"),
                  value = c(length(opt), min(ev), max(ev), max(ev) / min(ev), max(abs(Ro), na.rm = TRUE),
                            fit$opt$convergence))
write.csv(idf, file.path(root, "results", "masterplan_identifiability.csv"), row.names = FALSE)

# (3a) Pearson-type test
cat("\n(3a) pearson.msm:\n")
t0 <- proc.time()[3]
pt <- tryCatch(pearson.msm(fit, timegroups = 4), error = function(e) { cat("    error:", conditionMessage(e), "\n"); NULL })
if (!is.null(pt)) {
  print(pt$test); cat(sprintf("    (%.0f s)\n", proc.time()[3] - t0))
  # contributions of the cells to the statistic
  D  <- abs(as.matrix(pt[["Deviance*sign(O-E)"]][, -(1:3)]))
  Ex <- as.matrix(pt$Expected[, -(1:3)]); Ob <- as.matrix(pt$Observed[, -(1:3)])
  tot <- sum(D)
  cat(sprintf("    sum of cell contributions %.3f (statistic %.3f)\n", tot, pt$test$stat))
  cat("    share of the statistic by transition (largest six):\n")
  print(round(sort(colSums(D) / tot, decreasing = TRUE)[1:6], 3))
  top <- order(-D)[1:10]
  cat(sprintf("    cells with expected count < 1: %d of %d, %.1f%% of the statistic\n",
              sum(Ex < 1), length(Ex), 100 * sum(D[Ex < 1]) / tot))
  cat(sprintf("    ten largest cells: %.1f%% of the statistic; largest expected count among them %.2f\n",
              100 * sum(D[top]) / tot, max(Ex[top])))
  cat("    3 -> 5 (ESKD after a Stage-3 record) by interval group, observed and expected:\n")
  print(rbind(observed = tapply(Ob[, "3-5"], pt$Observed$Interval, sum),
              expected = round(tapply(Ex[, "3-5"], pt$Observed$Interval, sum), 2)))
  cat("    interval-length groups (years):\n"); print(lapply(pt$intervalq, round, 3))
}

# (3b) observed and predicted pairs, as in Table 10
pan <- read.csv(file.path(root, "external_validation", "data", "masterplan_panel_ext.csv"))
pan <- pan[order(pan$patient_id, pan$t_fu), ]
n <- nrow(pan); k <- pan$patient_id[-n] == pan$patient_id[-1]
prs <- data.frame(s0 = pan$state[-n][k], s1 = pan$state[-1][k], dt = pan$t_fu[-1][k] - pan$t_fu[-n][k],
                  sex = pan$sex[-n][k])
prs <- prs[prs$dt > 0 & prs$s1 <= 4, ]
Qs <- lapply(0:1, function(s) qmatrix.msm(fit, covariates = list(sex = s), ci = "none"))
O <- E <- matrix(0, 4, 4)
for (i in seq_len(nrow(prs))) {
  P <- MatrixExp(Qs[[prs$sex[i] + 1]] * prs$dt[i])
  p <- P[prs$s0[i], 1:4] / sum(P[prs$s0[i], 1:4])
  E[prs$s0[i], ] <- E[prs$s0[i], ] + p
  O[prs$s0[i], prs$s1[i]] <- O[prs$s0[i], prs$s1[i]] + 1
}
oe <- expand.grid(from = 1:4, to = 1:4); oe <- oe[oe$to >= oe$from, ]
oe$observed <- O[cbind(oe$from, oe$to)]; oe$expected <- E[cbind(oe$from, oe$to)]
oe$residual <- (oe$observed - oe$expected) / sqrt(oe$expected)
oe <- oe[order(oe$from, oe$to), ]
cat(sprintf("\n(3b) Consecutive eGFR pairs: %d\n", nrow(prs)))
print(oe, row.names = FALSE, digits = 4)
write.csv(oe, file.path(root, "results", "masterplan_oe.csv"), row.names = FALSE)
sink()
