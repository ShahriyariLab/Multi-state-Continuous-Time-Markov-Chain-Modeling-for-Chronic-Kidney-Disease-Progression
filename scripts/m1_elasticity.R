# Elasticities of the expected years until death E[U_i] under M1 and the delta-method variance
# split (Appendix C.10, Table C12).
# Elasticity: e = d log E[U_i] / d log lambda_jk, by central differences. lambda_jk in the qmatrix.msm
# generator is multiplied by exp(+-d), d = 1e-4, and E[U_i] is recomputed with efpt.msm. Each row of
# elasticities should sum to -1.
# Variance: Var(log E[U_i]) = g' S g, with g the nine elasticities and S the covariance of the nine
# log lambda_jk(z) from m1$covmat (msm centres covariates, so log lambda_jk(z) = q_jk + beta_jk'(z - zbar)).
# Reported for all terms, mortality terms only and progression terms only.
# Output: results/m1_elasticity.csv, results/m1_elasticity_variance.csv, logs/m1_elasticity.log
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
fit_dir <- Sys.getenv("FIT_DIR", file.path(root, "results"))
dir.create(file.path(root, "results"), showWarnings = FALSE); dir.create(file.path(root, "logs"), showWarnings = FALSE)
sink(file.path(root, "logs", "m1_elasticity.log"), split = TRUE)
m1 <- readRDS(file.path(fit_dir, "M1dx_msm_hom.rds"))
cat(sprintf("%s | msm %s | fit: %s\n\n", R.version.string, packageVersion("msm"),
            normalizePath(file.path(fit_dir, "M1dx_msm_hom.rds"))))

prof <- data.frame(sex = c(0, 1, 0, 1), htn = c(0, 0, 1, 1),
                   label = c("Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN"))
arcs <- which(m1$qmodel$imatrix == 1, arr.ind = TRUE)                # (from, to)
arcs <- arcs[order(arcs[, 1], arcs[, 2]), , drop = FALSE]               # same order as m1$estimates
stopifnot(all.equal(unname(m1$estimates[1:9]), log(m1$Qmatrices$baseline[arcs])))
arc_lab <- paste0(arcs[, 1], "->", arcs[, 2])
kind <- ifelse(arcs[, 2] == 6, "mortality", "progression")
stopifnot(length(arc_lab) == 9, m1$paramdata$nopt == 27)
zbar <- m1$qcmodel$covmeans
d <- 1e-4

E_of <- function(Q) as.numeric(efpt.msm(qmatrix = Q, tostate = 6))[1:5]
setQ <- function(Q, j, k, f) { Q[j, k] <- Q[j, k] * f; Q[j, j] <- -sum(Q[j, -j]); Q }

el_rows <- list(); var_rows <- list()
for (p in seq_len(nrow(prof))) {
  cl <- list(sex = prof$sex[p], htn_baseline = prof$htn[p])
  Q  <- unclass(qmatrix.msm(m1, covariates = cl, ci = "none"))
  E0 <- E_of(Q)
  stopifnot(max(abs(E0 - as.numeric(efpt.msm(m1, tostate = 6, covariates = cl))[1:5])) < 1e-8)
  G <- sapply(seq_len(nrow(arcs)), function(a) {
    j <- arcs[a, 1]; k <- arcs[a, 2]
    (log(E_of(setQ(Q, j, k, exp(d)))) - log(E_of(setQ(Q, j, k, exp(-d))))) / (2 * d)
  })                                                  # 5 starting stages x 9 rates
  dimnames(G) <- list(paste0("S", 1:5), arc_lab)

  # covariance of log lambda_jk(z)
  L <- matrix(0, 9, 27)
  for (a in 1:9) L[a, c(a, 9 + a, 18 + a)] <- c(1, cl$sex - zbar[["sex"]], cl$htn_baseline - zbar[["htn_baseline"]])
  S <- L %*% m1$covmat %*% t(L)
  qd <- qmatrix.msm(m1, covariates = cl, ci = "delta")
  se_pkg <- (qd$SE / qd$estimates)[arcs]               # SE of log lambda from msm, for checking S
  chk_se <- max(abs(sqrt(diag(S)) / se_pkg - 1))

  for (i in 1:5) {
    g <- G[i, ]; M <- kind == "mortality"
    v_tot <- as.numeric(t(g) %*% S %*% g)
    v_mor <- as.numeric(t(g[M]) %*% S[M, M] %*% g[M]); v_pro <- as.numeric(t(g[!M]) %*% S[!M, !M] %*% g[!M])
    var_rows[[length(var_rows) + 1]] <- data.frame(
      profile = prof$label[p], start = i, E = E0[i], se_logE = sqrt(v_tot),
      share_mortality = v_mor / v_tot, share_progression = v_pro / v_tot, share_cross = 1 - (v_mor + v_pro) / v_tot,
      se_logE_mortality_only = sqrt(v_mor), se_logE_progression_only = sqrt(v_pro))
    el_rows[[length(el_rows) + 1]] <- data.frame(profile = prof$label[p], start = i, E = E0[i], transition = arc_lab,
      kind = kind, elasticity = g, se_log_rate = sqrt(diag(S)), contribution_sd = abs(g) * sqrt(diag(S)))
  }
  cat(sprintf("== %s ==\nE[U_i] (years): %s\n", prof$label[p], paste(sprintf("%.2f", E0), collapse = "  ")))
  cat("elasticities (rows: starting stage; columns: rate):\n"); print(round(G, 3))
  cat(sprintf("check, sum of elasticities per row + 1: max |.| = %.2g\n", max(abs(rowSums(G) + 1))))
  cat(sprintf("check, SE(log lambda) vs qmatrix.msm(ci = 'delta'): max relative difference = %.2g\n\n", chk_se))
}
el <- do.call(rbind, el_rows); va <- do.call(rbind, var_rows)
write.csv(el, file.path(root, "results", "m1_elasticity.csv"), row.names = FALSE)
write.csv(va, file.path(root, "results", "m1_elasticity_variance.csv"), row.names = FALSE)
cat("== Delta-method variance of log E[U_i] ==\n")
print(transform(va, E = round(E, 2), se_logE = round(se_logE, 4), share_mortality = round(share_mortality, 3),
                share_progression = round(share_progression, 3), share_cross = round(share_cross, 3),
                se_logE_mortality_only = round(se_logE_mortality_only, 4),
                se_logE_progression_only = round(se_logE_progression_only, 4)), row.names = FALSE)
sink()
