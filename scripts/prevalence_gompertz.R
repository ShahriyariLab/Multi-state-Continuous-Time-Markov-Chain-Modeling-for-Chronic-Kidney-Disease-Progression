# prevalence_gompertz.R -- observed vs predicted state prevalence for the two prevalence
# figures of the manuscript (Section 4.4), on the same patients:
#   results/prev_cmp_M1_cv.pdf          observed, homogeneous M1, and the out-of-sample
#                                       mean +/- 1 SD over the 50 CV splits
#                                       (results/cv_10x5/M1dx_cv_oos_prevalence_summary.csv)
#   results/prev_cmp_M1_vs_gompertz.pdf observed, M1, and the full-transition Gompertz model
#
# Observed prevalence and the anchor rule (Appendix C, "Prevalence calculation algorithm"; window
# 2.5 yr, ages 40, 45, ..., 85): for each target age t, a patient's anchor is the last record strictly
# before t - 2.5, and the prediction is row s_anchor of P(anchor age, t | sex, htn_baseline).
#
# M1: P = exp(Q * (t - t0)), from pmatrix.msm.
# Gompertz (nhm fit, rates from gompertz_rates.R): Q depends on age, so P(t0, t) is the
# product of exp(Q(a_k) h) over age steps of h = 0.05 yr, with Q evaluated at each step's
# midpoint age a_k (the first step, from t0 to the next grid point, is partial). This
# approximates the solution of the forward equations that nhm uses in the likelihood; the
# step size is checked against h = 0.01 below.
#
# Inputs : data_processed/ckd_panel_dx_nothin.csv, results/M1dx_msm_hom.rds,
#          results/Mgompertz_nhm.rds (nhm_gompertz.R),
#          results/cv_10x5/M1dx_cv_oos_prevalence_summary.csv (written by ckd_msm_M1_cv.R)
# Outputs: results/prev_cmp_{observed,expected_M1,expected_gompertz,calibration}.csv,
#          results/prev_cmp_M1_cv.{pdf,eps}, results/prev_cmp_M1_vs_gompertz.{pdf,eps}, results/prev_cmp.log
suppressPackageStartupMessages(library(msm))
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
root <- dirname(script_dir)
out  <- file.path(root, "results")
sink(file.path(out, "prev_cmp.log"), split = TRUE)

dat <- read.csv(file.path(root, "data_processed", "ckd_panel_dx_nothin.csv"), stringsAsFactors = FALSE)
dat$state <- as.integer(dat$state)
dat <- dat[order(dat$patient_id, dat$age), ]
m1 <- readRDS(file.path(out, "M1dx_msm_hom.rds"))
source(file.path(script_dir, "gompertz_rates.R"))
cf_g <- gompertz_coef(readRDS(file.path(out, "Mgompertz_nhm.rds")))
age_times <- seq(40, 85, by = 5); window <- 2.5; n_s <- 6L

# ── Gompertz transition probabilities on an age grid ─────────────────────────
profiles <- expand.grid(sex = 0:1, htn = 0:1)
pkey <- function(sex, htn) paste(sex, htn)
Q_g <- function(age, sex, htn) gompertz_Q(cf_g, age, sex, htn)
make_grid <- function(h) {
  n_grid <- round(max(age_times) / h)
  steps <- lapply(seq_len(nrow(profiles)), function(i) {
    lapply(0:(n_grid - 1), function(k)
      MatrixExp(Q_g((k + 0.5) * h, profiles$sex[i], profiles$htn[i]) * h))
  })
  names(steps) <- pkey(profiles$sex, profiles$htn)
  # back[[profile]][[T]][[k + 1]] = product of steps k, ..., T/h - 1 (grid point k*h to T)
  back <- lapply(steps, function(M) {
    lapply(setNames(age_times, age_times), function(Tt) {
      kT <- round(Tt / h); B <- vector("list", kT + 1); B[[kT + 1]] <- diag(n_s)
      for (k in (kT - 1):0) B[[k + 1]] <- M[[k + 1]] %*% B[[k + 2]]
      B
    })
  })
  list(h = h, back = back)
}
P_gomp <- function(G, t0, Tt, sex, htn) {
  h <- G$h; k0 <- ceiling(t0 / h - 1e-9); g <- k0 * h
  B <- G$back[[pkey(sex, htn)]][[as.character(Tt)]][[k0 + 1]]
  if (g - t0 > 1e-12) B <- MatrixExp(Q_g((t0 + g) / 2, sex, htn) * (g - t0)) %*% B
  B
}
t0 <- Sys.time()
G  <- make_grid(0.05)
cat(sprintf("Gompertz grid (h = 0.05) built in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# Step-size check against h = 0.01 on a spread of anchors
Gf <- make_grid(0.01)
chk <- expand.grid(t0 = c(0.3, 12.34, 27.5, 37.49, 50.01, 61.2, 79.9), Tt = age_times, sex = 0:1, htn = 0:1)
chk <- chk[chk$t0 < chk$Tt - window, ]
dmax <- max(mapply(function(a, b, s, z) max(abs(P_gomp(G, a, b, s, z) - P_gomp(Gf, a, b, s, z))),
                   chk$t0, chk$Tt, chk$sex, chk$htn))
rs <- max(mapply(function(a, b, s, z) max(abs(rowSums(P_gomp(G, a, b, s, z)) - 1)),
                 chk$t0, chk$Tt, chk$sex, chk$htn))
cat(sprintf("Step check: max |P(h=0.05) - P(h=0.01)| = %.2e over %d cases; max |row sum - 1| = %.2e\n",
            dmax, nrow(chk), rs))
rm(Gf)

# ── Observed and expected prevalence (anchor rule of ckd_msm_M1.R) ───────────
dat_list <- split(dat, dat$patient_id)
obs <- e1 <- eg <- matrix(0, length(age_times), n_s,
                          dimnames = list(age_times, paste("State", 1:n_s)))
n_eval <- setNames(integer(length(age_times)), age_times)
for (k in seq_along(age_times)) {
  Tt <- age_times[k]
  for (subj in dat_list) {
    past <- subj[subj$age < Tt - window, , drop = FALSE]
    if (nrow(past) == 0L) next
    ref <- past[nrow(past), ]; sk <- ref$state
    if (any(subj$state == n_s & subj$age <= Tt)) {
      os <- n_s
    } else {
      if (max(subj$age) < Tt - window) next
      near <- subj[subj$age <= Tt & subj$age >= Tt - window & subj$state != n_s, , drop = FALSE]
      os <- if (nrow(near) > 0) near$state[which.max(near$age)] else sk
    }
    obs[k, os] <- obs[k, os] + 1; n_eval[k] <- n_eval[k] + 1
    if (sk == n_s) { e1[k, n_s] <- e1[k, n_s] + 1; eg[k, n_s] <- eg[k, n_s] + 1; next }
    P1 <- pmatrix.msm(m1, t = max(Tt - ref$age, 0),
                      covariates = list(sex = ref$sex, htn_baseline = ref$htn_baseline))
    e1[k, ] <- e1[k, ] + P1[sk, ]
    eg[k, ] <- eg[k, ] + P_gomp(G, ref$age, Tt, ref$sex, ref$htn_baseline)[sk, ]
  }
  cat(sprintf("  age %d: %d evaluable patients\n", Tt, n_eval[k]))
}
pct <- function(m) 100 * m / rowSums(m)
obs <- pct(obs); e1 <- pct(e1); eg <- pct(eg)

calib <- function(e, label) {
  err <- e - obs
  rbind(data.frame(model = label, state = colnames(err),
                   RMSE_pp = sqrt(colMeans(err^2)), MAE_pp = colMeans(abs(err)),
                   MeanSignedErr_pp = colMeans(err)),
        data.frame(model = label, state = "All states", RMSE_pp = sqrt(mean(err^2)),
                   MAE_pp = mean(abs(err)), MeanSignedErr_pp = mean(err)))
}
cal <- rbind(calib(e1, "M1 homogeneous"), calib(eg, "Full-transition Gompertz"))
cal[, 3:5] <- round(cal[, 3:5], 2)
cat("\nObserved (%):\n");            print(round(obs, 2))
cat("\nExpected, M1 (%):\n");        print(round(e1, 2))
cat("\nExpected, Gompertz (%):\n");  print(round(eg, 2))
cat("\nCalibration (percentage points; signed = predicted - observed):\n"); print(cal, row.names = FALSE)

write.csv(cbind(round(obs, 2), n_evaluable = n_eval), file.path(out, "prev_cmp_observed.csv"))
write.csv(round(e1, 2), file.path(out, "prev_cmp_expected_M1.csv"))
write.csv(round(eg, 2), file.path(out, "prev_cmp_expected_gompertz.csv"))
write.csv(cal, file.path(out, "prev_cmp_calibration.csv"), row.names = FALSE)

# ── Figures ───────────────────────────────────────────────────────────────────
# Both figures use the same panel y-limits, max(observed, M1, OOS mean + 1 SD) x 1.15 (x 2.2 more
# for Stage 1, to leave room for the legend), so the two can be compared panel by panel.
cvs <- read.csv(file.path(out, "cv_10x5", "M1dx_cv_oos_prevalence_summary.csv"))
stopifnot(all(cvs$age == age_times))
state_names <- c("Stage 1", "Stage 2", "Stage 3", "Stage 4", "Stage 5", "Death")
col_m1 <- "#1f77b4"; col_g <- "#d62728"; col_oos <- "#ff7f0e"
y_lim <- sapply(1:6, function(s) {
  y <- max(c(obs[, s], e1[, s], cvs[[paste0("mean_State", s)]] + cvs[[paste0("sd_State", s)]])) * 1.15
  if (s == 1) y * 2.2 else y
})

# Each figure is written twice, as PDF and as EPS (journal submission). EPS has no transparency, so the
# band and its legend key use the opaque colour that the semi-transparent orange gives over white.
opaque <- function(col, a) { v <- col2rgb(col)[, 1] / 255; rgb(v[1] * a + 1 - a, v[2] * a + 1 - a, v[3] * a + 1 - a) }
open_dev <- function(stem, eps) {
  if (eps) postscript(file.path(out, paste0(stem, ".eps")), width = 5.1, height = 5.0, pointsize = 9,
                      horizontal = FALSE, onefile = FALSE, paper = "special")
  else pdf(file.path(out, paste0(stem, ".pdf")), width = 5.1, height = 5.0, pointsize = 9)
  par(mfrow = c(2, 3), mar = c(4.0, 3.8, 2.5, 1.2), oma = c(0, 0, 0.5, 0), mgp = c(2.2, 0.6, 0))
}

# Figure A: observed, M1 (full data), and the out-of-sample mean +/- 1 SD over the 50 CV splits.
# The band shows split-to-split variation, not a confidence or predictive interval.
for (eps in c(FALSE, TRUE)) {
  open_dev("prev_cmp_M1_cv", eps)
  for (s in 1:6) {
    cv_m  <- cvs[[paste0("mean_State", s)]]; cv_sd <- cvs[[paste0("sd_State", s)]]
    plot(NULL, xlim = range(age_times), ylim = c(0, y_lim[s]), xlab = "Age (years)",
         ylab = "% patients", main = state_names[s], font.main = 1, cex.main = 1)
    polygon(c(age_times, rev(age_times)), c(cv_m + cv_sd, rev(pmax(cv_m - cv_sd, 0))),
            col = opaque(col_oos, 0.25), border = NA)
    lines(age_times, e1[, s], lty = 1, col = col_m1, lwd = 2.0)
    points(age_times, obs[, s], pch = 16, col = "black", cex = 0.8)
    if (s == 1) legend("topright", legend = c("Observed", "Homogeneous (M1)", "Out-of-sample, \u00b11 SD"),
                       lty = c(NA, 1, NA), lwd = c(NA, 2.0, NA), pch = c(16, NA, 15),
                       col = c("black", col_m1, opaque(col_oos, 0.5)),
                       bty = "n", cex = 0.80, pt.cex = c(0.8, NA, 1.6))
  }
  dev.off()
}

# Figure B: observed, M1, and the full-transition Gompertz model.
for (eps in c(FALSE, TRUE)) {
  open_dev("prev_cmp_M1_vs_gompertz", eps)
  for (s in 1:6) {
    stopifnot(max(eg[, s]) <= y_lim[s])
    plot(NULL, xlim = range(age_times), ylim = c(0, y_lim[s]), xlab = "Age (years)",
         ylab = "% patients", main = state_names[s], font.main = 1, cex.main = 1)
    lines(age_times, e1[, s], lty = 1, col = col_m1, lwd = 2.0)
    lines(age_times, eg[, s], lty = 2, col = col_g,  lwd = 1.8)
    points(age_times, obs[, s], pch = 16, col = "black", cex = 0.8)
    if (s == 1) legend("topright", legend = c("Observed", "Homogeneous (M1)", "Age-dependent"),
                       lty = c(NA, 1, 2), lwd = c(NA, 2.0, 1.8), pch = c(16, NA, NA),
                       col = c("black", col_m1, col_g), bty = "n", cex = 0.80, pt.cex = 0.8)
  }
  dev.off()
}
cat("\nWrote results/prev_cmp_*.csv and results/prev_cmp_M1_{cv,vs_gompertz}.{pdf,eps}\n")
sink()
