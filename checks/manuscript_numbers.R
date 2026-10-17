# manuscript_numbers.R -- numbers quoted in the manuscript that no pipeline script
# writes out: CV summary, survival (expected years to death, median survival from Stage 1),
# prevalence denominators (Table prev_denominators), visit spacing by stage, aggregate O/E,
# follow-up length. Reads only saved models / panel; no refitting.
# Run from the repository root: Rscript checks/manuscript_numbers.R  -> checks/manuscript_numbers.log
suppressPackageStartupMessages(library(msm))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
root <- dirname(here); res <- file.path(root, "results")
sink(file.path(here, "manuscript_numbers.log"), split = TRUE)
dat <- read.csv(file.path(root, "data_processed", "ckd_panel_dx_nothin.csv"), stringsAsFactors = FALSE)
dat <- dat[order(dat$patient_id, dat$age), ]
m1 <- readRDS(file.path(res, "M1dx_msm_hom.rds"))

cat("== Panel ==\n")
n_pairs <- sum(dat$patient_id[-1] == dat$patient_id[-nrow(dat)])
fu <- tapply(dat$age, dat$patient_id, function(a) max(a) - min(a))
nrow_pt <- table(dat$patient_id)
cat(sprintf("rows %d | patients %d | pairs %d | deaths %d\n", nrow(dat), length(fu), n_pairs, sum(dat$state == 6)))
cat(sprintf("records/patient median %.0f (IQR %.0f-%.0f) | follow-up yr median %.2f (IQR %.2f-%.2f) | total person-years %.0f\n",
    median(nrow_pt), quantile(nrow_pt, .25), quantile(nrow_pt, .75), median(fu), quantile(fu, .25), quantile(fu, .75), sum(fu)))
first <- dat[!duplicated(dat$patient_id), ]
cat("First observed state:\n"); print(table(first$state))
cat(sprintf("Age at entry: median %.1f (IQR %.1f-%.1f)\n", median(first$age), quantile(first$age, .25), quantile(first$age, .75)))
cat(sprintf("-2logL M1 = %.2f ; full-data LL per pair = %.5f\n", m1$minus2loglik, -m1$minus2loglik / 2 / n_pairs))

cat("\n== CV (server metrics) ==\n")
cv <- read.csv(file.path(res, "cv_10x5", "M1dx_cv_metrics.csv"), stringsAsFactors = FALSE)
cv <- cv[!is.na(suppressWarnings(as.integer(cv$repeat_idx))), ]
for (v in c("llpern_m1", "llpern_m0", "llpern_m1_train")) cv[[v]] <- as.numeric(cv[[v]])
cat(sprintf("M1 held-out LL/n mean %.5f sd %.5f | M0 mean %.5f sd %.5f | M1>M0 in %d/50 | mean diff %.2e | train mean %.5f\n",
    mean(cv$llpern_m1), sd(cv$llpern_m1), mean(cv$llpern_m0), sd(cv$llpern_m0),
    sum(cv$llpern_m1 > cv$llpern_m0), mean(cv$llpern_m1 - cv$llpern_m0), mean(cv$llpern_m1_train)))

cat("\n== Survival (M1) ==\n")
prof <- expand.grid(sex = 0:1, htn = 0:1)
for (i in seq_len(nrow(prof))) {
  cv_ <- list(sex = prof$sex[i], htn_baseline = prof$htn[i])
  Q <- qmatrix.msm(m1, covariates = cv_, ci = "none")
  ey <- rowSums(solve(-Q[1:5, 1:5]))
  tt <- seq(0, 120, by = 0.05)
  alive <- sapply(tt, function(t) 1 - MatrixExp(Q * t)[1, 6])
  med <- tt[which(alive <= 0.5)[1]]
  cat(sprintf("sex=%d htn=%d: expected years to death from stage 1-5 = %s | median survival from Stage 1 = %.1f yr\n",
      prof$sex[i], prof$htn[i], paste(sprintf("%.1f", ey), collapse = " / "), med))
}

cat("\n== Aggregate O/E (M1, all pairs) ==\n")
# Totals over the starting-state strata of diag_stratified_gof.R (every pair is in one stratum).
fm <- read.csv(file.path(res, "M1dx_gof_stratified_startstate.csv"))
cat(sprintf("stay O %d E %.0f | progression O %d E %.0f | death O %d E %.0f\n",
    sum(fm$O_stay), sum(fm$E_stay), sum(fm$O_prog), sum(fm$E_prog), sum(fm$O_death), sum(fm$E_death)))

cat("\n== Visit spacing by diagnosed stage at interval start (pairs not ending in death) ==\n")
same <- c(dat$patient_id[-1] == dat$patient_id[-nrow(dat)], FALSE)
i0 <- which(same); i1 <- i0 + 1; keep <- dat$state[i1] != 6; i0 <- i0[keep]; i1 <- i1[keep]
days <- round((dat$age[i1] - dat$age[i0]) * 365.25)
for (s in c(1:5, NA)) {
  w <- if (is.na(s)) rep(TRUE, length(i0)) else dat$state[i0] == s
  d <- days[w]
  cat(sprintf("%s: intervals %d | median %d | mean %.0f | IQR %d-%d | implied rate %.1f/yr\n",
      if (is.na(s)) "All" else paste("Stage", s), length(d), as.integer(median(d)), mean(d),
      as.integer(quantile(d, .25)), as.integer(quantile(d, .75)), 365.25 / median(d)))
}

cat("\n== Prevalence denominators (rule of ckd_msm_M1.R, w = 2.5) ==\n")
dl <- split(dat, dat$patient_id); w <- 2.5
for (Tt in seq(40, 85, 5)) {
  n_k <- n_death <- n_win <- n_locf <- n_noanchor <- n_ltfu <- 0
  for (s in dl) {
    past <- s$age < Tt - w
    if (!any(past)) { n_noanchor <- n_noanchor + 1; next }
    if (any(s$state == 6 & s$age <= Tt)) { n_k <- n_k + 1; n_death <- n_death + 1; next }
    if (max(s$age) < Tt - w) { n_ltfu <- n_ltfu + 1; next }
    n_k <- n_k + 1
    if (any(s$age <= Tt & s$age >= Tt - w & s$state != 6)) n_win <- n_win + 1 else n_locf <- n_locf + 1
  }
  cat(sprintf("age %d: K %d | death %.1f%% | window %.1f%% | LOCF %d | no anchor %d | LTFU %d | sum %d\n",
      Tt, n_k, 100 * n_death / n_k, 100 * n_win / n_k, as.integer(n_locf), n_noanchor, n_ltfu,
      n_k + n_noanchor + n_ltfu))
}
sink()
