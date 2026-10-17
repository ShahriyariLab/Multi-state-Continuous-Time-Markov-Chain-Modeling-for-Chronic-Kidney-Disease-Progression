# plot_cv_forest.R -- Figure C1: forest plots of the M1 hazard ratios for sex and hypertension.
# Full-model estimates (hazard.msm on results/M1dx_msm_hom.rds) and the geometric mean +/- 1 SD (on the
# log scale) of the point estimates over all 50 cross-validation splits.
# The full-model confidence intervals are in Tables 5 and C2 and are not drawn: a 95% CI and the spread of
# estimates across overlapping training sets are different quantities. No refitting.
# Inputs : results/M1dx_msm_hom.rds, results/cv_10x5/M1dx_cv_params.csv (written by ckd_msm_M1_cv.R;
#          point estimates for all 50 splits, including those without a positive-definite Hessian)
# Outputs: results/cv_10x5/M1dx_hr_sex.pdf, results/cv_10x5/M1dx_hr_htn.pdf
#          (Figure C1 of the manuscript)
suppressPackageStartupMessages(library(msm))
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
root <- dirname(script_dir); out_dir <- file.path(root, "results", "cv_10x5")

hr_full <- hazard.msm(readRDS(file.path(root, "results", "M1dx_msm_hom.rds")))
cv <- read.csv(file.path(out_dir, "M1dx_cv_params.csv"), stringsAsFactors = FALSE, check.names = FALSE)
cv <- cv[!is.na(suppressWarnings(as.numeric(cv$repeat_idx))), ]   # drop the mean / sd / full_model rows
cat(sprintf("Cross-validation splits with parameters: %d\n", nrow(cv)))
stopifnot(nrow(cv) == 50)

trans <- c("1->2", "2->3", "3->4", "4->5", "1->6", "2->6", "3->6", "4->6", "5->6")
msm_key <- sub("(\\d)->(\\d)", "State \\1 - State \\2", trans)
panels <- list(sex          = list(file = "M1dx_hr_sex.pdf", title = "(a) Sex (male vs. female)"),
               htn_baseline = list(file = "M1dx_hr_htn.pdf", title = "(b) Hypertension (HTN vs. no HTN)"))

est <- lapply(names(panels), function(cv_covar) {
  h <- as.matrix(hr_full[[cv_covar]])[msm_key, , drop = FALSE]
  log_hr <- sapply(paste0("HR_", trans, "_", cv_covar), function(p) log(as.numeric(cv[[p]])))
  data.frame(full = h[, "HR"],
             cv_mean = exp(colMeans(log_hr)),
             cv_lo = exp(colMeans(log_hr) - apply(log_hr, 2, sd)),
             cv_hi = exp(colMeans(log_hr) + apply(log_hr, 2, sd)))
})
names(est) <- names(panels)
# One x-range for both panels, so that the two can be compared directly
x_lim <- range(unlist(est)) * c(0.85, 1.15)

for (cv_covar in names(panels)) {
  e <- est[[cv_covar]]; n_tr <- length(trans)
  pdf(file.path(out_dir, panels[[cv_covar]]$file), width = 3.5, height = 4.5, pointsize = 9)
  par(mar = c(4.0, 6.5, 1.8, 1.2), mgp = c(2.5, 0.7, 0))
  plot(NULL, xlim = x_lim, ylim = c(0.5, n_tr + 1.3), log = "x",   # headroom for the legend
       xlab = "Hazard ratio (log scale)", ylab = "",
       main = panels[[cv_covar]]$title, font.main = 1, cex.main = 1, xaxt = "n", yaxt = "n")
  ticks <- c(0.6, 0.8, 1, 1.5, 2)
  ticks <- ticks[ticks >= x_lim[1] & ticks <= x_lim[2]]; axis(1, at = ticks, labels = as.character(ticks))
  axis(2, at = seq_len(n_tr), labels = rev(trans), las = 1, cex.axis = 0.85)
  abline(v = 1, lty = 2, col = "grey55", lwd = 1.2)
  y <- n_tr - seq_len(n_tr) + 1
  points(e$full, y + 0.13, pch = 19, col = "black", cex = 1.0)
  segments(e$cv_lo, y - 0.13, e$cv_hi, y - 0.13, col = "#1f77b4", lwd = 1.5)
  points(e$cv_mean, y - 0.13, pch = 23, col = "#1f77b4", bg = "white", cex = 1.0)
  legend("topright", legend = c("Full model", "10×5-fold CV mean ± 1 SD"),
         pch = c(19, 23), col = c("black", "#1f77b4"), pt.bg = c(NA, "white"),
         lty = c(NA, 1), lwd = 1.5, bty = "n", cex = 0.75)
  invisible(dev.off())
  cat(sprintf("\n%s\n", panels[[cv_covar]]$title))
  print(cbind(transition = trans, signif(e, 4)), row.names = FALSE)
}
cat(sprintf("\nx-axis range %.3f-%.3f; wrote %s\n", x_lim[1], x_lim[2],
            paste(sapply(panels, `[[`, "file"), collapse = ", ")))
