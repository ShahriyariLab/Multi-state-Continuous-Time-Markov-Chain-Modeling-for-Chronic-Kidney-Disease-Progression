# plot_cv_ll.R -- Figure 2: held-out LL/n of M0 and M1 over the 50 cross-validation splits.
# Drawn from the per-split values saved by ckd_msm_M1_cv.R; labels have five decimals, as in the text.
# Inputs : results/cv_10x5/M1dx_cv_metrics.csv (the 50 split rows), results/M1dx_msm_hom.rds, results/cv_10x5/M1dx_cv_stratified_outcome.csv
# Output : results/cv_10x5/M1dx_cv_ll.{pdf,eps}   (Figure 2 of the manuscript)
# Full-data LL/n = log-likelihood of the fitted M1 divided by the number of consecutive observation pairs; msm's panel
# likelihood is the sum of log P_ij over those pairs, as in compute_llpern() of ckd_msm_M1_cv.R.
suppressPackageStartupMessages(library(msm))
args <- commandArgs(trailingOnly = TRUE); digits <- if (length(args)) as.integer(args[1]) else 5L
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
root <- dirname(script_dir); out_dir <- file.path(root, "results", "cv_10x5")
BASE_SEED <- as.integer(Sys.getenv("BASE_SEED", unset = "42"))
cv <- read.csv(file.path(out_dir, "M1dx_cv_metrics.csv"), stringsAsFactors = FALSE)
cv <- cv[!is.na(suppressWarnings(as.numeric(cv$repeat_idx))), ]; stopifnot(nrow(cv) == 50)
so <- read.csv(file.path(out_dir, "M1dx_cv_stratified_outcome.csv")); n_pairs <- sum(so$n_m1) / 10
m <- readRDS(file.path(root, "results", "M1dx_msm_hom.rds"))
full_llpern <- -m$minus2loglik / 2 / n_pairs
m0_finite <- cv$llpern_m0[is.finite(cv$llpern_m0)]; m1_finite <- cv$llpern_m1[is.finite(cv$llpern_m1)]
m0_mean <- mean(m0_finite); m1_mean <- mean(m1_finite); m0_sd <- sd(m0_finite); m1_sd <- sd(m1_finite)
fmt <- paste0("%.", digits, "f")
pdf_path <- if (length(args) > 1) args[2] else file.path(out_dir, "M1dx_cv_ll.pdf")
# Written as PDF and as EPS (journal submission). EPS has no transparency, so the semi-transparent greys are
# replaced by the opaque colours they give over white (overlapping points no longer darken each other).
opaque <- function(col, a) { v <- col2rgb(col)[, 1] / 255; rgb(v[1] * a + 1 - a, v[2] * a + 1 - a, v[3] * a + 1 - a) }
eps_path <- sub("\\.pdf$", ".eps", pdf_path)
for (eps in c(FALSE, TRUE)) {
  if (eps) postscript(eps_path, width = 5.1, height = 5.2, pointsize = 9, horizontal = FALSE, onefile = FALSE, paper = "special")
  else pdf(pdf_path, width = 5.1, height = 5.2, pointsize = 9)
  par(mar = c(4.8, 4.5, 1.2, 1.2), mgp = c(2.5, 0.7, 0))
  y_all <- c(m0_finite, m1_finite, full_llpern); y_pad <- diff(range(y_all)) * 0.15
  y_lim <- c(min(y_all) - y_pad, max(y_all) + y_pad)
  x_labels <- c(sprintf(paste0("M0 (null)\n", fmt, " ± %.4f"), m0_mean, m0_sd),
                sprintf(paste0("M1 (sex + HTN)\n", fmt, " ± %.4f"), m1_mean, m1_sd))
  boxplot(list(M0 = m0_finite, M1 = m1_finite), outline = FALSE, ylim = y_lim,
          col = opaque("grey70", 0.25), border = "black", boxwex = 0.55, whisklty = 1, staplewex = 0.4,
          ylab = "Test log-likelihood per observation (LL/n)", xaxt = "n")
  axis(1, at = c(1, 2), labels = x_labels, padj = 0.6, cex.axis = 0.9, tick = FALSE)
  set.seed(BASE_SEED)
  points(jitter(rep(1, length(m0_finite)), amount = 0.12), m0_finite, pch = 21, bg = opaque("grey40", 0.55), col = "grey20", cex = 0.85)
  points(jitter(rep(2, length(m1_finite)), amount = 0.12), m1_finite, pch = 21, bg = opaque("grey40", 0.55), col = "grey20", cex = 0.85)
  points(c(1, 2), c(m0_mean, m1_mean), pch = 23, bg = "white", col = "black", cex = 1.6, lwd = 1.8)
  abline(h = full_llpern, lty = 2, col = "grey35", lwd = 1.2)
  text(1.5, full_llpern, sprintf(paste0("Full-data M1\n", fmt), full_llpern), pos = 3, offset = 0.3, cex = 0.8, col = "grey25")
  legend("bottomright", legend = c("Per-split LL/n", "Median", "Mean"), pch = c(21, NA, 23), lty = c(NA, 1, NA), lwd = c(NA, 3, NA),
         pt.bg = c(opaque("grey40", 0.55), NA, "white"), col = c("grey20", "black", "black"), pt.cex = c(0.85, NA, 1.4),
         pt.lwd = c(1, NA, 1.8), seg.len = 1.6, bty = "n", cex = 0.82)
  invisible(dev.off())
}
cat(sprintf("M0 mean %.7f sd %.7f; M1 mean %.7f sd %.7f; full-data LL/n %.7f (n pairs %d); mean paired diff %.4e\n",
            m0_mean, m0_sd, m1_mean, m1_sd, full_llpern, as.integer(n_pairs), mean(cv$llpern_m1 - cv$llpern_m0)))
cat("wrote", pdf_path, "and", eps_path, "\n")
