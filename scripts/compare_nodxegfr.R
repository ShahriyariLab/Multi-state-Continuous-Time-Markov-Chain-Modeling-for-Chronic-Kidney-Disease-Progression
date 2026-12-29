# Compare M1 fitted with and without the observations recorded on the dates of stage diagnoses (Tables C6 and C7).
# Parameters are taken from the fitted objects, so the relative changes are not affected by rounding.
# Reads results/M1dx_msm_hom.rds, results/M1dx_nodxegfr_msm_hom.rds and the interval-length checks
# results/M1dx_gof_stratified_interval.csv, results/M1dx_nodxegfr_gof_stratified_interval.csv.
# Output: results/compare_nodxegfr_params.csv, results/compare_nodxegfr_interval.csv, logs/compare_nodxegfr.log
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
res <- file.path(root, "results")
sink(file.path(root, "logs", "compare_nodxegfr.log"), split = TRUE)

idx <- rbind(c(1, 2), c(1, 6), c(2, 3), c(2, 6), c(3, 4), c(3, 6), c(4, 5), c(4, 6), c(5, 6))
tr  <- apply(idx, 1, paste, collapse = "->")
pars <- function(m) {
  q <- qmatrix.msm(m, covariates = list(sex = 0, htn_baseline = 0))
  h <- hazard.msm(m)
  rbind(data.frame(parameter = paste0("a_", tr), est = q$estimates[idx], L = q$L[idx], U = q$U[idx]),
        data.frame(parameter = paste0("HRsex_", tr), est = h$sex[, "HR"], L = h$sex[, "L"], U = h$sex[, "U"]),
        data.frame(parameter = paste0("HRhtn_", tr), est = h$htn_baseline[, "HR"],
                   L = h$htn_baseline[, "L"], U = h$htn_baseline[, "U"]))
}
old <- pars(readRDS(file.path(res, "M1dx_msm_hom.rds")))
new <- pars(readRDS(file.path(res, "M1dx_nodxegfr_msm_hom.rds")))
excl1 <- function(L, U) ifelse(grepl("^HR", old$parameter), L > 1 | U < 1, NA)
par <- data.frame(parameter = old$parameter,
                  old = old$est, old_L = old$L, old_U = old$U,
                  new = new$est, new_L = new$L, new_U = new$U,
                  sig_old = excl1(old$L, old$U), sig_new = excl1(new$L, new$U),
                  rel_change_pct = 100 * (new$est / old$est - 1))
write.csv(par, file.path(res, "compare_nodxegfr_params.csv"), row.names = FALSE)
cat("=== Parameters: main panel vs. panel without diagnosis-date observations ===\n")
print(transform(par, rel_change_pct = round(rel_change_pct, 3)), row.names = FALSE, digits = 4)
cat(sprintf("\nmax |relative change|, baseline rates: %.3f%%\n", max(abs(par$rel_change_pct[1:9]))))
cat(sprintf("max |relative change|, hazard ratios : %.3f%%\n", max(abs(par$rel_change_pct[10:27]))))
cat(sprintf("hazard ratios whose 95%% CI changes on excluding one: %d\n",
            sum(par$sig_old != par$sig_new, na.rm = TRUE)))

i_old <- read.csv(file.path(res, "M1dx_gof_stratified_interval.csv"))
i_new <- read.csv(file.path(res, "M1dx_nodxegfr_gof_stratified_interval.csv"))
cols <- c("stratum", "n_pairs", "O_prog", "E_prog", "resid_prog", "O_death", "E_death", "resid_death")
iv <- merge(i_old[cols], i_new[cols], by = "stratum", suffixes = c("_old", "_new"), sort = FALSE)
write.csv(iv, file.path(res, "compare_nodxegfr_interval.csv"), row.names = FALSE)
cat("\n=== Observed vs expected by interval length (years) ===\n")
print(iv, row.names = FALSE, digits = 6)
sink()
