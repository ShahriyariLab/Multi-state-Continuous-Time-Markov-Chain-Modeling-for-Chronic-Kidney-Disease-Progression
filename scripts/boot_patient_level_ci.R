# boot_patient_level_ci.R
# -----------------------
# The confidence intervals in the baseline-rate and hazard-ratio tables are
# Wald intervals from the observed information at the MLE (msm's default).
# This script computes patient-level bootstrap intervals for comparison: B resamples of whole patients
# with replacement (msm::boot.msm), M1 refitted to each with the specification
# of the main analysis, percentile 95% intervals for the 9 baseline rates
# (reference profile: female, no hypertension) and the 18 hazard ratios,
# compared with the Wald intervals of the main fit.
#
# Input : results/M1dx_msm_hom.rds, data_processed/ckd_panel_dx_nothin.csv
# Output: results/boot_patient_level_ci.csv, results/boot_patient_level_ci.log
#         results/boot_patient_level_replicates.csv (one row per replicate)

suppressPackageStartupMessages({library(msm); library(parallel)})
set.seed(20260917)
B     <- as.integer(Sys.getenv("BOOT_B", "200"))
CORES <- as.integer(Sys.getenv("BOOT_CORES", "8"))

# Resolve paths from this script, independent of the submission directory.
script_file <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_file[grepl("^--file=", script_file)])
if (length(script_file) != 1L) {
  script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
}
if (length(script_file) != 1L || !nzchar(script_file)) {
  stop("Cannot locate this script. Run with Rscript or source().")
}
here <- dirname(normalizePath(script_file, mustWork = TRUE))
res_dir <- file.path(here, "..", "results")
panel_file <- file.path(here, "..", "data_processed", "ckd_panel_dx_nothin.csv")
if (!file.exists(panel_file)) stop("Panel file not found: ", panel_file)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(res_dir, "boot_patient_level_ci.log"), open = "wt")
sink(log_con, split = TRUE)

dat <- read.csv(panel_file)
dat <- dat[order(dat$patient_id, dat$age), ]
V_init <- rbind(
  c(0, 0.05, 0,    0,    0,    0.005),
  c(0, 0,    0.05, 0,    0,    0.005),
  c(0, 0,    0,    0.05, 0,    0.005),
  c(0, 0,    0,    0,    0.05, 0.005),
  c(0, 0,    0,    0,    0,    0.05 ),
  c(0, 0,    0,    0,    0,    0    ))
cat(sprintf("Panel: %d rows, %d patients. B = %d, cores = %d\n",
            nrow(dat), length(unique(dat$patient_id)), B, CORES))

t0 <- Sys.time()
msm_hom <- msm(state ~ age, subject = patient_id, data = dat, qmatrix = V_init,
               covariates = ~ sex + htn_baseline, gen.inits = TRUE,
               control = list(fnscale = 4000, maxit = 3000, reltol = 1e-8))
cat(sprintf("Main fit refitted in %.1f min; -2logL = %.2f\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), msm_hom$minus2loglik))

trans <- c("1-2","1-6","2-3","2-6","3-4","3-6","4-5","4-6","5-6")
idx   <- rbind(c(1,2),c(1,6),c(2,3),c(2,6),c(3,4),c(3,6),c(4,5),c(4,6),c(5,6))
stat_fn <- function(x) {
  q  <- qmatrix.msm(x, covariates = list(sex = 0, htn_baseline = 0), ci = "none")
  hr <- hazard.msm(x)
  c(base = q[idx],
    sex  = hr$sex[, "HR"],
    htn  = hr$htn_baseline[, "HR"])
}
point <- stat_fn(msm_hom)
names(point) <- c(paste0("a_", trans), paste0("HRsex_", trans), paste0("HRhtn_", trans))

# Patient-level resampling done explicitly with parallel::mclapply (msm's own
# boot.msm does the same thing but requires the doParallel package). Each
# replicate draws n patients with replacement, gives every draw a fresh subject
# id so that a patient drawn twice contributes two independent series, and
# refits M1 with the specification of the main analysis.
ids  <- unique(dat$patient_id)
rows <- split(seq_len(nrow(dat)), dat$patient_id)
one_rep <- function(b) {
  set.seed(20260917 + b)
  draw <- sample(ids, length(ids), replace = TRUE)
  ix   <- unlist(rows[as.character(draw)], use.names = FALSE)
  d    <- dat[ix, ]
  d$patient_id <- rep(seq_along(draw), times = lengths(rows[as.character(draw)]))
  fit <- try(msm(state ~ age, subject = patient_id, data = d, qmatrix = V_init,
                 covariates = ~ sex + htn_baseline, gen.inits = TRUE,
                 control = list(fnscale = 4000, maxit = 3000, reltol = 1e-8)),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(fit)
  stat_fn(fit)
}
t0 <- Sys.time()
bt <- mclapply(seq_len(B), one_rep, mc.cores = CORES)
cat(sprintf("Bootstrap: %d replicates in %.1f min\n", B,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
ok  <- !sapply(bt, inherits, "try-error")
cat(sprintf("Converged replicates: %d of %d\n", sum(ok), B))
mat <- do.call(rbind, bt[ok]); colnames(mat) <- names(point)
write.csv(mat, file.path(res_dir, "boot_patient_level_replicates.csv"), row.names = FALSE)

# Wald intervals of the main fit, for comparison
qw <- qmatrix.msm(msm_hom, covariates = list(sex = 0, htn_baseline = 0))
hw <- hazard.msm(msm_hom)
wald_lo <- c(qw$L[idx], hw$sex[, "L"], hw$htn_baseline[, "L"])
wald_hi <- c(qw$U[idx], hw$sex[, "U"], hw$htn_baseline[, "U"])

out <- data.frame(
  parameter = names(point),
  estimate  = point,
  wald_lower = wald_lo, wald_upper = wald_hi,
  boot_lower = apply(mat, 2, quantile, 0.025),
  boot_upper = apply(mat, 2, quantile, 0.975),
  boot_se    = apply(mat, 2, sd),
  row.names = NULL)
out$wald_width <- out$wald_upper - out$wald_lower
out$boot_width <- out$boot_upper - out$boot_lower
out$width_ratio <- out$boot_width / out$wald_width
# for the HRs: does each interval exclude 1?
is_hr <- grepl("^HR", out$parameter)
out$wald_excl1 <- ifelse(is_hr, out$wald_lower > 1 | out$wald_upper < 1, NA)
out$boot_excl1 <- ifelse(is_hr, out$boot_lower > 1 | out$boot_upper < 1, NA)
write.csv(out, file.path(res_dir, "boot_patient_level_ci.csv"), row.names = FALSE)
print(out, digits = 4)
cat(sprintf("\nHRs: significance (CI excludes 1) agrees between Wald and bootstrap for %d of 18\n",
            sum(out$wald_excl1[is_hr] == out$boot_excl1[is_hr])))
cat(sprintf("Width ratio bootstrap/Wald: median %.2f, range %.2f-%.2f\n",
            median(out$width_ratio), min(out$width_ratio), max(out$width_ratio)))
sink(); close(log_con)
