# pearson_gof.R -- Pearson-type goodness-of-fit (pearson.msm) for M1, with pval = FALSE.
# (The Gompertz extension is fitted with nhm, which pearson.msm does not accept.)
# Why pval = FALSE: the default also computes Titman's accurate p-value, which needs
# 1/sqrt(E) for every cell. On this panel some expected cells are below sqrt(eps) and
# are set to 0, so msm stops with the misleading message "Remove any
# absorbing-absorbing transitions from data and refit model". The statistic and the
# chi-square bounds (df.lower / df.upper) are computed before that step and are what
# the manuscript reports. No refitting: reads the saved models.
# Run from the repository root: Rscript checks/pearson_gof.R  (~2 min)
# Output: checks/pearson_gof.csv, checks/pearson_M1dx.rds
suppressPackageStartupMessages(library(msm))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))))
res  <- file.path(dirname(here), "results")
fits <- c(M1dx = "M1dx_msm_hom.rds")
out <- do.call(rbind, lapply(names(fits), function(nm) {
  p <- pearson.msm(readRDS(file.path(res, fits[[nm]])), timegroups = 4, pval = FALSE)
  saveRDS(p, file.path(here, paste0("pearson_", nm, ".rds")))
  data.frame(model = nm, p$test)
}))
print(out, row.names = FALSE)
write.csv(out, file.path(here, "pearson_gof.csv"), row.names = FALSE)
