# Width ratios of Section 4.2, Appendix C.3 and Table C2: bootstrap interval width divided by the width of
# the Wald interval of the main M1 fit (results/M1dx_msm_hom.rds).
# Reads results/boot_patient_level_ci.csv. Output: checks/boot_width_ratio.csv, checks/boot_width_ratio.log
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
sink(file.path(root, "checks", "boot_width_ratio.log"), split = TRUE)
m <- readRDS(file.path(root, "results", "M1dx_msm_hom.rds"))
b <- read.csv(file.path(root, "results", "boot_patient_level_ci.csv"))
idx <- rbind(c(1, 2), c(1, 6), c(2, 3), c(2, 6), c(3, 4), c(3, 6), c(4, 5), c(4, 6), c(5, 6))
q <- qmatrix.msm(m, covariates = list(sex = 0, htn_baseline = 0)); h <- hazard.msm(m)
wald <- c(q$U[idx] - q$L[idx], h$sex[, "U"] - h$sex[, "L"], h$htn_baseline[, "U"] - h$htn_baseline[, "L"])
out <- data.frame(parameter = b$parameter, wald_width = wald, boot_width = b$boot_upper - b$boot_lower)
out$width_ratio <- out$boot_width / out$wald_width
print(transform(out, width_ratio = round(width_ratio, 2)), row.names = FALSE, digits = 4)
cat(sprintf("\nwidth ratio: median %.2f, range %.2f-%.2f\n", median(out$width_ratio),
            min(out$width_ratio), max(out$width_ratio)))
write.csv(out, file.path(root, "checks", "boot_width_ratio.csv"), row.names = FALSE)
sink()
