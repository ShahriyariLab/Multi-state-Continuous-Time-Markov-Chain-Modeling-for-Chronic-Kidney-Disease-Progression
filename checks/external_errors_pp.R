# Error summary of Section 4.6: RMSE and MAE of predicted minus observed pairs, in percentage points of the
# pairs starting in the same stage, over the nine outcomes from Stages 1-3 (Tables 10-11).
# Reads external_validation/results/ext_oe_transitions.csv.
# Output: checks/external_errors_pp.csv, checks/external_errors_pp.log
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
sink(file.path(root, "checks", "external_errors_pp.log"), split = TRUE)
t <- read.csv(file.path(root, "external_validation", "results", "ext_oe_transitions.csv"))
t <- t[t$from <= 3 & t$to >= t$from & t$to <= 4, ]
out <- do.call(rbind, lapply(split(t, list(t$cohort, t$model, t$htn), drop = TRUE), function(g) {
  pp <- 100 * (g$expected - g$observed) / ave(g$observed, g$from, FUN = sum)
  data.frame(cohort = g$cohort[1], model = g$model[1], htn = g$htn[1], n_cells = nrow(g),
             RMSE_pp = sqrt(mean(pp^2)), MAE_pp = mean(abs(pp)))
}))
rownames(out) <- NULL
print(out, digits = 3)
write.csv(out, file.path(root, "checks", "external_errors_pp.csv"), row.names = FALSE)
sink()
