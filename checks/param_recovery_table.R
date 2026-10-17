# LaTeX rows for Table tab:paramrecovery (Appendix appc:paramrecovery) from
# results/param_recovery_summary.csv (full cohort x 500 replicates).
# Bias/SD on the reported scale; SE/SD on the estimation scale (log a_ij, beta_ij), on which
# the Wald intervals are built. Coverage over replicates with a positive-definite Hessian.
s <- read.csv("results/param_recovery_summary.csv")
s <- s[order(match(s$param, c("a_ij", "beta_sex", "beta_htn_baseline")), s$transition), ]
pct <- "\\%"
num <- function(x, d) if (x < 0) sprintf("$%.*f$", d, x) else sprintf("%.*f", d, x)
for (i in seq_len(nrow(s))) with(s[i, ], {
  tr <- sub("->", "\\\\to", transition)
  d  <- if (param == "a_ij") 4 else 3
  b  <- if (param == "a_ij") sprintf("$%+.2f%s$", rel_bias_pct, pct) else sprintf("$%+.4f$", bias)
  cat(sprintf("$%s$ & %s & %s & %s & $%+.3f$ & %.2f & %.1f \\\\\n",
              tr, num(truth, d), num(mean_est, d), b, bias_over_sd, se_ratio, 100 * covered))
})
o <- s$transition != "5->6"
cat(sprintf("\nn=%d n_ci=%d | coverage %.1f-%.1f mean %.2f | others (not 5->6) coverage %.1f-%.1f, SE ratio %.3f-%.3f | all SE ratio %.3f-%.3f median %.3f | |bias|/SD max %.3f | >2 MCSE: %d\n",
            s$n[1], s$n_ci[1], 100 * min(s$covered), 100 * max(s$covered), 100 * mean(s$covered),
            100 * min(s$covered[o]), 100 * max(s$covered[o]), min(s$se_ratio[o]), max(s$se_ratio[o]),
            min(s$se_ratio), max(s$se_ratio), median(s$se_ratio), max(abs(s$bias_over_sd)),
            sum(abs(s$bias) > 2 * s$mcse_bias)))
