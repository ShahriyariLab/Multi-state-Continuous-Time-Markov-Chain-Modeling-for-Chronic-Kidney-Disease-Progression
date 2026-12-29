# Table 7 and the identifiability check of the age-dependent model (Section 4.4).
# Estimates and 95% Wald intervals of the 36 parameters, computed as in nhm's print method
# (par +/- 1.96 SE) but without its rounding: a_ij = exp(Base), age HR per decade = exp(10 * Trend),
# covariate HR = exp(Covariate). Also the gradient, the Hessian eigenvalues and the correlations
# between estimates. Reads results/Mgompertz_nhm.rds.
# Output: results/gompertz_params_ci.csv, results/gompertz_identifiability.csv,
#         logs/gompertz_table7_identifiability.log
suppressPackageStartupMessages(library(nhm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
fit_dir <- Sys.getenv("FIT_DIR", file.path(root, "results"))
dir.create(file.path(root, "results"), showWarnings = FALSE); dir.create(file.path(root, "logs"), showWarnings = FALSE)
sink(file.path(root, "logs", "gompertz_table7_identifiability.log"), split = TRUE)
g <- readRDS(file.path(fit_dir, "Mgompertz_nhm.rds"))
cat(sprintf("nhm %s | fit: %s\n\n== print(fit) (nhm print method) ==\n", packageVersion("nhm"),
            normalizePath(file.path(fit_dir, "Mgompertz_nhm.rds"))))
print(g)

V  <- solve(g$hess)
se <- sqrt(diag(V)); z <- qnorm(0.975)
p  <- data.frame(parameter = g$parnames, est = g$par, se = se, low = g$par - z * se, high = g$par + z * se)
p$type <- sub(":.*", "", p$parameter)
p$transition <- gsub(" ", "", sub(".*?(\\d ?-> ?\\d)$", "\\1", p$parameter))
tf <- function(x, type) switch(type, Base = exp(x), Trend = exp(10 * x), exp(x))
p$scale <- ifelse(p$type == "Base", "a_ij (per year)", ifelse(p$type == "Trend", "HR per decade", "HR"))
for (k in c("est", "low", "high")) p[[paste0(k, "_natural")]] <- mapply(tf, p[[k]], p$type)
write.csv(p, file.path(root, "results", "gompertz_params_ci.csv"), row.names = FALSE)
printed <- round(cbind(g$par, g$par - z * se, g$par + z * se), 4)
cat("\nmax |unrounded - print(fit)| on the log scale:", max(abs(cbind(p$est, p$low, p$high) - printed)), "\n")

cat("\n== Identifiability ==\n")
ev <- eigen(g$hess, symmetric = TRUE, only.values = TRUE)$values
R  <- cov2cor(V)
off <- R; off[lower.tri(off, diag = TRUE)] <- NA
top <- order(-abs(off), na.last = NA)[1:8]
tr  <- unique(p$transition[p$type == "Base"])
ab  <- sapply(tr, function(t) R[which(p$type == "Base" & p$transition == t), which(p$type == "Trend" & p$transition == t)])
cat(sprintf("singular Hessian flag: %s\n", g$singular))
cat(sprintf("max |gradient| at the optimum: %.3g\n", max(abs(g$grad))))
step <- as.numeric(V %*% g$grad)      # remaining Newton step H^{-1} g
cat(sprintf("largest gradient component: %s\n", g$parnames[which.max(abs(g$grad))]))
cat(sprintf("Newton step H^-1 g: max |step| / SE = %.3g (%s); predicted log-likelihood gain 0.5 g'H^-1 g = %.3g\n",
            max(abs(step) / se), g$parnames[which.max(abs(step) / se)], 0.5 * sum(g$grad * step)))
cat(sprintf("Hessian eigenvalues: min %.4g, max %.4g, condition number %.4g\n", min(ev), max(ev), max(ev) / min(ev)))
cat("correlation between log a_ij and b_ij, by transition:\n"); print(round(ab, 3))
cat("largest absolute correlations between any two estimates:\n")
print(data.frame(par1 = g$parnames[row(off)[top]], par2 = g$parnames[col(off)[top]], corr = round(off[top], 3)), row.names = FALSE)
cat("SE of log a_ij:\n"); print(setNames(round(se[p$type == "Base"], 3), tr))
cat("SE of b_ij (per year):\n"); print(setNames(signif(se[p$type == "Trend"], 3), tr))
idf <- rbind(data.frame(quantity = "singular", value = as.numeric(g$singular)),
             data.frame(quantity = c("max_abs_gradient", "max_newton_step_over_se", "predicted_loglik_gain"), value = c(max(abs(g$grad)), max(abs(step) / se), 0.5 * sum(g$grad * step))),
             data.frame(quantity = c("eigen_min", "eigen_max", "condition_number"), value = c(min(ev), max(ev), max(ev) / min(ev))),
             data.frame(quantity = paste0("corr_loga_b_", tr), value = ab),
             data.frame(quantity = "max_abs_corr_any", value = max(abs(off), na.rm = TRUE)))
write.csv(idf, file.path(root, "results", "gompertz_identifiability.csv"), row.names = FALSE)
sink()
