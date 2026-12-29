# Combines the outputs of survival_ci.R (Appendix C.10; Figure 5, Table C11): checks the point estimates
# against survival_age60.csv, reads the median survival from Stage 1 and its interval off the survival
# curve and its pointwise limits (where they cross 0.5), compares the simulation and delta-method
# intervals, and draws Figure 5. Runs without nhm.
# Output: results/survival_ci_table.csv, results/survival_ci_curves.csv,
#         results/M1_survival_{time,curve}_ci.{pdf,eps}, logs/survival_ci_aggregate.log
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
d <- file.path(root, "results", "survival_ci")
sink(file.path(root, "logs", "survival_ci_aggregate.log"), split = TRUE)
rd <- function(f) read.csv(file.path(d, f))
tab <- do.call(rbind, lapply(c(sprintf("task_%02d.csv", 1:20), "task_25.csv"), rd))
cur <- rbind(do.call(rbind, lapply(sprintf("task_%02d_curve.csv", 21:24), rd)),
             transform(rd("task_25_curve.csv"), delta_low = NA, delta_high = NA))
stopifnot(nrow(tab) == 80)
# Under M1 the Stage-5 expected years until death equals the Stage-5 sojourn time (1/lambda_56).
# sojourn.msm and efpt.msm draw separate samples, so the interval from sojourn.msm is used for both.
i_s <- with(tab, model == "M1" & quantity == "sojourn" & start == 5)
i_u <- with(tab, model == "M1" & quantity == "surv" & start == 5)
stopifnot(all(abs(tab$est[i_s] - tab$est[i_u]) < 1e-8))
cat(sprintf("M1 Stage 5: efpt.msm vs sojourn.msm interval limits differ by up to %.2f years; sojourn.msm interval used for both\n",
            max(abs(tab$low[i_u] - tab$low[i_s]), abs(tab$high[i_u] - tab$high[i_s]))))
tab[i_u, c("low", "high")] <- tab[i_s, c("low", "high")]

# 1. point estimates against survival_age60.csv
pt <- read.csv(file.path(root, "results", "survival_age60.csv"))
key <- with(pt, paste(model, profile, quantity))
k2  <- with(tab, paste(ifelse(model == "M1", "M1", "age-dependent (entry 60)"), profile, paste0(quantity, "_S", start)))
cat(sprintf("max |estimate - survival_age60.csv| = %.2g\n", max(abs(tab$est - pt$value[match(k2, key)]))))

# 2. medians from the curves
cross <- function(t, s) approx(rev(s), rev(t), xout = 0.5, ties = "ordered")$y   # s decreases in t
med <- do.call(rbind, lapply(split(cur, list(cur$model, cur$profile), drop = TRUE), function(c)
  data.frame(model = c$model[1], profile = c$profile[1], start = 1, quantity = "median_surv",
             est = cross(c$t, c$est), low = cross(c$t, c$low), high = cross(c$t, c$high),
             delta_low = if (all(is.na(c$delta_low))) NA else cross(c$t, c$delta_low),
             delta_high = if (all(is.na(c$delta_high))) NA else cross(c$t, c$delta_high))))
mp <- pt[pt$quantity == "median_surv_S1", ]
cat(sprintf("max |median - survival_age60.csv| = %.2g\n",
            max(abs(med$est - mp$value[match(paste(ifelse(med$model == "M1", "M1", "age-dependent (entry 60)"), med$profile),
                                             paste(mp$model, mp$profile))]))))
all <- rbind(tab, med)
write.csv(all, file.path(root, "results", "survival_ci_table.csv"), row.names = FALSE)
write.csv(cur, file.path(root, "results", "survival_ci_curves.csv"), row.names = FALSE)

# 3. simulation vs delta
cmp <- all[!is.na(all$delta_low), ]
cmp$rel_width <- (cmp$high - cmp$low) / (cmp$delta_high - cmp$delta_low)
cat("\nsimulation vs delta-method intervals (width ratio, and largest limit difference in years):\n")
print(aggregate(cbind(rel_width = cmp$rel_width,
                      max_limit_diff = pmax(abs(cmp$low - cmp$delta_low), abs(cmp$high - cmp$delta_high))),
                by = list(model = cmp$model, quantity = cmp$quantity), FUN = function(x) round(range(x), 3)))
cv <- cur[!is.na(cur$delta_low), ]
cat(sprintf("survival curves (age-dependent): max |sim - delta| limit = %.4f\n",
            max(abs(cv$low - cv$delta_low), abs(cv$high - cv$delta_high))))

cat("\n== Table (estimate [95% interval]) ==\n")
fmt <- function(r) sprintf("%.2f [%.2f, %.2f]", r$est, r$low, r$high)
all$txt <- fmt(all)
print(reshape(all[, c("model", "profile", "quantity", "start", "txt")], idvar = c("profile", "quantity", "start"),
              timevar = "model", direction = "wide"), row.names = FALSE)

# 4. Figure 5: (a) estimates with error bars; (b) one panel per profile with its pointwise band and the
#    other three profiles in grey.
prof_lab <- c("Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN")
cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7"); pchs <- c(16, 17, 15, 18)
m1s <- all[all$model == "M1" & all$quantity == "surv", ]
plot_a <- function() {
  par(mar = c(4.0, 4.0, 1.8, 1.2), mgp = c(2.2, 0.6, 0))
  off <- c(-0.24, -0.08, 0.08, 0.24)
  plot(NULL, xlim = c(0.6, 5.4), ylim = c(0, 45), xlab = "Starting CKD stage",
       ylab = "Expected years until death", main = "(a) Mean survival time", font.main = 1, cex.main = 1,
       xaxt = "n", las = 1)
  axis(1, at = 1:5, labels = 1:5)
  abline(v = 1.5:4.5, col = "grey90")
  for (p in 1:4) {
    r <- m1s[m1s$profile == prof_lab[p], ]; r <- r[order(r$start), ]; x <- r$start + off[p]
    arrows(x, r$low, x, r$high, angle = 90, code = 3, length = 0.015, col = cols[p], lwd = 1)
    points(x, r$est, col = cols[p], pch = pchs[p], cex = 0.9)
  }
  legend("bottomleft", legend = prof_lab, col = cols, pch = pchs, lty = 1, bty = "n", cex = 0.9)
}
plot_b <- function() {
  par(mfrow = c(2, 2), oma = c(3.2, 3.4, 1.8, 0.3), mar = c(0.6, 0.6, 1.5, 0.5), mgp = c(2, 0.45, 0), tcl = -0.3)
  for (p in 1:4) {
    plot(NULL, xlim = c(0, 50), ylim = c(0, 1), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    axis(1, at = seq(0, 50, 10), labels = FALSE)
    if (p >= 3) axis(1, at = c(0, 25, 50), tick = FALSE, cex.axis = 1.15)
    axis(2, at = seq(0, 1, 0.25), labels = if (p %% 2 == 1) c("0", "", "0.5", "", "1") else FALSE,
         las = 1, cex.axis = 1.15)
    abline(h = 0.5, lty = 3, col = "grey70")
    for (q in setdiff(1:4, p)) {
      c <- cur[cur$model == "M1" & cur$profile == prof_lab[q] & cur$t <= 50, ]
      lines(c$t, c$est, col = "grey75", lwd = 0.8)
    }
    c <- cur[cur$model == "M1" & cur$profile == prof_lab[p] & cur$t <= 50, ]
    polygon(c(c$t, rev(c$t)), c(c$low, rev(c$high)), col = adjustcolor(cols[p], alpha.f = 0.35), border = NA)
    lines(c$t, c$est, col = cols[p], lwd = 1.5)
    mtext(prof_lab[p], side = 3, line = 0.2, cex = 0.95, col = cols[p], font = 2)
  }
  mtext("Years since CKD Stage 1 diagnosis", side = 1, line = 2.1, outer = TRUE, cex = 1)
  mtext("Probability of being alive", side = 2, line = 2.2, outer = TRUE, cex = 1)
  mtext("(b) Survival probability from Stage 1", side = 3, line = 0.4, outer = TRUE, cex = 1)
}
for (dev in c("pdf", "eps")) {
  for (w in c("time", "curve")) {
    f <- file.path(root, "results", sprintf("M1_survival_%s_ci.%s", w, dev))
    if (dev == "pdf") pdf(f, width = 3.1, height = 3.5, pointsize = 9)
    else cairo_ps(f, width = 3.1, height = 3.5, pointsize = 9, fallback_resolution = 600)
    if (w == "time") plot_a() else plot_b()
    dev.off()
  }
}
cat("\nfigures written to results/M1_survival_{time,curve}_ci.{pdf,eps}\n")
sink()
