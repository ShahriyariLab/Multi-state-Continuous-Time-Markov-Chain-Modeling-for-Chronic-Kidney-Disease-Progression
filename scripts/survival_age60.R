# Sojourn times, expected years until death and median survival from Stage 1 for entry into a stage
# at age 60, under the age-dependent model (nhm) and under M1 (msm) (Appendix C.9, Table C11).
#   nhm: state_life_expectancy(), state_occupation_probability.nhm()
#   msm: sojourn.msm(), efpt.msm(), pmatrix.msm()
# The integration runs from age 60 to 60 + HORIZON on NPT grid points; the median survival is read off
# the survival curve by linear interpolation. Point estimates only (intervals: survival_ci.R).
# Grid and truncation checks: NPT=6001 OUT_TAG=_npt6001; HORIZON=200 NPT=4001 OUT_TAG=_h200.
# Output: results/survival_age60<tag>.csv, results/survival_age60_curve_stage1<tag>.csv,
#         logs/survival_age60<tag>.log
suppressPackageStartupMessages({library(msm); library(nhm)})
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
fit_dir <- Sys.getenv("FIT_DIR", file.path(root, "results"))
npt     <- as.integer(Sys.getenv("NPT", "3001"))
horizon <- as.numeric(Sys.getenv("HORIZON", "150"))
tag     <- Sys.getenv("OUT_TAG", "")
dir.create(file.path(root, "results"), showWarnings = FALSE); dir.create(file.path(root, "logs"), showWarnings = FALSE)
sink(file.path(root, "logs", paste0("survival_age60", tag, ".log")), split = TRUE)
cat(sprintf("npt = %d\nhorizon = %g\n", npt, horizon))
cat(sprintf("R %s | msm %s | nhm %s | fits from %s\n", getRversion(), packageVersion("msm"),
            packageVersion("nhm"), normalizePath(fit_dir)))
gf <- readRDS(file.path(fit_dir, "Mgompertz_nhm.rds"))
m1 <- readRDS(file.path(fit_dir, "M1dx_msm_hom.rds"))

age0 <- 60
grid <- seq(0, 80, by = 0.05)                  # years after age 60, for the Stage-1 survival curve
# nhm 0.1.2: state_life_expectancy() uses an object `times` before defining it, so it must exist in the
# global environment. Setting it to the end of the integration grid gives the intended value.
times <- age0 + horizon
prof <- data.frame(sex = c(0, 1, 0, 1), htn = c(0, 0, 1, 1),
                   label = c("Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN"))
e <- function(i) replace(numeric(6), i, 1)
median_from <- function(u, s) approx(rev(s), rev(u), xout = 0.5, ties = "ordered")$y   # s decreases in u

rows <- list(); curves <- list()
for (r in seq_len(nrow(prof))) {
  cv <- c(prof$sex[r], prof$htn[r]); lab <- prof$label[r]
  # age-dependent model, entry at age 60
  le <- lapply(1:5, function(i) state_life_expectancy(gf, covvalue = cv, tstart = age0, tmax = age0 + horizon,
                                                       initp = e(i), npt = npt, ci = FALSE)$est)
  soj_g  <- sapply(1:5, function(i) le[[i]][i])          # time in the entry state = sojourn time
  surv_g <- sapply(1:5, function(i) sum(le[[i]][1:5]))   # time alive = expected years until death
  occ <- state_occupation_probability.nhm(gf, covvalue = cv, time0 = age0, times = age0 + grid,
                                          initp = e(1), ci = FALSE)$ests
  s_g <- 1 - occ[, 6]
  # M1
  cl <- list(sex = prof$sex[r], htn_baseline = prof$htn[r])
  soj_1  <- sojourn.msm(m1, covariates = cl, ci = "none")$estimates
  surv_1 <- as.numeric(efpt.msm(m1, tostate = 6, covariates = cl, ci = "none"))[1:5]
  s_1 <- sapply(grid, function(t) 1 - pmatrix.msm(m1, t = t, covariates = cl, ci = "none")[1, 6])
  q <- c(paste0("sojourn_S", 1:5), paste0("surv_S", 1:5), "median_surv_S1")
  rows[[r]] <- rbind(data.frame(profile = lab, model = "M1", quantity = q,
                                value = c(soj_1, surv_1, median_from(grid, s_1))),
                     data.frame(profile = lab, model = "age-dependent (entry 60)", quantity = q,
                                value = c(soj_g, surv_g, median_from(grid, s_g))))
  curves[[r]] <- data.frame(profile = lab, years_after_60 = grid, M1 = s_1, age_dependent = s_g)
}
res <- do.call(rbind, rows)
write.csv(res, file.path(root, "results", paste0("survival_age60", tag, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, curves), file.path(root, "results", paste0("survival_age60_curve_stage1", tag, ".csv")), row.names = FALSE)
w <- reshape(res, idvar = c("profile", "quantity"), timevar = "model", direction = "wide")
names(w) <- sub("^value\\.", "", names(w)); w[, 3:4] <- round(w[, 3:4], 3)
print(w[order(w$quantity, w$profile), ], row.names = FALSE)
sink()
