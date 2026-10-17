# ---------------------------------------------------------------------------
# Stratified observed-vs-expected transition check for the fitted homogeneous
# M1 model, by age, interval length, starting state, and covariate group.
#
# For every consecutive observation pair (s0 -> s1) separated by dt years, the
# fitted model gives P(dt | covariates)[s0, ]. Expected counts are the sum of
# those probabilities over the pairs in a stratum; observed counts are the
# realised outcomes. Outcomes are collapsed to three mutually exclusive,
# clinically meaningful categories:
#     stay        : s1 == s0
#     progression : s0 < s1 <= 5   (one or more forward stages)
#     death       : s1 == 6
# Backward outcomes have probability exactly 0 under the irreversible
# generator; the diagnosis panel contains no backward transitions, so they add no cell.
#
# Output: results/M1dx_gof_stratified_{age,interval,startstate,
#         covariate}.csv  and  M1dx_gof_stratified.log
# ---------------------------------------------------------------------------
suppressMessages(library(msm))

args       <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(sub("^--file=", "", args[grep("^--file=", args)]))
if (length(script_dir) == 0L || script_dir == "") script_dir <- "."
root     <- normalizePath(file.path(script_dir, ".."))
out_dir  <- file.path(root, "results")
panel    <- Sys.getenv("PANEL_FILE", unset = file.path(root, "data_processed", "ckd_panel_dx_nothin.csv"))
prefix   <- Sys.getenv("GOF_PREFIX", unset = "M1dx_gof_stratified")

sink(file.path(out_dir, paste0(prefix, ".log")), split = TRUE)
cat("Stratified observed-vs-expected transition check (homogeneous M1)\n")
cat("=================================================================\n\n")

model_rds <- Sys.getenv("MODEL_RDS", unset = file.path(out_dir, "M1dx_msm_hom.rds"))
x   <- readRDS(model_rds)
dat <- read.csv(panel, stringsAsFactors = FALSE)
dat <- dat[order(dat$patient_id, dat$age), ]
cat(sprintf("Panel: %d rows, %d patients\n", nrow(dat), length(unique(dat$patient_id))))

# ── Build consecutive observation pairs ────────────────────────────────────
n    <- nrow(dat)
keep <- dat$patient_id[-n] == dat$patient_id[-1]
prs  <- data.frame(
  age0 = dat$age[-n][keep],
  s0   = dat$state[-n][keep],
  s1   = dat$state[-1][keep],
  dt   = dat$age[-1][keep] - dat$age[-n][keep],
  sex  = dat$sex[-n][keep],
  htn  = dat$htn_baseline[-n][keep]
)
prs <- prs[prs$dt > 0, ]
cat(sprintf("Consecutive observation pairs: %d\n", nrow(prs)))
cat(sprintf("  observed outcomes: stay %d, progression %d, death %d\n\n",
            sum(prs$s1 == prs$s0),
            sum(prs$s1 > prs$s0 & prs$s1 <= 5),
            sum(prs$s1 == 6)))

# ── Model-expected outcome probabilities for every pair ────────────────────
# Only 4 covariate patterns and ~1.5k distinct dt values, so memoise P(dt).
prs$dtr <- round(prs$dt, 4)
prs$E_stay <- prs$E_prog <- prs$E_death <- NA_real_

for (sx in c(0, 1)) for (ht in c(0, 1)) {
  idx <- which(prs$sex == sx & prs$htn == ht)
  if (!length(idx)) next
  Q  <- qmatrix.msm(x, covariates = list(sex = sx, htn_baseline = ht), ci = "none")
  Q  <- matrix(as.numeric(Q), nrow = nrow(Q))
  ud <- sort(unique(prs$dtr[idx]))
  # P[[k]] is the transition matrix at ud[k]
  Plist <- lapply(ud, function(d) MatrixExp(Q * d))
  pos   <- match(prs$dtr[idx], ud)
  s0v   <- prs$s0[idx]
  prs$E_stay[idx]  <- vapply(seq_along(idx), function(i) Plist[[pos[i]]][s0v[i], s0v[i]], 0)
  prs$E_death[idx] <- vapply(seq_along(idx), function(i) Plist[[pos[i]]][s0v[i], 6],      0)
  prs$E_prog[idx]  <- vapply(seq_along(idx), function(i) {
    s <- s0v[i]; if (s >= 5) 0 else sum(Plist[[pos[i]]][s, (s + 1):5])
  }, 0)
  cat(sprintf("  covariate pattern sex=%d htn=%d: %d pairs, %d distinct dt\n",
              sx, ht, length(idx), length(ud)))
}

prs$O_stay  <- as.integer(prs$s1 == prs$s0)
prs$O_prog  <- as.integer(prs$s1 > prs$s0 & prs$s1 <= 5)
prs$O_death <- as.integer(prs$s1 == 6)

# ── Aggregate O vs E by stratum ────────────────────────────────────────────
summarise_by <- function(g) {
  agg <- function(v) tapply(v, g, sum)
  out <- data.frame(
    stratum  = names(agg(prs$O_stay)),
    n_pairs  = as.integer(tapply(rep(1L, nrow(prs)), g, sum)),
    O_stay   = as.integer(agg(prs$O_stay)),   E_stay  = agg(prs$E_stay),
    O_prog   = as.integer(agg(prs$O_prog)),   E_prog  = agg(prs$E_prog),
    O_death  = as.integer(agg(prs$O_death)),  E_death = agg(prs$E_death),
    row.names = NULL, stringsAsFactors = FALSE
  )
  for (k in c("stay", "prog", "death")) {
    O <- out[[paste0("O_", k)]]; E <- out[[paste0("E_", k)]]
    out[[paste0("resid_", k)]] <- ifelse(E > 0, (O - E) / sqrt(E), NA_real_)
  }
  # per-stratum summed Pearson contribution over the three outcome cells
  out$chisq_contrib <- rowSums(cbind(out$resid_stay, out$resid_prog, out$resid_death)^2,
                               na.rm = TRUE)
  out
}

show <- function(df, title) {
  cat("\n\n=== ", title, " ===\n", sep = "")
  p <- df
  for (cc in grep("^E_", names(p))) p[[cc]] <- round(p[[cc]], 1)
  for (cc in grep("^resid_|chisq", names(p))) p[[cc]] <- round(p[[cc]], 2)
  print(p, row.names = FALSE)
}

age_band <- cut(prs$age0, breaks = c(-Inf, 50, 60, 70, 80, Inf),
                labels = c("<50", "50-59", "60-69", "70-79", ">=80"), right = FALSE)
int_band <- cut(prs$dt, breaks = c(0, 0.4, 0.5, 0.6, 1.0, Inf),
                labels = c("<0.4", "0.4-0.5", "0.5-0.6", "0.6-1.0", ">1.0"), right = FALSE)
start_st <- factor(prs$s0, levels = 1:5, labels = paste("Stage", 1:5))
cov_grp  <- factor(paste0(ifelse(prs$sex == 1, "Male", "Female"), ", ",
                          ifelse(prs$htn == 1, "HTN", "no HTN")),
                   levels = c("Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN"))

res_age   <- summarise_by(age_band)
res_int   <- summarise_by(int_band)
res_start <- summarise_by(start_st)
res_cov   <- summarise_by(cov_grp)

show(res_age,   "By age at the start of the interval")
show(res_int,   "By interval length dt (years)")
show(res_start, "By starting state")
show(res_cov,   "By covariate group")

write.csv(res_age,   file.path(out_dir, paste0(prefix, "_age.csv")),        row.names = FALSE)
write.csv(res_int,   file.path(out_dir, paste0(prefix, "_interval.csv")),   row.names = FALSE)
write.csv(res_start, file.path(out_dir, paste0(prefix, "_startstate.csv")), row.names = FALSE)
write.csv(res_cov,   file.path(out_dir, paste0(prefix, "_covariate.csv")),  row.names = FALSE)

cat("\n\nOverall observed vs expected:\n")
cat(sprintf("  stay:        O = %8d   E = %10.1f   resid = %8.1f\n",
            sum(prs$O_stay),  sum(prs$E_stay),  (sum(prs$O_stay)  - sum(prs$E_stay))  / sqrt(sum(prs$E_stay))))
cat(sprintf("  progression: O = %8d   E = %10.1f   resid = %8.1f\n",
            sum(prs$O_prog),  sum(prs$E_prog),  (sum(prs$O_prog)  - sum(prs$E_prog))  / sqrt(sum(prs$E_prog))))
cat(sprintf("  death:       O = %8d   E = %10.1f   resid = %8.1f\n",
            sum(prs$O_death), sum(prs$E_death), (sum(prs$O_death) - sum(prs$E_death)) / sqrt(sum(prs$E_death))))
cat("\nSaved: M1dx_gof_stratified_{age,interval,startstate,covariate}.csv\n")

sink()
