# check_B_oe_transitions.R
# ─────────────────────────────────────────────────────────────────────────────
# Check B: observed-versus-expected stage transitions over consecutive eGFR
# pairs in two clinical cohorts. The external state labels use oscillation-first
# singleton smoothing followed by cummax for unresolved reversals. No visits
# are removed by a six-month thinning rule. Under the Synthea-trained models with NO
# parameter re-estimated: the homogeneous M1 and the age-dependent (Gompertz) extension
# fitted with nhm. Source of the external observed-versus-expected tables (Section 4.6).
#
# GOMPERTZ PREDICTIONS. The rates depend on age, so P(a0, a0 + dt) for a pair starting at
# age a0 is the product of exp(Q(a) h) over substeps of at most H = 0.05 yr, with Q at each
# substep's midpoint age (as in prevalence_gompertz.R).
#
# ERROR SUMMARIES. For each cohort, model and hypertension profile, RMSE and MAE of
# expected minus observed counts over the nine informative cells (from stages 1-3 to the
# same or a later stage within 1-4; the from-4 row is vacuous, see below).
#
# WHY PAIRS AND NOT PREVALENCE ON AN AGE AXIS.  The external cohorts have a median
# measurement window of 2.05 yr (MASTERPLAN) and 2.00 yr (NephroTest), well under the 5-yr
# spacing of the manuscript's age grid, so on an age axis each patient would contribute to
# at most one target age. Under M1, P(tau, t) = exp(V (t-tau)) depends only on the elapsed
# interval; under the Gompertz model it also depends on the age at the first record.
#
# WHY STAGES 1-4 AND RENORMALISED.  MASTERPLAN's eGFR is truncated at 15 and
# NephroTest contributes 2 rows below it, so stage 5 is essentially unobservable
# in the panels, and neither cohort records death in a form the panel can carry.
# Conditioning on being in stages 1-4 makes the two arms comparable and tests
# the part the data can speak to.  See the note above oe_table() for why this
# is the correct conditioning and what it costs (the from-4 row is vacuous;
# 4->5 is not tested).
#
# HYPERTENSION.  Neither cohort records it, and the Synthea model carries 9
# hypertension coefficients.  Every quantity is therefore reported as a band
# between htn = 0 and htn = 1 rather than at one assumed value.
#
# Inputs : results/M1dx_msm_hom.rds, results/Mgompertz_nhm.rds (scripts/nhm_gompertz.R)
#          external_validation/data/{masterplan,nephrotest}_panel_ext.csv
# Outputs: external_validation/results/check_B_oe_transitions.log
#          external_validation/results/ext_oe_transitions.csv
#          external_validation/results/ext_oe_errors.csv
# ─────────────────────────────────────────────────────────────────────────────
suppressPackageStartupMessages(library(msm))

script_dir <- tryCatch(
  normalizePath(dirname(sub("--file=", "", commandArgs()[grep("--file=", commandArgs())]))),
  error = function(e) getwd()
)
root     <- normalizePath(file.path(script_dir, "..", ".."))
data_dir <- Sys.getenv("EXTERNAL_DATA_DIR", file.path(root, "external_validation", "data"))
out_dir  <- file.path(root, "external_validation", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out_dir, "check_B_oe_transitions.log"), split = TRUE)

cat("Check B: observed versus expected transitions under the Synthea-trained M1\n")
cat("===========================================================================\n")
cat("External labels: oscillation-first A-B-A correction, then cummax; no thinning\n")

m1 <- readRDS(file.path(root, "results", "M1dx_msm_hom.rds"))
cat(sprintf("M1 (all visits)   -2logL on Synthea = %.1f\n", m1$minus2loglik))
source(file.path(root, "scripts", "gompertz_rates.R"))
gfit <- readRDS(file.path(root, "results", "Mgompertz_nhm.rds"))
cf_g <- gompertz_coef(gfit)
cat(sprintf("Gompertz (nhm)    -2logL on Synthea = %.1f\n", 2 * gfit$value))

# ── Transition probabilities for one pair ────────────────────────────────────
Q_of <- function(m, sex, htn)
  qmatrix.msm(m, covariates = list(sex = sex, htn_baseline = htn), ci = "none")
H <- 0.05
P_m1 <- function(a0, dt, sex, htn) MatrixExp(Q_of(m1, sex, htn) * dt)
P_gompertz <- function(a0, dt, sex, htn) {
  n <- max(1L, as.integer(ceiling(dt / H - 1e-12))); h <- dt / n
  P <- diag(6)
  for (j in seq_len(n)) P <- P %*% MatrixExp(gompertz_Q(cf_g, a0 + (j - 0.5) * h, sex, htn) * h)
  P
}
MODELS <- list(M1 = P_m1, Gompertz = P_gompertz)

COHORTS <- c("masterplan", "nephrotest")
LABEL   <- c(masterplan = "MASTERPLAN (NL, n=502)", nephrotest = "NephroTest (FR, n=398)")

panels <- lapply(COHORTS, function(k)
  read.csv(file.path(data_dir, paste0(k, "_panel_ext.csv")), stringsAsFactors = FALSE))
names(panels) <- COHORTS
required <- c("patient_id", "age", "t_fu", "state", "state_raw", "state_local", "sex")
for (k in COHORTS) {
  missing <- setdiff(required, names(panels[[k]]))
  if (length(missing)) stop(k, " panel missing columns: ", paste(missing, collapse = ", "))
  if (any(!panels[[k]]$state %in% 1:5)) stop(k, " panel contains states outside 1-5")
  if (any(!is.finite(panels[[k]]$t_fu)) || any(!is.finite(panels[[k]]$age)))
    stop(k, " panel contains non-finite time/age")
}

# ═════════════════════════════════════════════════════════════════════════════
# B. Observed versus expected transitions, conditional on being observable
# ═════════════════════════════════════════════════════════════════════════════
pairs_of <- function(pan) {
  d <- pan[order(pan$patient_id, pan$t_fu), ]
  n <- nrow(d); k <- d$patient_id[-n] == d$patient_id[-1]
  p <- data.frame(s0 = d$state[-n][k], s1 = d$state[-1][k],
                  dt = d$t_fu[-1][k] - d$t_fu[-n][k], age0 = d$age[-n][k], sex = d$sex[-n][k],
                  dx = d$dx[-n][k], patient_id = d$patient_id[-n][k])
  p[p$dt > 0, ]
}

# NORMALISATION.  The expected row is conditioned on the pair being OBSERVABLE,
# i.e. on states 1-4, not on survival alone.  MASTERPLAN's eGFR is truncated at
# 15 and only 3 of its 56 CKD5 events fall inside the measurement window (median
# event time 3.22 yr against a 2.05 yr window), so a patient who reaches stage 5
# leaves the panel rather than being recorded there: the existence of a pair
# already implies the patient had not reached stage 5. Dividing by P[s0, 1:5]
# instead would charge the model for probability mass on an outcome the data
# cannot express. The stage-5 and death channels are not tested here (see the
# note at the top of the file).
oe_table <- function(prs, Pfun, htn, nmax = 4L) {
  O <- E <- matrix(0, 4, 5, dimnames = list(paste0("from", 1:4), paste0("to", 1:5)))
  for (i in seq_len(nrow(prs))) {
    P    <- Pfun(prs$age0[i], prs$dt[i], prs$sex[i], htn)
    obs  <- P[prs$s0[i], 1:nmax] / sum(P[prs$s0[i], 1:nmax])   # observable only
    E[prs$s0[i], seq_len(nmax)] <- E[prs$s0[i], seq_len(nmax)] + obs
    O[prs$s0[i], prs$s1[i]] <- O[prs$s0[i], prs$s1[i]] + 1
  }
  list(O = O, E = E)
}

cat("\n\nB. OBSERVED VERSUS EXPECTED TRANSITIONS\n")
cat("   expected conditioned on the pair being observable (states 1-4);\n")
cat("   see the note above oe_table() for why.\n")
cat("   NOTE: the from4 row is VACUOUS under this conditioning -- from stage 4\n")
cat("   the only destination inside 1-4 is stage 4 itself, so expected equals\n")
cat("   observed by construction. Check B carries NO information about 4->5.\n")
cat("==================================================================\n")
oe_out <- list(); prs_all <- list()
for (k in COHORTS) {
  prs <- pairs_of(panels[[k]])
  # A pair whose destination lies outside the observable set cannot be scored
  # under the 1-4 conditioning. MASTERPLAN's eGFR truncation at 15 means it has
  # none; NephroTest has two. They are dropped and counted, not given a
  # log(0) contribution.
  n_drop <- sum(prs$s1 > 4L)
  if (n_drop > 0) cat(sprintf("\n  [%s: %d of %d pairs end in stage 5 and are dropped]\n",
                              k, n_drop, nrow(prs)))
  prs <- prs[prs$s1 <= 4L, ]
  prs_all[[k]] <- prs
  cat(sprintf("\n%s  --  %d pairs, dt median %.2f yr\n",
              LABEL[[k]], nrow(prs), median(prs$dt)))
  for (mod in names(MODELS)) for (htn in c(0, 1)) {
    r <- oe_table(prs, MODELS[[mod]], htn)
    cat(sprintf("\n  %s, htn = %d\n", mod, htn))
    cat("    observed:\n"); print(r$O)
    cat("    expected:\n"); print(round(r$E, 1))
    res <- (r$O - r$E) / sqrt(pmax(r$E, 1e-9))
    res[r$E < 1e-9] <- NA
    cat("    residual (O-E)/sqrt(E):\n"); print(round(res, 1))
    cat(sprintf("    TOTAL: observed %d pairs, expected %.6f pairs\n",
                sum(r$O), sum(r$E)))
    df <- expand.grid(from = 1:4, to = 1:5)
    df$observed <- as.vector(r$O); df$expected <- as.vector(r$E)
    df$residual <- as.vector(res); df$cohort <- k; df$model <- mod; df$htn <- htn
    oe_out[[paste(k, mod, htn)]] <- df[!(df$from > df$to), ]
  }
}
oe <- do.call(rbind, oe_out)
write.csv(oe, file.path(out_dir, "ext_oe_transitions.csv"), row.names = FALSE)

# Error summaries over the nine informative cells (from 1-3, to <= 4).
cells <- oe[oe$from <= 3 & oe$to <= 4, ]
err <- do.call(rbind, lapply(split(cells, list(cells$cohort, cells$model, cells$htn)), function(d) {
  e <- d$expected - d$observed
  data.frame(cohort = d$cohort[1], model = d$model[1], htn = d$htn[1], n_cells = nrow(d),
             RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)))
}))
err <- err[order(err$cohort, err$model, err$htn), ]
cat("\nRMSE and MAE of expected minus observed counts over the nine informative cells:\n")
print(err, row.names = FALSE, digits = 4)
write.csv(err, file.path(out_dir, "ext_oe_errors.csv"), row.names = FALSE)


cat("\nWrote ext_oe_transitions.csv\n")
sink()
