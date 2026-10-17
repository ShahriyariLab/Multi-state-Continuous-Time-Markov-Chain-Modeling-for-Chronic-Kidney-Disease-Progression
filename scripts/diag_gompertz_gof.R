# Stratified GOF for the full Gompertz model fitted with nhm (nhm_gompertz.R).
# Each pair's transition probability P(age0, age0 + dt) is computed by splitting the interval into
# n = ceiling(dt / H) equal substeps (H = 0.02 yr) and propagating the starting state through
# exp(Q(a) * dt / n) with Q evaluated at each substep's midpoint age a, by vectorized
# uniformization. This approximates the forward-equation solution used by nhm; the check at the
# end requires the reconstructed -2 log-likelihood to match the nhm fit.
suppressPackageStartupMessages(library(msm))
script_dir <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))))
root <- dirname(script_dir)
out <- file.path(root, 'results')
panel <- Sys.getenv('PANEL_FILE', file.path(root, 'data_processed', 'ckd_panel_dx_nothin.csv'))
model <- Sys.getenv('MODEL_RDS', file.path(out, 'Mgompertz_nhm.rds'))
H <- 0.02
prefix <- Sys.getenv('GOF_PREFIX', 'Mgompertz_gof')
output <- function(suffix) file.path(out, paste0(prefix, suffix))
sink(output('.log'), split = TRUE)
t0 <- Sys.time()
x <- readRDS(model)
if (x$singular || min(eigen(x$hess, symmetric = TRUE, only.values = TRUE)$values) <= 0)
  stop('Non-positive definite Hessian: do not interpret this fit')
source(file.path(script_dir, 'gompertz_rates.R'))
cf <- gompertz_coef(x)
cat('Full Gompertz GOF (nhm fit): substeps of at most', H, 'yr with midpoint ages\n')
cat('Panel:', panel, '\nModel:', model, '\n')
dat <- read.csv(panel)
dat <- dat[order(dat$patient_id, dat$age), ]
n <- nrow(dat)
i <- which(dat$patient_id[-n] == dat$patient_id[-1])
p <- data.frame(age0 = dat$age[i], dt = dat$age[i + 1] - dat$age[i],
                s0 = dat$state[i], s1 = dat$state[i + 1],
                sex = dat$sex[i], htn = dat$htn_baseline[i])
p <- p[p$dt > 0, ]
cat('Patients:', length(unique(dat$patient_id)), '| pairs:', nrow(p), '\n')
rm(dat); invisible(gc())

# One substep: rows of v propagated through exp(Q * tau), Q from `rates` (n x 9), by uniformization.
propagate <- function(v, rates, tau, tol = 1e-13) {
  prog <- cbind(rates[, c(1, 3, 5, 7), drop = FALSE], 0)
  death <- rates[, c(2, 4, 6, 8, 9), drop = FALSE]
  exit_rates <- prog + death
  nu <- apply(exit_rates, 1, max)
  mu <- nu * tau
  stopifnot(all(is.finite(mu)), max(mu) < 500)
  stay <- 1 - exit_rates / nu
  prog <- prog / nu; death <- death / nu
  weight <- exp(-mu)
  ans <- v * weight
  k <- 0L
  while (max(ppois(k, mu, lower.tail = FALSE)) > tol) {
    nextv <- matrix(0, nrow(v), 6)
    nextv[, 1:5] <- v[, 1:5, drop = FALSE] * stay
    nextv[, 2:5] <- nextv[, 2:5, drop = FALSE] + v[, 1:4, drop = FALSE] * prog[, 1:4, drop = FALSE]
    nextv[, 6] <- v[, 6] + rowSums(v[, 1:5, drop = FALSE] * death)
    v <- nextv; k <- k + 1L
    weight <- weight * mu / k
    ans <- ans + v * weight
    if (k > 2000) stop('Uniformization failed to reach tolerance')
  }
  ans
}

# Row s0 of P(age0, age0 + dt) for each pair, with substeps of at most h years.
predict_rows <- function(d, h = H) {
  nsub <- pmax(1L, as.integer(ceiling(d$dt / h - 1e-12)))
  tau <- d$dt / nsub
  v <- matrix(0, nrow(d), 6)
  v[cbind(seq_len(nrow(d)), d$s0)] <- 1
  for (j in seq_len(max(nsub))) {
    a <- which(nsub >= j)
    r <- gompertz_rates(cf, d$age0[a] + (j - 0.5) * tau[a], d$sex[a], d$htn[a])
    v[a, ] <- propagate(v[a, , drop = FALSE], r, tau[a])
  }
  stopifnot(max(abs(rowSums(v) - 1)) < 1e-10, min(v) >= -1e-14)
  v
}

# Checks on a sample of pairs: (1) uniformization against matrix exponentials with the same
# substeps; (2) substep H against H / 5.
set.seed(20260926)
check <- unique(c(sample.int(nrow(p), min(200, nrow(p))),
                  which.max(p$dt), which.min(p$age0), which.max(p$age0)))
fast <- predict_rows(p[check, ])
reference <- t(vapply(check, function(i) {
  n <- max(1L, as.integer(ceiling(p$dt[i] / H - 1e-12))); tau <- p$dt[i] / n
  P <- diag(6)
  for (j in seq_len(n))
    P <- P %*% MatrixExp(gompertz_Q(cf, p$age0[i] + (j - 0.5) * tau, p$sex[i], p$htn[i]) * tau)
  P[p$s0[i], ]
}, numeric(6)))
error <- max(abs(fast - reference))
cat('Uniformization vs matrix exponential:', length(check), 'pairs; max absolute error =', error, '\n')
stopifnot(error < 1e-9)
fine <- predict_rows(p[check, ], h = H / 5)
cat('Substep', H, 'vs', H / 5, 'yr: max absolute difference =', max(abs(fast - fine)), '\n')
if (Sys.getenv('VALIDATE_ONLY', '0') == '1') { sink(); quit(save='no') }

E <- matrix(NA_real_, nrow(p), 6)
for (lo in seq.int(1L, nrow(p), by=50000L)) {
  idx <- lo:min(lo+49999L, nrow(p))
  E[idx, ] <- predict_rows(p[idx, ])
  if (lo == 1 || lo %% 500000 == 1) cat('Scored', max(idx), '/', nrow(p), 'pairs\n')
}
p$O_stay <- as.integer(p$s1 == p$s0)
p$O_prog <- as.integer(p$s1 > p$s0 & p$s1 <= 5)
p$O_death <- as.integer(p$s1 == 6)
p$E_stay <- E[cbind(seq_len(nrow(p)), p$s0)]
p$E_death <- E[,6]
p$E_prog <- 1 - p$E_stay - p$E_death
summarise <- function(group) {
  totals <- aggregate(p[c('O_stay','E_stay','O_prog','E_prog','O_death','E_death')], list(stratum=group), sum)
  counts <- aggregate(rep(1L,nrow(p)), list(stratum=group), sum)
  totals$n_pairs <- counts$x[match(totals$stratum,counts$stratum)]
  for (k in c('stay','prog','death')) {
    obs <- totals[[paste0('O_',k)]]; expected <- totals[[paste0('E_',k)]]
    totals[[paste0('resid_',k)]] <- ifelse(expected > 1e-10, (obs-expected)/sqrt(expected), NA_real_)
  }
  totals
}
# Appendix table of the Gompertz comparison: by age at the first record and by interval length
groups <- list(
  age=cut(p$age0,c(-Inf,50,60,70,80,Inf),right=FALSE,labels=c('<50','50-59','60-69','70-79','>=80')),
  interval=cut(p$dt,c(0,.4,.5,.6,1,Inf),right=FALSE,labels=c('<0.4','0.4-0.5','0.5-0.6','0.6-1.0','>1.0')))
for (g in names(groups)) {
  tab <- summarise(groups[[g]])
  cat('\nBy',g,'\n'); print(tab,row.names=FALSE,digits=6)
  hom_prefix <- Sys.getenv('HOM_GOF_PREFIX', 'M1dx_gof_stratified')
  hom_file <- file.path(out,paste0(hom_prefix,'_',g,'.csv'))
  if (file.exists(hom_file)) {
    hom <- read.csv(hom_file)
    hom <- hom[match(as.character(tab$stratum),hom$stratum), ]
    if (all(!is.na(hom$stratum)) && all(hom$n_pairs == tab$n_pairs) &&
        all(hom$O_prog == tab$O_prog) && all(hom$O_death == tab$O_death)) {
      comparison <- data.frame(stratum=tab$stratum, n_pairs=tab$n_pairs,
        O_prog=tab$O_prog, E_prog_hom=hom$E_prog, E_prog_gompertz=tab$E_prog,
        resid_prog_hom=hom$resid_prog, resid_prog_gompertz=tab$resid_prog,
        O_death=tab$O_death, E_death_hom=hom$E_death, E_death_gompertz=tab$E_death,
        resid_death_hom=hom$resid_death, resid_death_gompertz=tab$resid_death)
      write.csv(comparison,output(paste0('_vs_hom_',g,'.csv')),row.names=FALSE)
    }
  }
}
# This sum checks alignment with the actual fitted likelihood, beyond numerical tests.
ll <- sum(log(E[cbind(seq_len(nrow(p)),p$s1)]))
delta <- -2*ll-2*x$value
cat('\nReconstructed -2logL:',-2*ll,'| nhm fit:',2*x$value,'| difference:',delta,'\n')
stopifnot(abs(delta)<0.5)
cat('Residuals are descriptive diagnostics, not independent-cell significance tests.\n')
cat('Elapsed minutes:',as.numeric(difftime(Sys.time(),t0,units='mins')),'\n')
sink()
