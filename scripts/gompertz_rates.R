# gompertz_rates.R -- transition rates of the nhm Gompertz fit (results/Mgompertz_nhm.rds),
# sourced by prevalence_gompertz.R and diag_gompertz_gof.R.
#   lambda_ij(t; z) = exp(base_ij + trend_ij * (t - 60) + beta_sex_ij * sex + beta_htn_ij * htn)
# Transitions are in the order 1->2, 1->6, 2->3, 2->6, 3->4, 3->6, 4->5, 4->6, 5->6.
gompertz_arcs <- rbind(c(1, 2), c(1, 6), c(2, 3), c(2, 6), c(3, 4), c(3, 6), c(4, 5), c(4, 6), c(5, 6))

gompertz_coef <- function(fit) {
  pn <- fit$parnames
  pick <- function(pattern) {
    ix <- grep(pattern, pn)
    stopifnot(length(ix) == 9)
    fit$par[ix]
  }
  list(base = pick("^Base"), trend = pick("^Trend"),
       sex = pick("^Covariate: sex"), htn = pick("^Covariate: htn_baseline"))
}

# n x 9 matrix of rates for vectors of age, sex and htn_baseline.
gompertz_rates <- function(cf, age, sex, htn) {
  eta <- outer(rep(1, length(age)), cf$base) + outer(age - 60, cf$trend) +
         outer(sex, cf$sex) + outer(htn, cf$htn)
  exp(eta)
}

# 6 x 6 generator matrix at one age.
gompertz_Q <- function(cf, age, sex, htn) {
  Q <- matrix(0, 6, 6)
  Q[gompertz_arcs] <- gompertz_rates(cf, age, sex, htn)
  diag(Q) <- -rowSums(Q)
  Q
}
