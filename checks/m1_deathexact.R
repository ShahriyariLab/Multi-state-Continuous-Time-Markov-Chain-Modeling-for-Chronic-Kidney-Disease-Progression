# m1_deathexact.R -- check: refit M1 with deathexact = 6 (death at the
# recorded date treated as an exact time) and compare with results/M1dx_msm_hom.rds,
# which treats the death row as an ordinary state observation.
# Run from the repository root: Rscript checks/m1_deathexact.R  (~several minutes)
# Output: checks/m1_deathexact_compare.csv
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
dat <- read.csv(file.path(root, "data_processed", "ckd_panel_dx_nothin.csv"))
dat <- dat[order(dat$patient_id, dat$age), ]
V_init <- rbind(c(0,.05,0,0,0,.005),c(0,0,.05,0,0,.005),c(0,0,0,.05,0,.005),
                c(0,0,0,0,.05,.005),c(0,0,0,0,0,.05),c(0,0,0,0,0,0))
t0 <- Sys.time()
m <- msm(state ~ age, subject = patient_id, data = dat, qmatrix = V_init,
         covariates = ~ sex + htn_baseline, gen.inits = TRUE, deathexact = 6,
         control = list(fnscale = 4000, maxit = 3000, reltol = 1e-8))
cat("minutes:", as.numeric(difftime(Sys.time(), t0, units="mins")),
    " conv:", m$opt$convergence, " foundse:", m$foundse, "\n")
m0 <- readRDS(file.path(root, "results", "M1dx_msm_hom.rds"))
idx <- rbind(c(1,2),c(1,6),c(2,3),c(2,6),c(3,4),c(3,6),c(4,5),c(4,6),c(5,6))
tr <- apply(idx,1,paste,collapse="->")
get <- function(x){ q <- qmatrix.msm(x, covariates=list(sex=0,htn_baseline=0))
  h <- hazard.msm(x)
  rbind(data.frame(par=paste0("a_",tr), est=q$estimates[idx], L=q$L[idx], U=q$U[idx]),
        data.frame(par=paste0("HRsex_",tr), est=h$sex[,"HR"], L=h$sex[,"L"], U=h$sex[,"U"]),
        data.frame(par=paste0("HRhtn_",tr), est=h$htn_baseline[,"HR"], L=h$htn_baseline[,"L"], U=h$htn_baseline[,"U"])) }
a <- get(m0); b <- get(m)
out <- data.frame(par=a$par, old=a$est, new=b$est, rel_change_pct=100*(b$est/a$est-1),
                  old_L=a$L, old_U=a$U, new_L=b$L, new_U=b$U)
hr <- grepl("^HR", out$par)
out$sig_old <- ifelse(hr, out$old_L>1 | out$old_U<1, NA)
out$sig_new <- ifelse(hr, out$new_L>1 | out$new_U<1, NA)
print(out, digits=4, row.names=FALSE)
cat("max |rel change| %:", max(abs(out$rel_change_pct)), "\n")
cat("significance changes:", sum(out$sig_old[hr] != out$sig_new[hr]), "of 18\n")
write.csv(out, file.path(dirname(sub("--file=","",grep("--file=",commandArgs(),value=TRUE))), "m1_deathexact_compare.csv"), row.names=FALSE)
