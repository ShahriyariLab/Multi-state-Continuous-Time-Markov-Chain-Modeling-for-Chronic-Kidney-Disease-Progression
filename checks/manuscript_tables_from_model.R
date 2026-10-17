suppressPackageStartupMessages(library(msm))
m <- readRDS("results/M1dx_msm_hom.rds")
idx <- rbind(c(1,2),c(1,6),c(2,3),c(2,6),c(3,4),c(3,6),c(4,5),c(4,6),c(5,6))
q <- qmatrix.msm(m, covariates = list(sex = 0, htn_baseline = 0))
cat("%% BASELINE\n")
for (k in 1:9) cat(sprintf("$%d \\to %d$ & %.4f & %.4f & %.4f \\\\\n", idx[k,1], idx[k,2], q$estimates[idx[k,,drop=FALSE]], q$L[idx[k,,drop=FALSE]], q$U[idx[k,,drop=FALSE]]))
h <- hazard.msm(m)
ord <- c("1 - 2","1 - 6","2 - 3","2 - 6","3 - 4","3 - 6","4 - 5","4 - 6","5 - 6")
fmt <- function(x) { s <- sprintf("%.3f", x); sub("^-", "$-$", s) }
for (cv in c("sex","htn_baseline")) {
  cat(sprintf("%%%% HR %s\n", cv))
  H <- h[[cv]]; rn <- sub("State (\\d) - State (\\d)", "\\1 - \\2", rownames(H))
  for (k in seq_along(ord)) {
    r <- which(rn == ord[k]); hr <- H[r, "HR"]; lo <- H[r, "L"]; hi <- H[r, "U"]
    sig <- lo > 1 | hi < 1
    cells <- c(fmt(log(hr)), fmt(log(lo)), fmt(log(hi)), fmt(hr), fmt(lo), fmt(hi))
    if (sig) cells <- paste0("\\textbf{", cells, "}")
    lab <- if (k == 1) (if (cv == "sex") "Sex" else "Hypertension") else ""
    cat(sprintf("%s & $%s\\to%s$ & %s \\\\\n", lab, substr(ord[k],1,1), substr(ord[k],5,5), paste(cells, collapse = " & ")))
  }
}
