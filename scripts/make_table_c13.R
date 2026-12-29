# LaTeX rows of Table C13: (a) estimates of the MASTERPLAN fit beside M1 (females without hypertension),
# (b) observed and predicted consecutive eGFR pairs, in the row order of Table 10.
# Reads results/masterplan_params.csv, results/masterplan_oe.csv and results/M1dx_msm_hom.rds.
# Output: results/tab_masterplan.tex, results/tab_masterplan_oe.tex
suppressPackageStartupMessages(library(msm))
root <- dirname(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))))
fit_dir <- Sys.getenv("FIT_DIR", file.path(root, "results"))
mp <- read.csv(file.path(root, "results", "masterplan_params.csv"))
oe <- read.csv(file.path(root, "results", "masterplan_oe.csv"))
m1 <- readRDS(file.path(fit_dir, "M1dx_msm_hom.rds"))
q1 <- qmatrix.msm(m1, covariates = list(sex = 0, htn_baseline = 0), ci = "none")
h1 <- hazard.msm(m1)$sex

f4 <- function(x) sprintf("%.4f", x)
f2 <- function(x) sprintf("%.2f", x)
bold <- function(s, lo, hi) if (lo > 1 || hi < 1) paste0("\\textbf{", s, "}") else s
lab <- c("1->2" = "$1\\to2$", "2->3" = "$2\\to3$", "3->4" = "$3\\to4$", "4->5" = "$4\\to\\mathrm{ESKD}$",
         "1->6" = "$1\\to6$", "2->6" = "$2\\to6$", "3->6" = "$3\\to6$", "4->6" = "$4\\to6$")
rows <- character()
for (k in seq_len(nrow(mp))) {
  r <- mp[k, ]; ij <- as.integer(strsplit(r$transition, "->")[[1]])
  hr_m1 <- h1[sprintf("State %d - State %d", ij[1], ij[2]), "HR"]
  rows <- c(rows, sprintf("%s & %s [%s, %s] & %s & %s [%s, %s] & %s \\\\", lab[[r$transition]],
                          f4(r$rate_female), f4(r$rate_low), f4(r$rate_high), f4(q1[ij[1], ij[2]]),
                          bold(f2(r$hr_sex), r$hr_low, r$hr_high), f2(r$hr_low), f2(r$hr_high), sprintf("%.3f", hr_m1)))
  if (r$transition == "4->5") rows <- c(rows, "\\hline")
}
writeLines(rows, file.path(root, "results", "tab_masterplan.tex"))

# (b) 1 -> 4 is omitted (none observed); a Total row follows Stages 1-3
fmt <- function(x) formatC(x, format = "f", digits = 1, big.mark = "{,}")
cnt <- function(x) formatC(round(x), format = "d", big.mark = "{,}")
cells <- list(c(1, 1), c(1, 2), c(1, 3), c(2, 2), c(2, 3), c(2, 4), c(3, 3), c(3, 4), c(4, 4))
oe_rows <- character(); prev <- 0
add_total <- function(i) {
  r <- oe[oe$from == i, ]
  sprintf(" & Total & %s & %s \\\\", cnt(sum(r$observed)), cnt(sum(r$expected)))
}
for (ij in cells) {
  r <- oe[oe$from == ij[1] & oe$to == ij[2], ]
  if (prev != 0 && ij[1] != prev) oe_rows <- c(oe_rows, add_total(prev), "\\hline")
  from <- if (ij[1] != prev) sprintf("Stage %d", ij[1]) else ""
  pred <- if (ij[1] == 4) cnt(r$expected) else fmt(r$expected)   # from Stage 4 the only outcome is Stage 4
  oe_rows <- c(oe_rows, sprintf("%s & Stage %d & %s & %s \\\\", from, ij[2], cnt(r$observed), pred))
  prev <- ij[1]
}
writeLines(oe_rows, file.path(root, "results", "tab_masterplan_oe.tex"))
cat(rows, sep = "\n"); cat(oe_rows, sep = "\n")
