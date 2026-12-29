"""LaTeX rows of Table 9, Table C11 and Table C12 (a) and (b), and the ranges over the four profiles quoted
in Appendix C.10. Reads results/survival_ci_table.csv, results/m1_elasticity.csv,
results/m1_elasticity_variance.csv. Output: results/tab_sojourn_ci.tex, results/tab_surv60_ci.tex,
results/tab_elasticity.tex, results/tab_elasticity_var.tex.
"""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[1] / "results"
t = pd.read_csv(R / "survival_ci_table.csv")
AD = "age-dependent (entry 60)"
profs = ["Female, no HTN", "Male, no HTN", "Female, HTN", "Male, HTN"]


def cell(m, p, q, i):
    r = t[(t.model == m) & (t.profile == p) & (t.quantity == q) & (t.start == i)].iloc[0]
    return f"{r.est:.2f} [{r.low:.2f}, {r.high:.2f}]"


# Table 9: M1 sojourn times with simulation intervals
rows = [f"{p} & " + " & ".join(cell("M1", p, "sojourn", i) for i in range(1, 6)) + " \\\\" for p in profs]
(R / "tab_sojourn_ci.tex").write_text("\n".join(rows) + "\n")

# Table C11
rows = []
for k, p in enumerate(profs):
    rows.append(f"\\multicolumn{{5}}{{l}}{{\\textit{{{p}}}}} \\\\")
    for i in range(1, 6):
        rows.append(f"Stage {i} & {cell('M1', p, 'sojourn', i)} & {cell(AD, p, 'sojourn', i)} & "
                    f"{cell('M1', p, 'surv', i)} & {cell(AD, p, 'surv', i)} \\\\")
    rows.append("\\begin{tabular}[t]{@{}l@{}}Median survival\\\\from Stage 1\\end{tabular} & & & "
                f"{cell('M1', p, 'median_surv', 1)} & {cell(AD, p, 'median_surv', 1)} \\\\")
    if k < 3:
        rows.append("\\hline")
(R / "tab_surv60_ci.tex").write_text("\n".join(rows) + "\n")

# Table C12 (a): E[U_i] and elasticities, females without hypertension
e = pd.read_csv(R / "m1_elasticity.csv")
v = pd.read_csv(R / "m1_elasticity_variance.csv")
order = ["1->2", "2->3", "3->4", "4->5", "1->6", "2->6", "3->6", "4->6", "5->6"]
ref = "Female, no HTN"


def f3(x):
    return f"$-${-x:.3f}" if x < 0 else f"{x:.3f}"


rows = []
for i in range(1, 6):
    g = e[(e.profile == ref) & (e.start == i)].set_index("transition")
    vals = " & ".join("--" if abs(g.elasticity[a]) < 5e-10 else f3(g.elasticity[a]) for a in order)
    rows.append(f"Stage {i} & {g.E.iloc[0]:.2f} & {vals} \\\\")
(R / "tab_elasticity.tex").write_text("\n".join(rows) + "\n")

# Table C12 (b): SE of log E[U_i] and the mortality variance share
rows = []
for i in range(1, 6):
    r = v[(v.profile == ref) & (v.start == i)].iloc[0]
    pr = "--" if r.se_logE_progression_only == 0 else f"{r.se_logE_progression_only:.3f}"
    rows.append(f"Stage {i} & {r.se_logE:.3f} & {r.se_logE_mortality_only:.3f} & {pr} & {100 * r.share_mortality:.1f} \\\\")
(R / "tab_elasticity_var.tex").write_text("\n".join(rows) + "\n")

# ranges over the four profiles
for i in range(1, 6):
    g = e[(e.start == i) & (e.transition == "5->6")].elasticity
    sh = v[v.start == i].share_mortality
    print(f"start {i}: elasticity wrt a_56 {g.min():.3f} to {g.max():.3f}; mortality variance share {100 * sh.min():.1f}-{100 * sh.max():.1f}%")
eo = e[(e.start <= 4) & (e.transition != "5->6")]
print(f"other rates, starts 1-4: max |elasticity| {eo.elasticity.abs().max():.4f}")
