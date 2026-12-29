"""manuscript_numbers.py -- numbers quoted in the text that are not in a results table (Python part).
Companion of manuscript_numbers.R. Writes checks/manuscript_numbers_py.log.
Run from the repository root:  RAW_DIR=/path/to/synthea/output/csv python checks/manuscript_numbers.py

  * hypertension at entry and later onset during follow-up (Limitations, fourth item)
  * patients censored at transplant and deaths after a transplant (Limitations, second item)
  * patient-level cross-validation summary (Section 4.3 and Table C8)
"""
import os, subprocess, io
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); RAW = os.environ["RAW_DIR"]
out = open(os.path.join(HERE, "manuscript_numbers_py.log"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
def grep(pattern):
    r = subprocess.run(["bash", "-c", f"LC_ALL=C grep -F {pattern!r} {RAW}/conditions.csv"], capture_output=True, text=True, check=True)
    return pd.read_csv(io.StringIO(r.stdout), header=None, names=["START", "STOP", "PATIENT", "ENC", "SYS", "CODE", "DESC"], parse_dates=["START"])

pan = pd.read_csv(os.path.join(ROOT, "data_processed", "ckd_panel_dx_nothin.csv")).sort_values(["patient_id", "age"])
pt = pan.groupby("patient_id").agg(a0=("age", "first"), a1=("age", "last"), htn=("htn_baseline", "first"))
pat = pd.read_csv(f"{RAW}/patients.csv", usecols=["Id", "BIRTHDATE", "DEATHDATE"], parse_dates=["BIRTHDATE", "DEATHDATE"]).set_index("Id")
pt = pt.join(pat)
N = len(pt); py_total = (pt.a1 - pt.a0).sum()

# hypertension
htn = grep("ypertension"); htn = htn[htn.DESC.str.contains("ypertension")].groupby("PATIENT").START.min()
pt["htn_age"] = (htn.reindex(pt.index) - pt.BIRTHDATE).dt.days / 365.25
# later onset: first hypertension diagnosis after the first retained record and before the last one
later = (pt.htn == 0) & pt.htn_age.notna() & (pt.htn_age > pt.a0) & (pt.htn_age < pt.a1)
py_after = (pt.a1 - pt.htn_age)[later].sum()
say(f"HTN at entry: {int((pt.htn == 1).sum())} ({100 * (pt.htn == 1).mean():.1f}%) | later HTN during follow-up: {int(later.sum())} "
    f"({100 * later.mean():.1f}%) | person-years after later onset {py_after:.0f} of {py_total:.0f} ({100 * py_after / py_total:.2f}%)")

# transplant
tx = grep("History of renal transplant (situation)").groupby("PATIENT").START.min()
txp = pt.index.intersection(tx.index)
died_after = int((pt.loc[txp, "DEATHDATE"] >= tx.loc[txp]).sum())
say(f"analytic patients with a transplant record: {len(txp)} ({100 * len(txp) / N:.1f}%); of whom died on/after the transplant: {died_after}")
say(f"deaths in panel: {int((pan.groupby('patient_id').state.last() == 6).sum())}")

# patient-level cross-validation
d = pd.read_csv(os.path.join(ROOT, "results", "cv_10x5", "M1dx_cv_patient_level.csv"))["diff"]
s = pd.read_csv(os.path.join(ROOT, "results", "cv_10x5", "M1dx_cv_patient_level_summary.csv")).iloc[0]
se = d.std(ddof=1) / np.sqrt(len(d)); q1, q3 = np.percentile(d, [25, 75])
say(f"patient-level CV: n {len(d)} mean {d.mean():.3e} median {d.median():.3e} sd {d.std(ddof=1):.4f} IQR [{q1:.3e}, {q3:.3e}] "
    f"se {se:.3e} normal CI [{d.mean() - 1.96 * se:.3e}, {d.mean() + 1.96 * se:.3e}] >0 {int((d > 0).sum())} ({100 * (d > 0).mean():.1f}%) "
    f"bootstrap CI [{s.boot_ci_lo:.3e}, {s.boot_ci_hi:.3e}]")
out.close()
