"""
preprocess_external.py
----------------------
Builds the two external test panels used to validate the Synthea-trained M1
model out of sample. NOTHING is fitted here and nothing is fitted on the
external data anywhere in this directory -- the Synthea estimates are taken as
given and only scored.

Sources (both openly redistributable, van den Brand et al. 2019 PLOS ONE
doi:10.1371/journal.pone.0216559, DANS doi:10.17026/dans-znb-th2w, CC BY-NC 4.0):
  masterplan_dataset/train.long.csv             MASTERPLAN  (NL, n=505 -> 502 kept)
  external_validation/data/validation_long_parsed.csv NephroTest (FR, n=398)

UNITS, verified against the files:
  age   -- age in years at EACH measurement (not at baseline)
  time  -- years since baseline  (0 to 2.25 in both files)

External panel construction (kept distinct from the Synthea panel):
  1. eGFR -> stage with the CKD thresholds below.
  2. Same-timestamp duplicates collapsed to the more severe reading.
  3. Identify repeated oscillation on a single adjacent-stage boundary:
     a contiguous run restricted to those two states with >=2 downward
     crossings. Do not smooth single readings inside such a run.
  4. Outside those runs, replace the middle stage of an adjacent one-stage
     A-B-A pattern by A, using the original three readings simultaneously.
     Both A<B and A>B are treated symmetrically; there is no time cutoff.
  5. Apply patient-wise cumulative maximum to the locally smoothed stages,
     so unresolved reversals remain compatible with the irreversible model.
  6. Minimum two retained observations.
  NO cohort-entry filter -- both cohorts are CKD at enrolment by design.
  NO six-month thinning -- external spacing is already 0.27 yr (MASTERPLAN)
     and 1.07 yr (NephroTest) at the median, i.e. already clinical density.

Outputs (EXTERNAL_DATA_DIR, default external_validation/data/):
  {masterplan,nephrotest}_panel_ext.csv
      patient_id, age, t_fu, state, state_raw, state_local, sex, dx
      state_raw is the untouched eGFR stage; state_local is after singleton
      smoothing and before the final cumulative maximum.
"""

import os
import numpy as np
import pandas as pd

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
SRC  = os.environ.get("EXTERNAL_RAW_DIR", os.path.join(ROOT, "masterplan_dataset"))
OUT  = os.environ.get("EXTERNAL_DATA_DIR", os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")))
os.makedirs(OUT, exist_ok=True)


def egfr_to_state(v):
    if v >= 90: return 1
    if v >= 60: return 2
    if v >= 30: return 3
    if v >= 15: return 4
    return 5


def smooth_singletons(states):
    """Return local labels and counts; oscillations take priority over A-B-A."""
    x = np.asarray(states, dtype=int)
    in_oscillation = np.zeros(len(x), dtype=bool)
    episodes = 0
    i = 0
    while i < len(x) - 1:
        if abs(x[i + 1] - x[i]) != 1:
            i += 1
            continue
        low = min(x[i], x[i + 1])
        j = i
        while j + 1 < len(x) and x[j + 1] in (low, low + 1):
            j += 1
        downs = sum(x[k - 1] == low + 1 and x[k] == low for k in range(i + 1, j + 1))
        if downs >= 2:
            in_oscillation[i:j + 1] = True
            episodes += 1
        i = j if j > i else i + 1

    local = x.copy()
    worse = better = 0
    for k in range(1, len(x) - 1):
        if not in_oscillation[k] and x[k - 1] == x[k + 1] and abs(x[k] - x[k - 1]) == 1:
            local[k] = x[k - 1]
            worse += int(x[k] > x[k - 1])
            better += int(x[k] < x[k - 1])
    return local, episodes, worse, better


def build(df, label):
    """df must carry: pid, age, time, egfr, male, dx."""
    print(f"\n{'='*72}\n{label}\n{'='*72}")
    d = df.rename(columns={"pid": "patient_id", "male": "sex"}).copy()
    print(f"  raw: {len(d)} rows, {d.patient_id.nunique()} patients")

    d = d.sort_values(["patient_id", "time"])
    d = d.dropna(subset=["egfr", "age", "time"]).copy()
    d["state_raw"] = d["egfr"].apply(egfr_to_state)

    # step 2: same-timestamp duplicates -> more severe
    n_before = len(d)
    d = (d.sort_values(["patient_id", "time", "state_raw"])
           .groupby(["patient_id", "time"], as_index=False)
           .agg(age=("age", "first"), state_raw=("state_raw", "max"),
                sex=("sex", "first"), dx=("dx", "first")))
    print(f"  same-timestamp dedup: {n_before} -> {len(d)} rows")

    # Detect oscillation first, then correct isolated A-B-A points using only
    # original labels. Finally enforce the model's irreversible state order.
    d = d.sort_values(["patient_id", "time"]).reset_index(drop=True)
    local = np.empty(len(d), dtype=int)
    episodes = spikes = dips = 0
    for _, g in d.groupby("patient_id", sort=False):
        y, n_ep, n_spike, n_dip = smooth_singletons(g["state_raw"].to_numpy())
        local[g.index.to_numpy()] = y
        episodes += n_ep
        spikes += n_spike
        dips += n_dip
    d["state_local"] = local
    d["state"] = d.groupby("patient_id")["state_local"].cummax()
    pure_cummax = d.groupby("patient_id")["state_raw"].cummax()
    _diff  = d.groupby("patient_id")["state_raw"].diff()
    n_back = int((_diff < 0).sum())
    n_back1 = int((_diff == -1).sum())          # single-stage share, quoted in Appendix C.11
    n_alt  = int((d["state"] != d["state_raw"]).sum())
    print(f"  raw backward pairs: {n_back} "
          f"({100*n_back/(len(d)-d.patient_id.nunique()):.1f}% of pairs); "
          f"single-stage: {n_back1} ({100*n_back1/max(n_back,1):.1f}% of backward pairs)")
    print(f"  oscillation episodes: {episodes}; single worse points smoothed: {spikes}; "
          f"single better points smoothed: {dips}")
    print(f"  final labels differ from pure cummax: {(d.state != pure_cummax).sum()} rows, "
          f"{d.loc[d.state != pure_cummax, 'patient_id'].nunique()} patients")
    print(f"  final labels differ from raw: {n_alt} rows ({100*n_alt/len(d):.1f}%), "
          f"{d.loc[d.state != d.state_raw, 'patient_id'].nunique()} patients")
    if (d.groupby("patient_id")["state"].diff().dropna() < 0).any():
        raise ValueError("Final external panel contains backward stage transitions")

    # step 4: minimum two observations
    keep = d.groupby("patient_id").size()
    keep = keep[keep >= 2].index
    dropped = d.patient_id.nunique() - len(keep)
    d = d[d.patient_id.isin(keep)].copy()
    print(f"  min-2-obs rule drops {dropped} patients -> {d.patient_id.nunique()} kept")

    d = d.rename(columns={"time": "t_fu"})
    panel = d[["patient_id", "age", "t_fu", "state", "state_raw", "state_local", "sex", "dx"]].copy()

    print(f"  panel: {len(panel)} rows, {panel.patient_id.nunique()} patients, "
          f"{len(panel)-panel.patient_id.nunique()} pairs")
    print("  state counts:", panel.state.value_counts().sort_index().to_dict())
    first = panel.groupby("patient_id").first()
    print("  baseline state:", first.state.value_counts().sort_index().to_dict())
    dt = panel.groupby("patient_id")["t_fu"].diff().dropna()
    print(f"  dt (yr): median {dt.median():.3f}, IQR {dt.quantile(.25):.3f}-{dt.quantile(.75):.3f}")
    fu = panel.groupby("patient_id")["t_fu"].max()
    print(f"  measurement window (yr): median {fu.median():.2f}, max {fu.max():.2f}")
    print("  dx:", first.dx.value_counts().to_dict())

    panel.to_csv(os.path.join(OUT, f"{label.lower()}_panel_ext.csv"), index=False)
    print(f"  wrote {label.lower()}_panel_ext.csv")
    return panel


mp = pd.read_csv(os.path.join(SRC, "train.long.csv"))
build(mp, "MASTERPLAN")

nt = pd.read_csv(os.environ.get("EXTERNAL_NEPHROTEST_CSV", os.path.join(ROOT, "external_validation", "data", "validation_long_parsed.csv")))
build(nt, "NEPHROTEST")
