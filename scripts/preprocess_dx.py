"""Build a diagnosis-based panel retaining all visit times.
Assign the latest recorded stage at eGFR timestamps and diagnosis dates.
Censor observations/deaths at transplant; check monotonicity without correction.
Require at least two records per patient. RAW_DIR supplies Synthea CSV inputs.
Output: ckd_panel_dx_nothin.csv and preprocess_dx_summary.csv.

With DROP_DX_EGFR=1, the diagnosis dates and the eGFR measurements recorded on the same dates are not
used as observation times (stages are still taken from the diagnoses; Appendix C.6).
Output: ckd_panel_dx_nodxegfr.csv, preprocess_dx_nodxegfr_summary.csv.
"""
import os, subprocess, shlex
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.environ.get("RAW_DIR")
if not RAW:
    raise SystemExit("Set RAW_DIR to the Synthea CSV directory. Existing panel analyses do not require raw data.")
OUT = os.environ.get("PROCESSED_DIR", os.path.join(HERE, "..", "data_processed"))
CACHE = os.path.join(OUT, "cache")
os.makedirs(CACHE, exist_ok=True)
summary = {}
DROP_DX_EGFR = os.environ.get("DROP_DX_EGFR", "0") == "1"
TAG = "nodxegfr" if DROP_DX_EGFR else "nothin"
summary["drop_dx_egfr"] = int(DROP_DX_EGFR)

print("Loading conditions...")
cond = pd.read_csv(f"{RAW}/conditions.csv", usecols=["PATIENT", "START", "DESCRIPTION"])
cond["START"] = pd.to_datetime(cond["START"]).dt.tz_localize(None)
ckd_cond = cond[cond["DESCRIPTION"].str.contains("Chronic kidney disease", case=False, na=False)]
ckd_patients = set(ckd_cond["PATIENT"].unique())
ckd_dx_date = ckd_cond.groupby("PATIENT")["START"].min()
print(f"  CKD patients: {len(ckd_patients):,}")
summary["ckd_patients"] = len(ckd_patients)

stage_of = {f"Chronic kidney disease stage {k} (disorder)": k for k in (1, 2, 3, 4)}
stage_of["End-stage renal disease (disorder)"] = 5
dx = cond[cond["DESCRIPTION"].isin(stage_of) & cond["PATIENT"].isin(ckd_patients)].copy()
dx["dx_stage"] = dx["DESCRIPTION"].map(stage_of)
dx = dx.groupby(["PATIENT", "dx_stage"])["START"].min().reset_index()    # first onset of each stage

tx = cond[cond["DESCRIPTION"] == "History of renal transplant (situation)"]
tx_date = tx[tx["PATIENT"].isin(ckd_patients)].groupby("PATIENT")["START"].min()
print(f"  patients with a transplant record: {len(tx_date):,}")
summary["patients_with_transplant"] = len(tx_date)

htn_onset = (cond[cond["DESCRIPTION"].str.contains("Hypertension", case=False, na=False)
                  & cond["PATIENT"].isin(ckd_patients)].groupby("PATIENT")["START"].min())
del cond

print("Loading patients...")
pat = pd.read_csv(f"{RAW}/patients.csv", usecols=["Id", "BIRTHDATE", "DEATHDATE", "GENDER"])
pat = pat[pat["Id"].isin(ckd_patients)].copy()
for c in ("BIRTHDATE", "DEATHDATE"):
    pat[c] = pd.to_datetime(pat[c]).dt.tz_localize(None)
pat["sex"] = (pat["GENDER"] == "M").astype(int)
pat = pat.set_index("Id")

# eGFR measurement times (value not needed). Pre-filter the 78 GB file with grep once.
egfr_cache = os.path.join(CACHE, "egfr_times.csv")
if not os.path.exists(egfr_cache):
    print("Extracting eGFR (33914-3) measurement times from observations.csv (one-off, ~10 min)...")
    with open(egfr_cache + ".tmp", "w") as fh:
        fh.write("DATE,PATIENT\n")
        fh.flush()
        subprocess.run(["bash", "-o", "pipefail", "-c",
                        "LC_ALL=C grep -F ',33914-3,' " + shlex.quote(os.path.join(RAW, "observations.csv")) + " | cut -d, -f1,2"],
                       check=True, stdout=fh)
    os.replace(egfr_cache + ".tmp", egfr_cache)

obs = pd.read_csv(egfr_cache)
obs = obs[obs["PATIENT"].isin(ckd_patients)]
obs["DATE"] = pd.to_datetime(obs["DATE"]).dt.tz_localize(None)
obs = obs.drop_duplicates(["PATIENT", "DATE"])
obs["source"] = "egfr"
dx_rows = dx.rename(columns={"START": "DATE"})[["PATIENT", "DATE"]].assign(source="dx")
if DROP_DX_EGFR:
    # diagnosis dates have no time of day, and ages are in whole days, so match on the calendar day
    day = pd.MultiIndex.from_arrays([obs["PATIENT"], obs["DATE"].dt.normalize()])
    at_dx = day.isin(pd.MultiIndex.from_arrays([dx_rows["PATIENT"], dx_rows["DATE"].dt.normalize()]))
    summary["egfr_rows_on_dx_day_dropped"] = int(at_dx.sum())
    print(f"  eGFR records on a stage-diagnosis day (dropped): {int(at_dx.sum()):,}")
    obs = obs[~at_dx]
else:
    obs = pd.concat([obs, dx_rows], ignore_index=True)

print("Cohort-entry filter (on/after first CKD diagnosis)...")
obs = obs[obs["DATE"] >= obs["PATIENT"].map(ckd_dx_date)]

print("Transplant censoring (drop everything on/after first transplant record)...")
n0 = len(obs)
obs = obs[~(obs["DATE"] >= obs["PATIENT"].map(tx_date))]
summary["rows_dropped_post_transplant"] = n0 - len(obs)
print(f"  dropped {n0 - len(obs):,} rows")

print("Assigning the diagnosed stage at each observation time...")
obs = obs.sort_values("DATE")
dx_sorted = dx.rename(columns={"START": "DATE"}).sort_values("DATE")
obs = pd.merge_asof(obs, dx_sorted, on="DATE", by="PATIENT", direction="backward")
missing = obs["dx_stage"].isna().sum()
summary["rows_without_stage_diagnosis"] = int(missing)
print(f"  rows before any stage diagnosis (dropped): {missing:,}")
obs = obs.dropna(subset=["dx_stage"])
obs = obs.sort_values(["PATIENT", "DATE", "dx_stage"])
# per timestamp keep one row (the highest stage; a dx row and an eGFR row can share a date)
obs = obs.drop_duplicates(["PATIENT", "DATE"], keep="last")
obs["state"] = obs["dx_stage"].astype(int)
obs = obs.merge(pat[["BIRTHDATE", "sex"]], left_on="PATIENT", right_index=True)
obs["age"] = (obs["DATE"] - obs["BIRTHDATE"]).dt.days / 365.25
obs = obs.sort_values(["PATIENT", "age"]).reset_index(drop=True)

obs_back = obs["state"].diff().lt(0) & obs["PATIENT"].eq(obs["PATIENT"].shift())
summary["backward_pairs_before_death"] = int(obs_back.sum())
if obs_back.any():
    raise ValueError("Diagnosis-derived stage sequence contains backward transitions")
print("  diagnosis-derived stage sequences are monotone; no correction applied")

first_date = obs.groupby("PATIENT")["DATE"].min()
htn_baseline = {p: int(pd.notna(htn_onset.get(p, pd.NaT)) and htn_onset[p] <= d)
                for p, d in first_date.items()}

print("Death rows (only deaths before any transplant)...")
dead = pat[pat["DEATHDATE"].notna()].copy()
dead = dead[~(dead["DEATHDATE"].values >= dead.index.map(tx_date).values)]
summary["deaths_total_ckd"] = int(pat["DEATHDATE"].notna().sum())
summary["deaths_kept_pre_transplant"] = len(dead)
dead["death_age"] = (dead["DEATHDATE"] - dead["BIRTHDATE"]).dt.days / 365.25
death_rows = pd.DataFrame({"PATIENT": dead.index, "age": dead["death_age"].values,
                           "state": 6, "sex": dead["sex"].values})
obs = obs[~(obs["age"] >= obs["PATIENT"].map(dead["death_age"]))]

panel = pd.concat([obs[["PATIENT", "age", "state", "sex"]], death_rows], ignore_index=True)
panel = panel.rename(columns={"PATIENT": "patient_id"})
panel = panel[panel["patient_id"].isin(first_date.index)]          # death rows only for patients with observations
panel = panel.sort_values(["patient_id", "age", "state"], ascending=[True, True, False])
panel = panel.drop_duplicates(["patient_id", "age"], keep="first").reset_index(drop=True)
panel_back = panel["state"].diff().lt(0) & panel["patient_id"].eq(panel["patient_id"].shift())
if panel_back.any():
    raise ValueError("Panel contains backward transitions after death-row construction")
panel["htn_baseline"] = panel["patient_id"].map(htn_baseline).fillna(0).astype(int)
panel = panel[["patient_id", "age", "state", "sex", "htn_baseline"]]

def min_two(p):
    n = p.groupby("patient_id").size()
    return p[p["patient_id"].isin(n[n >= 2].index)].reset_index(drop=True)

panel = min_two(panel)
panel.to_csv(os.path.join(OUT, f"ckd_panel_dx_{TAG}.csv"), index=False)
same = panel["patient_id"].eq(panel["patient_id"].shift())
summary.update(rows=len(panel), patients=panel["patient_id"].nunique(),
               pairs=int(same.sum()), backward_pairs=int((panel["state"].diff().lt(0) & same).sum()),
               deaths=int(panel["state"].eq(6).sum()))
print("State distribution:\n" + panel["state"].value_counts().sort_index().to_string())
pd.Series(summary).to_csv(os.path.join(OUT, "preprocess_dx_summary.csv" if TAG == "nothin" else f"preprocess_dx_{TAG}_summary.csv"), header=["value"])
print(pd.Series(summary).to_string())
