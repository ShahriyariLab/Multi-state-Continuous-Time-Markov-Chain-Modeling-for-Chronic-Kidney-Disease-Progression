"""Stage 5 in the panel and in Synthea: why a constant 5->6 rate fits poorly.

Inputs : RAW_DIR (Synthea CSV export; conditions.csv, patients.csv), data_processed/ckd_panel_dx_nothin.csv
Outputs: checks/stage5_death_timing.log, checks/stage5_hazard_by_time_since_entry.csv
Run    : RAW_DIR=/path/to/output/csv python checks/stage5_death_timing.py
Also   : (6) stage at censoring of transplanted patients; ESRD-record -> death by transplant status; crude Stage-5 death rate if the
transplanted patients were followed to death (section "Transplant censoring" of the log; used in Appendix C.2).
Finds  : (1) fitted a_56 equals events / person-years; (2) the hazard is ~0.012/yr for 3 years after the first
Stage-5 record and >1/yr in years 4-6; (3) ESRD-record -> death is 4.4-5.4 yr (IQR 4.36-5.03), not uniform(4,10);
(4) simulating 'earliest of monthly redraws of U(4,10)' reproduces (3) (the module re-enters the Death state every
month while ckd == 5); (5) 74% of Stage-5 patients are transplanted, median 2.3 yr after the ESRD record, before the
death spike; transplant does not cancel the scheduled death.
"""
import os, subprocess, io
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW = os.environ["RAW_DIR"]
out = open(os.path.join(HERE, "stage5_death_timing.log"), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")

def grep_rows(pattern):
    r = subprocess.run(["bash", "-c", f"LC_ALL=C grep -F {pattern!r} {RAW}/conditions.csv"], capture_output=True, text=True, check=True)
    return pd.read_csv(io.StringIO(r.stdout), header=None, names=["START", "STOP", "PATIENT", "ENC", "SYS", "CODE", "DESC"], parse_dates=["START", "STOP"])

esrd = grep_rows("End-stage renal disease (disorder)").groupby("PATIENT").START.min().rename("esrd")
tx = grep_rows("History of renal transplant (situation)").groupby("PATIENT").START.min().rename("tx")
pat = pd.read_csv(f"{RAW}/patients.csv", usecols=["Id", "BIRTHDATE", "DEATHDATE"], parse_dates=["BIRTHDATE", "DEATHDATE"]).set_index("Id")

# ---- panel
pan = pd.read_csv(os.path.join(ROOT, "data_processed", "ckd_panel_dx_nothin.csv")).sort_values(["patient_id", "age"]).reset_index(drop=True)
gb = pan.groupby("patient_id")
pan["nxt_state"] = gb.state.shift(-1); pan["nxt_age"] = gb.age.shift(-1)
pr = pan.dropna(subset=["nxt_state"]).copy(); pr["dt"] = pr.nxt_age - pr.age
s5 = pr[pr.state == 5].copy()
ev, py = int((s5.nxt_state == 6).sum()), s5.dt.sum()
say(f"Panel: {pan[pan.state == 5].patient_id.nunique()} patients reach state 5; stage-5 person-years {py:.0f}; 5->6 events {ev}; crude rate {ev / py:.4f}/yr")
first = pan[pan.state == 5].groupby("patient_id").age.min().rename("a0")
last = gb.agg(last_age=("age", "max"), last_state=("state", "last"))
g = first.to_frame().join(last); g["died"] = g.last_state == 6; g["t5"] = g.last_age - g.a0
say("Time from first state-5 row to death row (yr), deaths in panel:", g[g.died].t5.describe().round(2).to_dict())
say("Time from first state-5 row to last row (yr), patients not dying in panel:", g[~g.died].t5.describe().round(2).to_dict())
s5 = s5.join(first, on="patient_id"); s5["t0"] = s5.age - s5.a0; s5["t1"] = s5.nxt_age - s5.a0
rows = []
for lo, hi in zip([0, 1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6, 12]):
    pyb = (np.minimum(s5.t1, hi) - np.maximum(s5.t0, lo)).clip(lower=0).sum()
    d = int(((s5.nxt_state == 6) & (s5.t1 > lo) & (s5.t1 <= hi)).sum())
    rows.append(dict(years_since_first_stage5_record=f"{lo}-{hi}", person_years=round(pyb), deaths=d, rate_per_year=round(d / pyb, 3) if pyb > 0 else np.nan))
tab = pd.DataFrame(rows); tab.to_csv(os.path.join(HERE, "stage5_hazard_by_time_since_entry.csv"), index=False)
say("\nHazard of 5->6 by time since first stage-5 record (panel):\n" + tab.to_string(index=False))
say(f"Deaths in years 4-6: {tab.deaths[4] + tab.deaths[5]} of {ev} ({(tab.deaths[4] + tab.deaths[5]) / ev:.1%})")

# ---- raw export: ESRD record -> death, transplant
d = esrd.to_frame().join(pat).join(tx)
d["t_death"] = (d.DEATHDATE - d.esrd).dt.days / 365.25
x = d[d.DEATHDATE.notna()]
q = [5, 25, 50, 75, 95, 99]
say(f"\nRaw export: {len(d)} patients with an ESRD record, {len(x)} died. ESRD record -> death quantiles {q}: {np.percentile(x.t_death, q).round(2)}")
rng = np.random.default_rng(1); n = 200000; m = np.arange(0, 130) / 12
T = (m[None, :] + rng.uniform(4, 10, size=(n, len(m)))).min(axis=1)
say("Simulated earliest of monthly redraws of U(4,10) years:            ", np.percentile(T, q).round(2))
say("Single U(4,10) draw would give:                                    ", np.percentile(rng.uniform(4, 10, n), q).round(2))
j = g.join(d[["esrd", "tx", "DEATHDATE"]])
j["tx_after"] = (j.tx - j.esrd).dt.days / 365.25
say(f"\nPanel stage-5 patients: {len(j)}; transplanted {j.tx.notna().sum()} ({j.tx.notna().mean():.0%}); died before transplant in panel {int(j.died.sum())}; "
    f"transplanted and died later {int((j.tx.notna() & j.DEATHDATE.notna()).sum())}; no transplant and no death {int((j.tx.isna() & ~j.died).sum())}")
say("Years from ESRD record to transplant:", j.tx_after.describe().round(2).to_dict())

# ---- transplant censoring
say("\n== Transplant censoring ==")
lastst = gb.state.last()
tx_ids = [i for i in pan.patient_id.unique() if i in set(tx.index)]
say(f"Panel patients with a transplant record: {len(tx_ids)}; state at censoring:", lastst.loc[tx_ids].value_counts().sort_index().to_dict())
dd = esrd.to_frame().join(pat[["DEATHDATE"]]).join(tx)
dd["t_death"] = (dd.DEATHDATE - dd.esrd).dt.days / 365.25
for name, sel in (("transplanted", dd.tx.notna() & dd.DEATHDATE.notna()), ("not transplanted", dd.tx.isna() & dd.DEATHDATE.notna())):
    say(f"ESRD record -> death, {name} decedents (n={int(sel.sum())}) quantiles {q}:", np.percentile(dd.t_death[sel], q).round(2))
# crude Stage-5 death rate if every panel Stage-5 patient is followed to death (or to the end of the simulated follow-up)
end = esrd.max()
gg = g.join(pat[["BIRTHDATE", "DEATHDATE"]])
age_end = (end - gg.BIRTHDATE).dt.days / 365.25
age_death = (gg.DEATHDATE - gg.BIRTHDATE).dt.days / 365.25
stop = age_death.fillna(age_end)
py_all = (stop - gg.a0).clip(lower=0).sum(); ev_all = int(gg.DEATHDATE.notna().sum())
say(f"Stage-5 patients followed to death or {end.date()}: deaths {ev_all}, person-years {py_all:.0f}, rate {ev_all / py_all:.3f}/yr (panel, censored at transplant: {ev} deaths, {py:.0f} person-years, {ev / py:.3f}/yr)")
out.close()
