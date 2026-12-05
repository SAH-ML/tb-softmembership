"""Progression-vs-contact Cox with reconstructed censoring times (Option 2).

Per-contact follow-up is NOT in the CORES master. It is reconstructed from the raw
GEO sample characteristics of the two progression cohorts (metadata only, pulled via
the omics-datasets skill; no expression re-pull):

  GC6-74 (GSE94438) -- fully data-derived censoring:
    progressor sample-to-TB = time.to.tb.months - time.from.exposure.months
      (validated: identical to the master's months_to_tb, max abs diff 0.0)
    contact censoring         = 24 - time.from.exposure.months months
      (24 mo = the cohort's follow-up horizon, i.e. the maximum observed
       enrolment-to-TB time; the documented GC6-74 2-year active follow-up)

  ACS (GSE79362): GEO carries only a time 'bin', no per-sample event clock
    (ACS timing was in Zak 2016 Sup Tab 6, not GEO), so ACS contacts cannot be
    given a data-derived censoring time; ACS enters only the pooled sensitivity,
    with its contacts censored at the 24-month window (a stated assumption).

Score = the leak-free out-of-fold soft-membership score from 05 (prog_oof_score.npy).
HR is reported per 1 SD of score; subject-clustered robust variance.
"""
import os, json, numpy as np, pandas as pd
from lifelines import CoxPHFitter

HERE = os.path.dirname(os.path.abspath(__file__))
MASTER = os.path.join(HERE, "..", "data", "master")
PROC = os.path.join(HERE, "..", "data", "processed")
RES = os.path.join(HERE, "..", "results")
CACHE = os.path.join(HERE, "..", "..", ".cache")
DAYS = 30.44
HORIZON_MONTHS = 24.0

pm = pd.read_csv(os.path.join(PROC, "prog_meta.csv"))
pm["oof_score"] = np.load(os.path.join(PROC, "prog_oof_score.npy"))

geo = pd.read_csv(os.path.join(CACHE, "geo_meta_GSE94438_GSE79362.csv"))
geo.columns = [c.replace("ch::", "") for c in geo.columns]
geo = geo.rename(columns={"time.from.exposure.months": "tfe", "time.to.tb.months": "ttt"})
geo["tfe"] = pd.to_numeric(geo["tfe"], errors="coerce")
pm = pm.merge(geo[["gsm", "tfe"]], on="gsm", how="left")

cov = pd.read_csv(os.path.join(MASTER, "sample_covariates.csv"))
pm = pm.merge(cov[["gsm", "age", "sex"]], on="gsm", how="left")
pm["sex_bin"] = pm["sex"].astype(str).str.upper().str[0].map({"M": 1, "F": 0})

def build(df, horizon):
    """event/duration in DAYS, measured from the blood sample."""
    out = df.copy()
    is_prog = out.progressor == 1
    dur_m = np.where(is_prog, out.time_to_tb_days / DAYS, horizon - out.tfe)   # months
    out["event"] = is_prog.astype(int)
    out["duration"] = dur_m * DAYS
    return out

def fit_cox(df, covars, cluster=True):
    cols = ["duration", "event"] + covars
    d = df[cols + (["subject"] if cluster else [])].dropna(subset=cols).copy()
    d = d[d["duration"] > 0]
    cph = CoxPHFitter()
    kw = {"cluster_col": "subject"} if cluster else {}
    cph.fit(d[cols + (["subject"] if cluster else [])], "duration", "event", **kw)
    return cph, d

def summarise(cph, d, label):
    row = {"label": label, "n": int(len(d)), "n_events": int(d.event.sum()),
           "concordance": float(cph.concordance_index_)}
    if "score_z" in cph.params_.index:
        hr = float(np.exp(cph.params_["score_z"]))
        lo, hi = np.exp(cph.confidence_intervals_.loc["score_z"].values)
        row.update({"HR_per_SD_score": hr, "HR_ci95": [float(lo), float(hi)],
                    "p": float(cph.summary.loc["score_z", "p"])})
    return row

results = {}

# ===== PRIMARY: GC6-74 only, data-derived censoring =====
gc = pm[pm.cohort == "GSE94438"].copy()
gc["score_z"] = (gc.oof_score - gc.oof_score.mean()) / gc.oof_score.std()
gcb = build(gc, HORIZON_MONTHS)
print(f"GC6-74: {int((gcb.progressor==1).sum())} progressors, "
      f"{int((gcb.progressor==0).sum())} contacts; contacts with tfe: {gcb[gcb.progressor==0].tfe.notna().sum()}")
print(f"  samples={len(gcb)} subjects={gcb.subject.nunique()}")

cph_s, d_s = fit_cox(gcb, ["score_z"])
results["gc674_score_only"] = summarise(cph_s, d_s, "GC6-74, score only (subject-clustered)")
cph_b, d_b = fit_cox(gcb, ["age", "sex_bin"])
results["gc674_baseline_age_sex"] = summarise(cph_b, d_b, "GC6-74, age+sex baseline")
cph_f, d_f = fit_cox(gcb, ["score_z", "age", "sex_bin"])
results["gc674_baseline_plus_score"] = summarise(cph_f, d_f, "GC6-74, age+sex+score")

print("\n=== PRIMARY: GC6-74 Cox (data-derived censoring, 24-mo horizon) ===")
for k in ["gc674_score_only", "gc674_baseline_age_sex", "gc674_baseline_plus_score"]:
    r = results[k]
    extra = (f"HR/SD={r['HR_per_SD_score']:.3f} (95% CI {r['HR_ci95'][0]:.3f}-{r['HR_ci95'][1]:.3f}, p={r['p']:.4f})"
             if "HR_per_SD_score" in r else "(no score term)")
    print(f"  {r['label']}: n={r['n']} events={r['n_events']} C={r['concordance']:.3f}  {extra}")

# ===== SENSITIVITY 1: horizon sweep (GC6-74, score only) =====
results["gc674_horizon_sweep"] = {}
print("\n=== SENSITIVITY: follow-up horizon (GC6-74, score only) ===")
for H in [18.0, 24.0, 30.0]:
    cph_h, d_h = fit_cox(build(gc, H), ["score_z"])
    s = summarise(cph_h, d_h, f"horizon {H:.0f} mo")
    results["gc674_horizon_sweep"][f"{H:.0f}mo"] = s
    print(f"  {H:.0f} mo: HR/SD={s['HR_per_SD_score']:.3f} "
          f"(95% CI {s['HR_ci95'][0]:.3f}-{s['HR_ci95'][1]:.3f}, p={s['p']:.4f}) C={s['concordance']:.3f}")

# ===== SENSITIVITY 2: pooled GC6-74 + ACS (ACS contacts censored at 24 mo, flat assumption) =====
pool = pm[pm.cohort.isin(["GSE94438", "GSE79362"])].copy()
pool["score_z"] = (pool.oof_score - pool.oof_score.mean()) / pool.oof_score.std()
# ACS contacts have no tfe -> assign tfe=0 so censoring = full 24-mo window (stated assumption)
acs_contact = (pool.cohort == "GSE79362") & (pool.progressor == 0)
pool.loc[acs_contact, "tfe"] = pool.loc[acs_contact, "tfe"].fillna(0.0)
poolb = build(pool, HORIZON_MONTHS)
cph_p, d_p = fit_cox(poolb, ["score_z"])
results["pooled_gc674_acs_score_only"] = summarise(cph_p, d_p,
    "Pooled GC6-74+ACS, score only (ACS contacts censored at 24 mo, assumption)")
rp = results["pooled_gc674_acs_score_only"]
print("\n=== SENSITIVITY: pooled GC6-74 + ACS (ACS contacts censored at 24 mo; assumption) ===")
print(f"  n={rp['n']} events={rp['n_events']} C={rp['concordance']:.3f}  "
      f"HR/SD={rp['HR_per_SD_score']:.3f} (95% CI {rp['HR_ci95'][0]:.3f}-{rp['HR_ci95'][1]:.3f}, p={rp['p']:.4f})")

# save survival table (GC6-74 primary) + results
gcb[["gsm","cohort","subject","stage","progressor","event","duration","tfe","oof_score","score_z","age","sex"]].to_csv(
    os.path.join(RES, "cox_survival_table_gc674.csv"), index=False)
json.dump(results, open(os.path.join(RES, "progression_cox.json"), "w"), indent=1)
print("\nwrote results/progression_cox.json and results/cox_survival_table_gc674.csv")
