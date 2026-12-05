"""Prospective progression prediction (Section 7.2 / plan 9.3) -- the headline test.

The plan's 9.3 draft read progression columns from discovery_meta.csv; those columns
live in prog_meta.csv (built by 00). This script realises the documented design:

  - The soft-membership staging axis is fit on the discovery staging set.
  - It is applied to the progression set (incipient/subclinical = progressor,
    nonprogressor_contact = non-progressor) to produce a continuous score.
  - LEAK-FREE: subject-grouped out-of-fold. For each fold, whole progression
    subjects are held out AND removed from the discovery grader-fit set, so no
    test subject touches the grader. Scores are averaged over 10 repeats.

Metrics: windowed ROC-AUC (90/180/360 d) and ever-progressor ("full follow-up"),
each with a subject-level bootstrap 95% CI. Cox: a time-to-event Cox across
progressors + censored contacts needs per-contact follow-up times, which the master
label table does not carry (months_to_tb is NaN for all contacts); that model is
marked [VALUE NEEDED]. A progressors-only Cox (score vs time-to-TB) is reported as
a supporting descriptive.
"""
import numpy as np, pandas as pd, os, json
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from utils_softmembership import SoftMembershipGrader

HERE = os.path.dirname(os.path.abspath(__file__))
PROC = os.path.join(HERE, "..", "data", "processed")
RES = os.path.join(HERE, "..", "results"); os.makedirs(RES, exist_ok=True)

dX = np.load(os.path.join(PROC, "discovery_X.npy"))
dy = np.load(os.path.join(PROC, "discovery_y.npy"))
dmeta = pd.read_csv(os.path.join(PROC, "discovery_meta.csv"))
d_subj = dmeta["subject"].values

pX = np.load(os.path.join(PROC, "prog_X.npy"))
pm = pd.read_csv(os.path.join(PROC, "prog_meta.csv"))
p_subj = pm["subject"].values
prog = pm["progressor"].values.astype(int)
ttt = pm["time_to_tb_days"].values.astype(float)

# ---- leak-free subject-grouped out-of-fold scoring, averaged over repeats ----
N = len(pm); REPEATS = 10; NSPLIT = 5
oof = np.zeros(N); seen = np.zeros(N)
for rep in range(REPEATS):
    sgkf = StratifiedGroupKFold(n_splits=NSPLIT, shuffle=True, random_state=rep)
    for tr, te in sgkf.split(pX, prog, p_subj):
        test_subjects = set(p_subj[te])
        keep = ~pd.Series(d_subj).isin(test_subjects).values   # discovery minus test subjects
        g = SoftMembershipGrader(n_genes=150, m=2.0).fit(dX[keep], dy[keep])
        s_te, _ = g.transform(pX[te])
        oof[te] += s_te; seen[te] += 1
oof = oof / seen   # mean OOF score per progression sample
np.save(os.path.join(PROC, "prog_oof_score.npy"), oof)

def boot_ci(yv, sv, subj, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    ug = np.unique(subj); idx_by = {g: np.where(subj == g)[0] for g in ug}
    vals = []
    for _ in range(n_boot):
        pick = rng.choice(ug, len(ug), replace=True)
        idx = np.concatenate([idx_by[g] for g in pick])
        yy = yv[idx]
        if len(np.unique(yy)) < 2:
            continue
        vals.append(roc_auc_score(yy, sv[idx]))
    vals = np.array(vals)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

results = {}
# windowed: positive if progressor & time<=w; drop progressors with time>w or NaN time; contacts=neg
for w in [90, 180, 360]:
    pos = (prog == 1) & (ttt <= w)
    drop = (prog == 1) & (~(ttt <= w))   # progressors beyond window OR missing time
    keep = ~drop
    yv = pos[keep].astype(int); sv = oof[keep]; subj = p_subj[keep]
    auc = roc_auc_score(yv, sv)
    lo, hi = boot_ci(yv, sv, subj)
    results[f"auc_{w}d"] = {"auc": float(auc), "ci95": [lo, hi],
                            "n_pos": int(yv.sum()), "n_neg": int((yv == 0).sum())}
    print(f"progression AUC within {w:>3}d: {auc:.3f}  (95% CI {lo:.3f}-{hi:.3f})  "
          f"pos={int(yv.sum())} neg={int((yv==0).sum())}")

# ever-progressor (full follow-up): all progressors vs contacts
yv = prog.astype(int); sv = oof; subj = p_subj
auc = roc_auc_score(yv, sv); lo, hi = boot_ci(yv, sv, subj)
results["auc_full_followup"] = {"auc": float(auc), "ci95": [lo, hi],
                                "n_pos": int(yv.sum()), "n_neg": int((yv == 0).sum())}
print(f"progression AUC full follow-up (ever vs never): {auc:.3f}  (95% CI {lo:.3f}-{hi:.3f})  "
      f"pos={int(yv.sum())} neg={int((yv==0).sum())}")

# ---- Cox ----
# Main model (progression vs censored contacts) needs per-contact follow-up times.
results["cox_progression_vs_contact"] = "[VALUE NEEDED] per-contact follow-up/censoring times "\
    "not present in master (months_to_tb is NaN for all 565 contacts); time-to-event Cox "\
    "across progressors + censored contacts cannot be fit without them."
print("\nCox (progression vs censored contact): " + results["cox_progression_vs_contact"])

# Supporting: progressors-only Cox, time-to-TB vs standardised OOF score
try:
    from lifelines import CoxPHFitter
    mpos = (prog == 1) & np.isfinite(ttt)
    sc = oof[mpos]; sc = (sc - sc.mean()) / sc.std()
    df = pd.DataFrame({"duration": ttt[mpos], "event": 1, "score_z": sc})
    cph = CoxPHFitter().fit(df, "duration", "event")
    hr = float(np.exp(cph.params_["score_z"]))
    ci = np.exp(cph.confidence_intervals_.loc["score_z"].values)
    cidx = float(cph.concordance_index_)
    results["cox_progressors_only"] = {"n": int(mpos.sum()), "HR_per_SD_score": hr,
        "HR_ci95": [float(ci[0]), float(ci[1])], "concordance": cidx,
        "note": "among progressors only; HR>1 = higher staging score -> shorter time to TB"}
    print(f"Cox (progressors only, n={int(mpos.sum())}): HR per SD score = {hr:.3f} "
          f"(95% CI {ci[0]:.3f}-{ci[1]:.3f}), concordance {cidx:.3f}")
except Exception as e:
    results["cox_progressors_only"] = f"[ERROR] {e}"
    print("progressors-only Cox failed:", e)

json.dump(results, open(os.path.join(RES, "progression.json"), "w"), indent=1)
print("\nwrote results/progression.json")
