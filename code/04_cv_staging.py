"""Leak-free stage recovery (Section 7.1 / plan 9.2).

Primary = the plan's method: RepeatedStratifiedKFold (5 folds x 10 repeats),
grader fit on train folds only, held-out Spearman(score, ordinal stage).

Cross-check = subject-grouped StratifiedGroupKFold (5 folds x 10 repeats): the
discovery set contains longitudinal ACS/GC6-74 subjects, so grouping by subject
removes any same-subject leakage across folds. Both are reported.
"""
import numpy as np, pandas as pd, os
from scipy.stats import spearmanr
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold
from utils_softmembership import SoftMembershipGrader

HERE = os.path.dirname(os.path.abspath(__file__))
PROC = os.path.join(HERE, "..", "data", "processed")
RES = os.path.join(HERE, "..", "results"); os.makedirs(RES, exist_ok=True)

X = np.load(os.path.join(PROC, "discovery_X.npy"))
y = np.load(os.path.join(PROC, "discovery_y.npy"))
meta = pd.read_csv(os.path.join(PROC, "discovery_meta.csv"))
groups = meta["subject"].values

# ---- primary: plan's ungrouped RepeatedStratifiedKFold ----
rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=0)
rhos = []
for tr, te in rskf.split(X, y):
    g = SoftMembershipGrader(n_genes=150, m=2.0).fit(X[tr], y[tr])
    s_te, _ = g.transform(X[te])
    rhos.append(spearmanr(s_te, y[te]).correlation)
rhos = np.array(rhos)
print(f"[plan, ungrouped 5x10] held-out stage-recovery Spearman: mean {rhos.mean():.3f} sd {rhos.std():.3f}")

# ---- cross-check: subject-grouped ----
grhos = []
for rep in range(10):
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep)
    for tr, te in sgkf.split(X, y, groups):
        g = SoftMembershipGrader(n_genes=150, m=2.0).fit(X[tr], y[tr])
        s_te, _ = g.transform(X[te])
        grhos.append(spearmanr(s_te, y[te]).correlation)
grhos = np.array(grhos)
print(f"[subject-grouped 5x10]  held-out stage-recovery Spearman: mean {grhos.mean():.3f} sd {grhos.std():.3f}")

pd.DataFrame({"fold_rho_ungrouped": pd.Series(rhos),
             "fold_rho_grouped": pd.Series(grhos)}).to_csv(
    os.path.join(RES, "cv_stage_recovery.csv"), index=False)

import json
json.dump({"ungrouped_mean": float(rhos.mean()), "ungrouped_sd": float(rhos.std()),
           "grouped_mean": float(grhos.mean()), "grouped_sd": float(grhos.std()),
           "n_folds_each": int(len(rhos))},
          open(os.path.join(RES, "cv_stage_recovery.json"), "w"), indent=1)
