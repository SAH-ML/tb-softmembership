"""Cell-composition robustness audit (Section 7.8 / plan 9.7b).

Published methods only: ABIS (Monaco et al., Cell Reports 2019) NNLS deconvolution
and MCP-counter (Becht et al., Genome Biology 2016), via the reused CORES script
deconvolution_guard.py; partial Spearman from age_rnaquality_guards.py; incremental
AUROC (DeLong-type comparison) with a subject-level bootstrap CI.

Deviation from plan 9.7b (documented): the score-level incremental progression test
is made leak-free and consistent with 05 -- it uses the leak-free out-of-fold soft
score (prog_oof_score.npy) and fits the cells-only / cells+score logistic models by
subject-grouped out-of-fold CV, instead of the in-sample fit in the handoff draft.
Gene-level correlations and the raw-vs-adjusted stage-recovery pair are descriptive
and use the in-sample score.
"""
import numpy as np, pandas as pd, os, json
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression, LinearRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
import deconvolution_guard as dg
from age_rnaquality_guards import partial_spearman
from utils_softmembership import SoftMembershipGrader

HERE = os.path.dirname(os.path.abspath(__file__))
MASTER = os.path.join(HERE, "..", "data", "master")
REF = os.path.join(HERE, "..", "reference")
PROC = os.path.join(HERE, "..", "data", "processed")
RES = os.path.join(HERE, "..", "results"); os.makedirs(RES, exist_ok=True)

Xg = pd.read_parquet(os.path.join(MASTER, "expr_merged_v4_8cohorts.parquet"))  # genes x samples (log2)
genes_order = list(Xg.index)

# ---- 1. cell-composition estimates (two published methods) ----
mcp = dg.load_mcp(os.path.join(REF, "MCP_genes.txt"))
mcp_scores = dg.mcpcounter(Xg, mcp)                       # samples x populations (log2 marker means)
print("MCP populations:", list(mcp_scores.columns))
assert "Neutrophils" in mcp_scores.columns, "MCP Neutrophils column missing"
neutro = mcp_scores["Neutrophils"]

sig = dg.load_abis_sig(os.path.join(REF, "ABIS_sigmatrixRNAseq.txt"))
print("ABIS signature:", sig.shape[0], "genes x", sig.shape[1], "cell types")
abis_prop_full = dg.abis(np.power(2.0, Xg) - 1.0, sig)    # samples x 17 subsets (linear proxy)
cells_full = dg.collapse_abis(abis_prop_full)            # samples x coarse cell types
print("ABIS coarse cell types:", list(cells_full.columns))

# ---- 2. soft-membership axis fit on discovery (in-sample gene list for interpretation) ----
dX = np.load(os.path.join(PROC, "discovery_X.npy")); dy = np.load(os.path.join(PROC, "discovery_y.npy"))
dmeta = pd.read_csv(os.path.join(PROC, "discovery_meta.csv"))
grader = SoftMembershipGrader(150, 2.0).fit(dX, dy)
axis_genes = [genes_order[i] for i in grader.genes_]
# in-sample full-matrix score (descriptive use only)
score_all = pd.Series(grader.transform(Xg.T.values.astype(float))[0], index=Xg.columns)

# ---- 3. gene-level audit: each axis gene vs each cell type (MCP) ----
gene_cell = {}
for g in axis_genes:
    gv = Xg.loc[g]
    gene_cell[g] = {pop: float(spearmanr(gv.values, mcp_scores[pop].reindex(gv.index).values).correlation)
                    for pop in mcp_scores.columns}
pd.DataFrame(gene_cell).T.to_csv(os.path.join(RES, "axis_gene_celltype_spearman.csv"))
n_neutro = sum(1 for g in axis_genes if abs(gene_cell[g].get("Neutrophils", 0)) >= 0.4)
mcp_marker_set = set(mcp["gene"])
n_markers = sum(1 for g in axis_genes if g in mcp_marker_set)
print(f"axis genes strongly neutrophil-tracking (|rho|>=0.4): {n_neutro}/{len(axis_genes)}")
print(f"axis genes that are themselves MCP deconvolution markers: {n_markers}/{len(axis_genes)}")

# ---- 4. score vs neutrophil (descriptive, discovery set, in-sample score) ----
s_disc = score_all.loc[dmeta.gsm].values
rho_score_neutro = float(spearmanr(s_disc, neutro.loc[dmeta.gsm].values).correlation)
print(f"score vs neutrophil-marker score Spearman (discovery): {rho_score_neutro:.3f}")

# ---- 5. LEAK-FREE incremental progression prediction: cells vs score vs both ----
pm = pd.read_csv(os.path.join(PROC, "prog_meta.csv"))
p_subj = pm["subject"].values
oof_score = np.load(os.path.join(PROC, "prog_oof_score.npy"))   # leak-free soft score from 05
C_all = cells_full.loc[pm.gsm].values                          # ABIS coarse proportions

def oof_logit(Xmat, y, subj, repeats=10, nsplit=5):
    pred = np.zeros(len(y)); seen = np.zeros(len(y))
    for rep in range(repeats):
        for tr, te in StratifiedGroupKFold(nsplit, shuffle=True, random_state=rep).split(Xmat, y, subj):
            m = LogisticRegression(max_iter=2000).fit(Xmat[tr], y[tr])
            pred[te] += m.predict_proba(Xmat[te])[:, 1]; seen[te] += 1
    return pred / seen

def oof_residual_score(C, s, subj, nsplit=5):
    # regress score on cells within folds, keep the test-fold residual (leak-free)
    from sklearn.model_selection import GroupKFold
    res = np.zeros(len(s)); seen = np.zeros(len(s))
    for tr, te in GroupKFold(nsplit).split(C, s, subj):
        lr = LinearRegression().fit(C[tr], s[tr])
        res[te] += s[te] - lr.predict(C[te]); seen[te] += 1
    return res / seen

def boot_gain_ci(y, both_pred, cells_pred, subj, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    ug = np.unique(subj); idx_by = {g: np.where(subj == g)[0] for g in ug}
    gains = []
    for _ in range(n_boot):
        pick = rng.choice(ug, len(ug), replace=True)
        idx = np.concatenate([idx_by[g] for g in pick]); yy = y[idx]
        if len(np.unique(yy)) < 2: continue
        gains.append(roc_auc_score(yy, both_pred[idx]) - roc_auc_score(yy, cells_pred[idx]))
    gains = np.array(gains)
    return float(np.percentile(gains, 2.5)), float(np.percentile(gains, 97.5)), float((1+np.sum(gains <= 0))/(len(gains)+1))

prog = pm["progressor"].values.astype(int)
ttt = pm["time_to_tb_days"].values.astype(float)
incr = {}
def endpoint_mask(w):
    if w == "full": return np.ones(len(pm), bool), prog.copy()
    pos = (prog == 1) & (ttt <= w); drop = (prog == 1) & (~(ttt <= w))
    return ~drop, pos.astype(int)

for w in [90, 180, 360, "full"]:
    keep, yv = endpoint_mask(w); yv = yv[keep]
    C = C_all[keep]; s = oof_score[keep].reshape(-1, 1); subj = p_subj[keep]
    cells_pred = oof_logit(C, yv, subj)
    both_pred = oof_logit(np.hstack([C, s]), yv, subj)
    a_cells = roc_auc_score(yv, cells_pred)
    a_score = roc_auc_score(yv, oof_score[keep])          # leak-free score alone
    a_both = roc_auc_score(yv, both_pred)
    resid = oof_residual_score(C, oof_score[keep], subj)
    a_resid = roc_auc_score(yv, resid)
    lo, hi, p = boot_gain_ci(yv, both_pred, cells_pred, subj)
    incr[str(w)] = {"cells_only": float(a_cells), "score_only": float(a_score), "both": float(a_both),
                    "incremental_gain_both_minus_cells": float(a_both - a_cells),
                    "gain_ci95": [lo, hi], "gain_p_le_0": p, "residual_score_auc": float(a_resid),
                    "n_pos": int(yv.sum()), "n_neg": int((yv == 0).sum())}
    tag = "full follow-up" if w == "full" else f"{w}d"
    print(f"[{tag:>14}] cells {a_cells:.3f}  score {a_score:.3f}  both {a_both:.3f}  "
          f"(+{a_both-a_cells:.3f}, CI {lo:.3f}-{hi:.3f}, p={p:.3f})  residual {a_resid:.3f}")

# ---- 6. neutrophil-adjusted stage recovery (partial Spearman, in-sample descriptive) ----
raw_rho = float(spearmanr(s_disc, dmeta.stage_y).correlation)
adj_rho = partial_spearman(s_disc, dmeta.stage_y.values.astype(float), neutro.loc[dmeta.gsm].values)
print(f"stage recovery (in-sample): raw {raw_rho:.3f}  neutrophil-adjusted {float(adj_rho):.3f}")

json.dump({"rho_score_neutro_discovery": rho_score_neutro, "n_axis_genes": len(axis_genes),
           "n_axis_genes_neutro_tracking": n_neutro, "n_axis_genes_are_mcp_markers": n_markers,
           "incremental": incr, "stage_recovery_insample_raw": raw_rho,
           "stage_recovery_insample_neutro_adjusted": float(adj_rho),
           "abis_coarse_celltypes": list(cells_full.columns)},
          open(os.path.join(RES, "composition_audit.json"), "w"), indent=1)
print("\nwrote results/composition_audit.json and results/axis_gene_celltype_spearman.csv")
