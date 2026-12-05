"""Build discovery (staging) and progression arrays from the CORES master matrix,
without any fresh GEO pull (Section 9.7a of the plan).

Deviation from the plan handoff (documented): subject_id is exported into both
meta files so the progression test (05) and composition audit (09) can hold whole
subjects out of both the grader fit and the evaluation (leak-free). subject_id is
missing for the cross-sectional microarray samples; there each gsm is its own
subject. No value is invented.
"""
import numpy as np, pandas as pd, os

HERE = os.path.dirname(os.path.abspath(__file__))
MASTER = os.path.join(HERE, "..", "data", "master")
PROC = os.path.join(HERE, "..", "data", "processed")
os.makedirs(PROC, exist_ok=True)

X = pd.read_parquet(os.path.join(MASTER, "expr_merged_v4_8cohorts.parquet"))  # genes x samples, log2
lab = pd.read_csv(os.path.join(MASTER, "tb_sample_labels_v4_withexpr.csv"))
lab = lab[lab.gsm.isin(X.columns)].copy()

# subject grouping: use subject_id where present, else the gsm itself
lab["subject"] = lab["subject_id"].astype("object")
lab.loc[lab["subject"].isna(), "subject"] = lab.loc[lab["subject"].isna(), "gsm"]

STATUS = {"control": 0, "LTBI": 1, "incipient": 2, "subclinical": 2, "active": 3}
lab["stage_y"] = lab["stage"].map(STATUS)

# ---- discovery staging set: compendium, HIV-negative/unknown, staging stages only ----
comp = lab[(lab.set_role == "compendium") & (lab.hiv != "positive") & lab.stage_y.notna()].copy()

# ---- progression set: incipient/subclinical (progressor=1) vs nonprogressor_contact (0) ----
prog = lab[(lab.set_role == "compendium") & (lab.hiv != "positive") &
           (lab.stage.isin(["incipient", "subclinical", "nonprogressor_contact"]))].copy()
prog["progressor"] = prog.stage.isin(["incipient", "subclinical"]).astype(int)
prog["time_to_tb_days"] = prog["months_to_tb"].astype(float) * 30.44   # NaN for contacts

def arr(df):
    return X[df.gsm.tolist()].T.values.astype(float)   # samples x genes, gene order = X.index

np.save(os.path.join(PROC, "discovery_X.npy"), arr(comp))
np.save(os.path.join(PROC, "discovery_y.npy"), comp["stage_y"].values.astype(int))
comp[["gsm", "cohort", "subject", "stage", "stage_y"]].to_csv(
    os.path.join(PROC, "discovery_meta.csv"), index=False)

np.save(os.path.join(PROC, "prog_X.npy"), arr(prog))
prog[["gsm", "cohort", "subject", "stage", "progressor", "time_to_tb_days"]].to_csv(
    os.path.join(PROC, "prog_meta.csv"), index=False)

# gene order so axis genes map back to symbols
pd.Series(list(X.index)).to_csv(os.path.join(PROC, "gene_order.csv"), index=False, header=["gene"])

print("discovery X:", arr(comp).shape, " stages:", dict(comp.stage_y.value_counts().sort_index()))
print("progression X:", arr(prog).shape, " positives:", int(prog.progressor.sum()),
      " contacts:", int((prog.progressor == 0).sum()))
print("discovery subjects:", comp.subject.nunique(), " progression subjects:", prog.subject.nunique())
print("built discovery/progression arrays from the CORES master")
