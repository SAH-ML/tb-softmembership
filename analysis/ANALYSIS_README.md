> Not checked for safety: opening or running these files can run code on your computer.

---

# TB infection-staging by fuzzy soft-membership — analysis record

This folder is the complete executed record (notebook, log, environment lock, output files)
of the computational analysis for the TB soft-membership staging/progression study
(target: IJMS). It accompanies the `tb-softmembership/` repository, whose `code/` holds the
cleaned, re-runnable scripts and `results/` holds every quoted number as JSON/CSV.

## Question
Can a leak-free, interpretable fuzzy soft-membership transcriptomic score place a person on
the latent-to-active TB continuum, predict progression to active TB, carry signal beyond
blood cell composition, and behave specifically (acute-infection response, not a generic
severity meter)?

## Data
- CORES master archive (user-provided): merged whole-blood expression matrix
  (13,527 genes x 2,528 samples, 8 GEO TB cohorts), sample labels, covariates, and the
  ABIS/MCP-counter reference files. Used as-is; no fresh pull for the TB staging/progression work.
- Section 5b cohorts pulled as metadata/processed matrices from NCBI GEO via the
  omics-datasets skill: GSE89403 (TB treatment), GSE68310 (influenza), GSE157103 (COVID),
  GSE6269 (discrete multi-pathogen negative control). GSE94438/GSE79362 sample characteristics
  were pulled to reconstruct per-contact censoring times for the Cox model.

## What was done (high level)
- Leak-free fuzzy soft-membership grader (per-gene z-score, Spearman gene selection top-150,
  ordered prototypes, fuzzy c-means) fitted on training folds only.
- Stage recovery by repeated stratified CV and subject-grouped CV.
- Prospective progression prediction: subject-grouped out-of-fold score, windowed AUROC
  (90/180/360 d, ever/never) with bootstrap CI, AUPRC, and a Cox model with per-contact
  censoring reconstructed from GEO (GC6-74 fully data-derived; ACS window-assumed sensitivity).
- Composition robustness: ABIS + MCP-counter cell estimates, gene-cell correlation
  distribution, leak-free incremental AUROC/AUPRC (cells vs score vs both) with CI,
  residualised-score AUROC, neutrophil-adjusted stage recovery.
- Benchmark vs Sweeney3 / RISK6 / RISK11 (re-estimated by logistic regression on the same
  leak-free CV; circularity to ACS/GC6-74 noted).
- External validation / frozen-axis transfer (leave-one-cohort-out stage recovery; paediatric
  active-vs-latent triage).
- Cross-domain: TB treatment monotonicity, influenza time course, COVID severity.
- Negative control: discriminant-dimensionality (design B) and privileged-ordering (design A).
- Gene axis: ranked signed genes with interferon/immune and known-signature annotation.
- All 7 manuscript figures at 600 dpi (PNG + TIFF).

## Caveats (honest)
- The staging axis is strongly composition-correlated (median |Spearman| to neutrophils ~0.64);
  the defensible claim is added predictive information BEYOND composition in the near-term
  windows, not biological independence.
- The soft score is comparable to published signatures near-term but behind RISK6/RISK11 at
  longer horizons; the contribution is the interpretable ordered axis + composition-robustness
  + staging + cross-domain behaviour, not a raw-AUC win. Those signatures are on home turf
  (derived from ACS/GC6-74).
- ACS contributes no per-contact follow-up time in GEO; its Cox censoring is window-assumed
  (sensitivity only). GC6-74 censoring is fully data-derived.
- Paediatric 0.90 is active-vs-latent TRIAGE, not progression prediction.
- Two earlier negative-control metrics were invalid and are documented as such; design B is the
  valid one.
- The manuscript itself has not been drafted (pending the IJMS template).

---

- `notebook.ipynb`: every cell's code and results (5 of 56 cells failed or were stopped)
- `log.md`: what ran, by time
- `packages.txt`: the packages that the cells could import
- `outputs/`: 69 files that the cells wrote; 1 not copied (`log.md` says why)
- Input data isn't included, except any in `outputs/`. The code names `/mnt/user-data/uploads/TB_CORES_study_master.zip` and `/root/.claude/plugins/synced/ACCOUNT-ID-REMOVED/sci-bio-omics-datasets/skills/sci-bio-omics-datasets` (ACCOUNT-ID-REMOVED stands for an account's folder, so that path is not as the cell had it)
