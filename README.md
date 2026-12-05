# TB infection-staging by fuzzy soft-membership

Leak-free, interpretable fuzzy **soft-membership** transcriptomic score that places a
whole-blood sample on the latent → active tuberculosis continuum, predicts progression to
active TB, is audited for blood cell-composition confounding, and is tested across cohorts
and across infections. Target journal: *International Journal of Molecular Sciences* (IJMS).

> Status: all experiments complete. Manuscript not yet drafted (pending the IJMS template).
> Author: Dr. Asif Hassan Syed (SAH-ML). Data are public (NCBI GEO); see Data availability.

## Method in one paragraph
A `SoftMembershipGrader` is fitted **on training folds only**: per-gene z-score, supervised
gene selection by |Spearman| with the ordinal stage (top 150 genes), ordered class prototypes
(control → LTBI → incipient/subclinical → active), and fuzzy c-means membership (fuzzifier
m = 2). The continuous score is the membership-weighted expected stage (0–3). Cross-cohort
transfer freezes the discovery gene set and prototypes and standardises each new cohort within
itself. See `code/utils_softmembership.py`.

## Headline results (every number is in `results/`)
- **Stage recovery (leak-free CV):** Spearman 0.59 (random CV 0.592 ± 0.044; subject-grouped 0.589 ± 0.056).
- **Progression (subject-grouped out-of-fold):** AUROC 0.86 (≤90 d), 0.71 (≤180 d), 0.73 (≤360 d), 0.67 (ever/never); AUPRC far above prevalence.
- **Cox (reconstructed censoring):** GC6-74 HR per SD 1.71 (95% CI 1.31–2.24), concordance 0.64, stable across 18/24/30-month horizons; pooled GC6-74+ACS HR 2.05 (ACS censoring window-assumed, sensitivity only).
- **Composition robustness:** axis is composition-correlated (median |ρ| to neutrophils 0.64) but adds AUROC beyond the ABIS cell panel in near-term windows (+0.21 at 90 d, +0.11 at 360 d; not significant at full follow-up); neutrophil-adjusted stage recovery 0.606 → 0.580.
- **Benchmark:** soft score comparable to Sweeney3/RISK6/RISK11 near-term, behind RISK6/RISK11 at longer horizons (those signatures derived from ACS/GC6-74 — home turf).
- **Transfer:** frozen-axis stage recovery Kaforou 0.77, Berry 0.75, Leicester 0.69/0.64; paediatric active-vs-latent **triage** AUROC 0.90/0.89 (not progression); ACS-only transfer fails (0.04) — reported honestly.
- **Cross-domain:** TB treatment score falls DX→wk24 (Spearman −0.51, p 1.3e−14); influenza rises acutely and resolves; COVID separated from control but severity flat (ρ 0.19; SOFA 0.05) — an acute-response axis, not a severity meter.
- **Negative control:** a single ordered axis fits TB (discriminant-1 share 0.375) but not unordered pathogens (0.117), though pathogens are strongly separable (classifier AUROC 0.84).

See `RESULTS_SUMMARY.md` for the full table with CIs and the honest caveats.

## Repository layout
```
code/                 analysis pipeline (run in the order below)
  utils_softmembership.py   the method (leak-free grader)
  00_load_cores_master.py   build discovery/progression arrays from the master
  04_cv_staging.py          leak-free stage recovery (random + subject-grouped)
  05_progression.py         windowed AUROC + bootstrap CI + out-of-fold score
  10_progression_cox.py     Cox with reconstructed per-contact censoring + sensitivities
  09_composition_audit.py   ABIS+MCP, leak-free incremental test, residualised score
  08_make_figures.py        all 7 figures at 600 dpi (PNG + TIFF)
  deconvolution_guard.py / extend_fairbench.py / age_rnaquality_guards.py / phase1_pipeline.py
                            reused CORES tools (published methods: ABIS, MCP-counter, incremental AUROC)
reference/            ABIS matrices, MCP_genes.txt, HGNC maps (from the CORES master)
data/
  master/             expr_merged_v4_8cohorts.parquet + label CSVs  (NOT in git; see data/README_DATA.md)
  processed/          derived arrays + metadata (small CSVs kept; large .npy regenerable)
figures/              figure1..figure7, each as .png and .tiff (600 dpi)
results/              every quoted number as JSON/CSV
analysis/             full executed-notebook record (notebook.ipynb, log.md, packages.txt)
```
The phase-2 analyses (GEO pulls for Section 5b, benchmark, external transfer, cross-domain,
negative control, gene axis, composition-audit fixes) were executed as recorded in
`analysis/notebook.ipynb`; their exact code and outputs are there verbatim.

## Reproduce
1. `pip install -r requirements.txt` (scikit-learn is pinned to 1.5.2 so numbers reproduce).
2. Place the CORES master files in `data/master/` (see `data/README_DATA.md`).
3. `cd code && python 00_load_cores_master.py` then `04`, `05`, `10`, `09`.
4. Phase-2 (GEO) steps need network and the metadata/matrices listed in `data/README_DATA.md`;
   the exact code is in `analysis/notebook.ipynb`.
5. `python 08_make_figures.py` regenerates all figures from `results/`.

## Data availability
All raw data are public on NCBI GEO. TB cohorts (in the master): GSE79362, GSE94438, GSE19491,
GSE37250, GSE107991, GSE107994, GSE39939, GSE39940. Section-5b cohorts: GSE89403 (TB treatment),
GSE68310 (influenza), GSE157103 (COVID-19), GSE6269 (multi-pathogen control).
NCBI disclaimer: https://www.ncbi.nlm.nih.gov/home/about/policies/

## License
MIT (see LICENSE). Please cite the manuscript when it is published.
