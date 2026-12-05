# Results summary and revision map

Every number below traces to a file in `results/`. Figures in `figures/` (PNG + TIFF, 600 dpi).
This file is the map for revisions: find the claim, the number, its source file and figure, and
the honest caveat.

## 1. Stage recovery — `results/cv_stage_recovery.json`, Figure 2
- Random CV Spearman 0.592 ± 0.044; subject-grouped CV 0.589 ± 0.056 (5 folds × 10 repeats).
- Interpretation: the ordered axis is recovered leak-free; subject grouping changes nothing, so no same-subject leakage.

## 2. Progression prediction — `results/progression.json`, `results/table3_progression.csv`, Figure 3
Subject-grouped out-of-fold soft score vs the 565 non-progressor contacts; subject-bootstrap 95% CI.
- ≤90 d: AUROC 0.856 (0.719–0.967), AUPRC 0.50, 18 positives
- ≤180 d: 0.710 (0.623–0.791), AUPRC 0.38, 57 positives
- ≤360 d: 0.733 (0.668–0.794), AUPRC 0.46, 105 positives
- ever/never: 0.674 (0.612–0.730), AUPRC 0.48, 178 positives
- Counts: 743 progression samples / 535 subjects; 178 progressor samples / 117 subjects; 565 contact samples / 418 subjects.

## 3. Cox — `results/progression_cox.json`, `results/cox_survival_table_gc674.csv`, Figure 3c
Per-contact censoring reconstructed from GEO sample characteristics (validated: GC6-74 sample-to-TB matches the master exactly).
- GC6-74 (data-derived censoring): HR per SD 1.71 (1.31–2.24), p 8.5e−5, concordance 0.638; age+sex baseline concordance 0.486 (chance); +score → 0.643.
- Horizon sweep: HR 1.49 (18 mo) / 1.71 (24 mo) / 1.74 (30 mo), all significant.
- Pooled GC6-74+ACS: HR 2.05 (1.58–2.66) — SENSITIVITY ONLY (ACS contacts censored at the 24-month window; ACS has no per-contact time in GEO).

## 4. Composition robustness — `results/composition_audit.json`, `results/composition_audit_fixes.json`, `results/axis_gene_celltype_spearman.csv`, Figure 7
- Gene level: median |Spearman| to neutrophils 0.64 (quartiles 0.47–0.73); robust across thresholds.
- Incremental AUROC = **combined (cells+score) − cells-only**, bootstrap CI; residualised-RNA-only AUROC reported SEPARATELY: 90 d gain +0.21 (0.11–0.33); 180 d +0.076 (0.001–0.157); 360 d +0.106 (0.042–0.167); full +0.028 (−0.021–0.072, not significant).
- Per-AUROC CIs and AUPRC for cells/score/both in `composition_audit_fixes.json`.
- Neutrophil-adjusted stage recovery: raw 0.606 → adjusted 0.580.
- **Framing (reviewer point):** claim is "adds predictive information beyond composition" in near-term windows, NOT "biologically independent of composition." Composition shifts are themselves TB biology.

## 5. Benchmark vs published signatures — `results/benchmark_signatures.json`, Figure 3d
Signatures re-estimated by logistic regression on their published gene sets, same leak-free subject-grouped CV.
- ≤90 d: soft 0.856 vs Sweeney3 0.886, RISK6 0.855, RISK11 0.892 (differences mostly not significant).
- longer windows: soft BEHIND RISK6/RISK11 (e.g. full: soft 0.674 vs RISK6 0.753, significant).
- **Caveat:** RISK6/RISK11/ACS-derived signatures were developed on ACS/GC6-74, the cohorts used here, so the comparison is on their home turf and favours them. The contribution of this work is interpretability + ordered axis + composition-robustness + staging + cross-domain, not a raw-AUC win.

## 6. External validation / transfer — `results/external_transfer.json`, Figure 4
- Frozen-axis leave-one-cohort-out stage recovery: Kaforou (GSE37250) 0.77, Berry (GSE19491) 0.75, Leicester (GSE107991) 0.69, (GSE107994) 0.64.
- ACS-only (GSE79362) 0.04 — transfer FAILURE, reported honestly (that cohort has only silent-vs-active, no control/LTBI anchor).
- Paediatric (GSE39939/40) active-vs-latent AUROC 0.90/0.89 — this is TRIAGE, NOT progression prediction; must be framed as such in Abstract/Conclusions.

## 7. Cross-domain — `results/section5b_summary.json`, Figure 5
- TB treatment (GSE89403): score falls DX 1.94 → wk24 1.26, Spearman −0.51, paired drop 0.66 (Wilcoxon p 1.3e−14). 142/150 axis genes present.
- Influenza (GSE68310): Baseline 1.31 → Day0 1.81 → resolves by Day6; Baseline→Day0 +0.49 (p 1.4e−21). 135/150.
- COVID (GSE157103): non-COVID 1.35 vs COVID ~1.6, but severity flat (ρ 0.19; SOFA 0.05; APACHE II 0.04). Mapping sex-validated (RPS4Y1). 147/150.
- Reading: an acute, resolving infection-response axis, not a generic severity meter.

## 8. Negative control — `results/negcontrol_final.json`, Figure 5d
- Design B (valid): discriminant-1 share TB 0.375 (first/second 1.86) vs pathogens 0.117 (first/second 1.11, flat) — a single ordered axis fits TB, not the unordered pathogen classes, which are nonetheless strongly separable (classifier AUROC 0.84, bacterial-vs-viral 0.98).
- Design A (supportive): the TB biological order is in the top third of all 12 orderings (0.588) but not uniquely best (expected: extremes dominate, middle stages close).
- Two earlier metrics (random-ordering recovery; one-vs-rest axis-vs-full) were INVALID and are documented as such in the file.

## 9. Gene axis — `results/gene_axis.json`, `results/axis_genes_ranked.csv`, Figure 6
- 132 genes up / 18 down toward active TB. Top: BATF2 (+0.63), SERPING1 (+0.58), ATF3, ETV7, CD274, GBP5, C1QB/C1QC, IL27 — interferon/myeloid/complement.
- 7/150 overlap published signatures (ANKRD22, BATF2, FCGR1A, GBP5, SCARF1, SERPING1, TRAFD1).

## Outstanding reviewer points for the manuscript (not yet written)
- Cite Berry 2010 and Scriba 2017; frame novelty as the systematic ordered-axis + composition-robust framework.
- Explain the biology of the top axis genes (molecular depth for IJMS).
- Report sample vs subject counts throughout (done in results; carry into text).
- State the incremental-AUROC definition explicitly in Methods (combined − cells; residualised separately).
- State whether benchmark comparators were trained on the same cohorts (yes — circularity caveat).
