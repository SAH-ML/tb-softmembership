# Uploading tb-softmembership to GitHub (github.com/SAH-ML)

This repository is self-contained for the IJMS submission and its revision. Follow the steps
in order. Commits are author-only (no AI co-author trailers), per your preference.

## What is in the package

```
tb-softmembership/
  README.md                     # project overview and how to run
  RESULTS_SUMMARY.md            # headline numbers, one place
  LICENSE                       # MIT, Syed Asif Hassan
  requirements.txt              # pinned deps (scikit-learn==1.5.2)
  .gitignore
  GITHUB_UPLOAD_INSTRUCTIONS.md # this file
  code/                         # utils + 00..10 scripts + reused CORES tools
  reference/                    # ABIS / MCP / HGNC maps
  data/                         # README_DATA.md + small label CSVs (large matrices excluded)
  figures/                      # figure1..7  (PNG + 600 dpi TIFF)
  results/                      # every quoted number (JSON/CSV) + refs_final.json
  manuscript/                   # main + supplementary .docx and .pdf, content draft, verified refs
  analysis/                     # exported analysis record
```

Large data files (the merged expression parquet and the .npy arrays) are **excluded** on
purpose: they are rebuilt from the public GEO accessions listed in the Data Availability
Statement using `code/00_load_cores_master.py`. See `data/README_DATA.md`.

## Option A — upload with Git (recommended)

1. Create an empty repository on GitHub named `tb-softmembership` (do not add a README).
2. On your machine, unzip the package, then:
   ```bash
   cd tb-softmembership
   git init
   git add .
   git commit -m "TB soft-membership staging axis: code, results, figures, manuscript"
   git branch -M main
   git remote add origin https://github.com/SAH-ML/tb-softmembership.git
   git push -u origin main
   ```

## Option B — upload through the GitHub web interface (no Git)

1. Create the empty `tb-softmembership` repository on GitHub.
2. Click **Add file -> Upload files**.
3. Upload in this order, committing after each group so nothing is lost:
   1. `README.md`, `LICENSE`, `requirements.txt`, `.gitignore`, `RESULTS_SUMMARY.md`, `GITHUB_UPLOAD_INSTRUCTIONS.md`
   2. the `code/` folder
   3. the `reference/` folder
   4. the `data/` folder
   5. the `results/` folder
   6. the `figures/` folder
   7. the `manuscript/` folder
   8. the `analysis/` folder
4. The GitHub web uploader accepts at most 100 files per commit, so upload the larger
   folders (`figures/`, `results/`) on their own if prompted.

## After upload

- Confirm the Data Availability Statement URL in the manuscript resolves to the repository.
- Tag the submission state: `git tag ijms-submission && git push --tags`.
