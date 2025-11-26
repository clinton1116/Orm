# Ordinal Regression Model (ORM) for scRNA-seq Differential Analysis

This repo contains scripts used to benchmark and visualize an ordinal regression approach (ORM) for single-cell RNA-seq differential distribution analysis. Paper text (`main.tex`, `references.bib`) and large data/results are intentionally ignored via `.gitignore`.

## Repository layout
- `muscat simulation and Kang real data/SNAKEMAKES/muscat-simulations/`: Snakemake workflow for muscat simulations (Snakefile, config.yaml, scripts, meta). Data/results folders are ignored.
- `muscat simulation and Kang real data/plots muscat simulation/`: Figure scripts for ROC/FDR, null p-values, runtime, and overall ROC curves.
- `CDF plots/`: Scripts to generate illustrative differential pattern density/CDF figures.
- `muscat.batch/`: Utilities for batch-effect simulation support.
- Other experiment folders (SCnorm, SplatPop, diffcyt, NULL experimental data) are exploratory and optional.

## Figure scripts (used in the paper)
- `CDF plots/diff_patterns_fc_demo.R` → `diff_patterns_fc_density_demo.pdf`.
- `muscat simulation and Kang real data/plots muscat simulation/plot_ROC.R` → `ROC_curves_all_methods1.pdf`.
- `muscat simulation and Kang real data/plots muscat simulation/ROC-FDR-ALL-methods.R` → `FDR-by-type-paired-noperm.pdf`.
- `muscat simulation and Kang real data/plots muscat simulation/null densitied.R` → `Muscat-null.pdf`.
- `muscat simulation and Kang real data/plots muscat simulation/computational benchmark.R` → `Mean-time-minutes.pdf`.

## Running the muscat Snakemake workflow
1. Prepare dependencies in R (muscat, scater, sctransform, SingleCellExperiment, distinct, Seurat, edgeR, limma, rms, etc.).
2. Generate the reference SCE (Kang PBMC) using `setup.R` in `muscat simulation and Kang real data/SNAKEMAKES/muscat-simulations/` (writes `data/raw_data/sce0_kang.rds` – ignored by git).
3. Run Snakemake from that folder, e.g.:
   ```bash
   snakemake --cores 8
   ```
   Results land in `data/` and `results/` (both ignored).

## Notes on data and git
- `.gitignore` excludes `main.tex`, `references.bib`, all `.tex/.bib`, PDFs/PNGs/RDS and other large outputs, `simdata/`, and Snakemake `data/` + `results/` so large/local data never push to GitHub.
- If you add new large outputs, place them under an ignored folder or extend `.gitignore`.

## Quick start for plotting (assuming results present locally)
```bash
Rscript "muscat simulation and Kang real data/plots muscat simulation/plot_ROC.R"
Rscript "muscat simulation and Kang real data/plots muscat simulation/ROC-FDR-ALL-methods.R"
Rscript "muscat simulation and Kang real data/plots muscat simulation/null densitied.R"
Rscript "muscat simulation and Kang real data/plots muscat simulation/computational benchmark.R"
Rscript "CDF plots/diff_patterns_fc_demo.R"
```

