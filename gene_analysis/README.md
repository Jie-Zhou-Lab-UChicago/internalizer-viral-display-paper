# Internalizing-arm tumor expression (TCGA + GTEx)

Analysis for **Lentiviral Display Selects Internalizing Antibodies that Reprogram Receptors into Productive Cellular Entry Portals**. Current author names and order are listed in the repository-root `CITATION.cff`.

## What is tested

For Extended Data Fig. 10b, each gene is tested separately against zero tumor-minus-normal expression difference across 29 cancer types. These are exploratory one-sample tests, not comparisons between receptors. MET and CDCP1 have positive mean differences and nominal P < 0.001; this analysis does not establish that either is significantly more tumor-upregulated than every other receptor.

| Gene | Class | Mean Δ | SD | Nominal P | Stars |
|---|---|---:|---:|---:|---|
| MET | arm | +1.386 | 1.208 | 6.61856e-05 | **** |
| CDCP1 | arm | +1.130 | 1.685 | 0.000668768 | *** |
| TFRC | effector | +0.519 | 1.100 | 0.0215532 | * |
| ERBB2 | control | +0.492 | 1.037 | 0.0190441 | * |
| EPHA2 | arm | +0.476 | 1.363 | 0.10556 | ns |
| IGF2R | effector | +0.343 | 0.717 | 0.0178849 | * |
| ACKR3 | effector | +0.185 | 1.467 | 0.639121 | ns |
| SORT1 | effector | +0.139 | 1.287 | 0.623926 | ns |
| EGFR | control | -0.047 | 1.871 | 0.536151 | ns |
| LDLR | effector | -0.190 | 1.327 | 0.564731 | ns |
| ASGR1 | effector | -0.374 | 1.246 | 0.20533 | ns |
| LRP1 | effector | -0.377 | 1.589 | 0.155668 | ns |

Δ = median tumor − median matched normal log2(TPM+1), one value per cancer type. Bars show mean ± SD; dots are cancer types. Stars use nominal P values, without multiple-comparison correction.

## Reproduce from included processed data

Saved outputs were produced with Python 3.12. From `gene_analysis/`:

```sh
python -m pip install -r requirements-reproduce.txt
python scripts/make_figures.py
python scripts/test_statistics.py
```

The included extracted per-sample expression table is sufficient. No full Xena download is needed. `make` is an equivalent figure-build shortcut when GNU Make is installed. Optional regeneration from the large original matrix is described in `data/raw/README.md`.

## Precision and statistical policy

The primary analysis rounds per-cancer Δ values to three decimals with pandas `round(3)` (ties to even), matching the precision of the manuscript source-data table. It applies a two-sided SciPy Wilcoxon signed-rank test against zero (`zero_method="wilcox"`, `correction=False`, `method="auto"`). The source workbook and Prism export use this same canonical table. Statistical P values are stored numerically at calculation precision; displayed rounding is formatting only.

`InternalizingArm_sensitivity.csv` contains two clearly separate sensitivity checks: correct Benjamini–Hochberg adjustment across the 12 primary P values, and nominal tests on unrounded Δ values. Neither supplies the primary figure stars. Rounding creates a tie for MET: its primary P is 6.618559235521194e-05, whereas the unrounded sensitivity P is 1.1928379535675049e-05. Both are retained to make the precision dependence explicit, not to select a favorable result. `InternalizingArm_analysis_policy.json` records the exact package versions used for the saved outputs; newer SciPy versions can change automatic handling of ties, so run the regression checks before replacing them.

## Files

- `data/extracted/InternalizingArm_RAW_persample_log2TPM.csv`: included processed expression table, 19,131 samples × 12 genes.
- `data/derived/InternalizingArm_perCancer_delta.csv`: canonical 29 × 12 primary analysis table.
- `data/derived/InternalizingArm_perCancer_delta_unrounded.csv`: unrounded sensitivity input.
- `data/derived/InternalizingArm_stats_summary.csv`: mean, SD, n, positive differences, nominal P and primary stars.
- `data/derived/InternalizingArm_sensitivity.csv`: separate BH and unrounded sensitivity results.
- `data/derived/InternalizingArm_analysis_policy.json`: test settings and saved-output versions.
- `data/derived/InternalizingArm_median_tumor.csv`, `InternalizingArm_median_normal.csv`, and `InternalizingArm_GTEx_tissue_median.csv`: supporting expression summaries.
- `results/figures/InternalizingArm_tumor_upregulation_dotsbar.png` and `.svg`: regenerated gene figure.
- `prism/InternalizingArm_for_Prism.xlsx`: five data/statistics sheets plus an analysis-policy sheet. The primary statistics use nominal P; sensitivity columns are explicitly labelled.

## Expression processing

UCSC Xena TOIL RSEM TPM was transformed from log2(TPM+0.001) to log2(TPM+1). Tumor samples are TCGA tumors; matched normals pool TCGA adjacent-normal samples and the designated GTEx tissue. `GTEX_MATCH` in the script records the mappings. MESO and UVM lack a matched normal and are excluded. The 12 gene identifiers are in `scripts/extract_genes.sh`.

Primary data originate from TCGA and GTEx via UCSC Xena. Code is licensed MIT; see the repository-root `CITATION.cff`.
