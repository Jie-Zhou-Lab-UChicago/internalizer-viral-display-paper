# CDR-H3 residue composition clustering

Hierarchical clustering of amino acid composition across every position of
human CDR-H3, for CDR-H3 lengths 8–24 aa, from the naive heavy-chain BCR
repertoire.

The analysis asks a simple question: **do CDR-H3 positions group by where they
sit in the loop rather than by loop length?** They do. Clustering on residue
composition alone recovers the germline-encoded anchors at both ends and a
single diverse interior, with essentially no mixing by CDR-H3 length.

## Result

Average-linkage clustering of the 272 (length, position) composition profiles
splits them into positional regions that match the germline architecture of
CDR-H3:

| Region | Position | Top residues (mean % across lengths) | Interpretation |
|---|---|---|---|
| `N1`   | 1     | **Ala 93.7**, Val 2.3, Thr 2.1 | V-gene anchor |
| `N2`   | 2     | **Arg 52.8**, Lys 32.9, Ser 4.5 | V-gene anchor (the "AR" motif) |
| `N3`   | 3     | **Asp 33.8**, Gly 16.4, Glu 9.0 | V-gene 3′ end |
| `N4_5` | 4–5   | Gly 15.2, Arg 9.8, Ser 9.7 | start of the diversified segment |
| `MID`  | 6..L−5 | **Tyr 18.8**, Ser 13.5, Gly 13.0 | D-region / N-addition apex |
| `C4`   | L−4   | Tyr 30.4, Gly 13.9, Asp 9.0 | |
| `C3`   | L−3   | Tyr 28.8, Gly 15.0, Ala 14.2 | |
| `C2`   | L−2   | **Phe 48.0**, Met 18.8, Leu 7.2 | J-gene anchor |
| `C1`   | L−1   | **Asp 82.5**, Gly 4.3, Ser 1.4 | J-gene anchor |
| `C0`   | L     | **Tyr 49.2**, Val 19.7, Ile 10.4 | J-gene anchor |

The C-terminal three positions read **Phe/Met – Asp – Tyr/Val**, i.e. the
IGHJ-encoded *FDY* (IGHJ4) and *MDV* (IGHJ6) motifs; the N-terminus is the
V-gene-encoded *Ala-Arg*. Recovering both from composition alone, with no
germline annotation supplied, is the positive control for the pipeline.

Cutting the column dendrogram reproduces the regions cleanly: at *k* = 5 the
splits are `N1 | N2 | {N3, C1} | {N4_5, MID, C4, C3, C0} | C2`. Cophenetic
correlation is 0.93 (columns) and 0.97 (rows), so the dendrograms are a
faithful summary of the distance matrix.

Two further things the clustering says, both in sheet `10_Panel_blocks`:

**Positions 4 to *n*−4 are one block.** They cluster together at every cut
depth (90% pure at *k* = 12, *n* = 153 length × position pairs). Positional
identity is confined to the terminal three to four residues at each end; the
interior is compositionally homogeneous. An a-priori split of positions 4–5 from
the rest of the interior is *not* supported by the data.

**The C-terminus is length-stratified, by IGHJ usage.** At position *n*−2, Phe
falls and Met rises monotonically with CDR-H3 length, crossing over at 22–23 aa:

| CDR-H3 length | 8 | 12 | 16 | 20 | 22 | 24 |
|---|---|---|---|---|---|---|
| Phe at *n*−2 | 16.6% | 49.5% | 61.3% | 56.2% | 47.0% | 38.1% |
| Met at *n*−2 | 3.7% | 4.6% | 11.2% | 29.7% | 43.0% | 53.6% |

and position *n* is Tyr-dominant in short loops (59.5% at 8–17 aa) but
Val-dominant in long ones (37.2% Val vs 34.5% Tyr at 18–24 aa). Both track the
greater length and distinct Met-Asp-Val terminus of IGHJ6 against the
Phe-Asp-Tyr of IGHJ4. This is why positions *n*−2 and *n* each split into
length-stratified sub-clusters.

![heatmap](results/figures/heatmap_average.png)

## Layout

```
cdr3_residue_clustering/
├── data/
│   ├── raw/                              17 per-length distribution files + combined.csv
│   └── derived/                          generated: matrices, dendrogram orders, region tables
├── scripts/
│   ├── regions.py                        CDR-H3 region definitions (original + corrected)
│   ├── 01_build_combined.py              rebuild + verify combined.csv from the raw files
│   ├── 02_heatmap_pheatmap.R             clustering + figure + exports  [canonical]
│   ├── 03_source_data.py                 Excel Source Data workbook + Prism tables
│   ├── 04_compare_to_original.R          proves the figure matches the original call
│   ├── verify_source_data.py             checks the workbook against data/raw/
│   └── 00_original_script_ARCHIVED.R     the original script, kept for the record
├── prism/                                GraphPad Prism-ready CSVs
└── results/
    ├── SourceData_CDR3_residue_heatmap.xlsx
    └── figures/heatmap_average.{png,pdf}
```

`02_heatmap_pheatmap.R` is the canonical clustering engine — `pheatmap`
produced the original figure, so its dendrogram leaf order is what the panel
shows. `03_source_data.py` reads the CSVs that script 02 writes rather than
re-clustering, so the workbook and the figure cannot drift apart.

## Reproduce

```bash
./run_all.sh              # full pipeline + verification
./run_all.sh --clean      # wipe generated files first, then rebuild
```

`run_all.sh` needs only R and Python, so it works on a machine without `make`
(e.g. macOS without the Xcode Command Line Tools). If you do have `make`,
`make all && make check` is equivalent, and `make help` lists the targets.

The steps individually:

```bash
python3 scripts/01_build_combined.py      # -> data/derived/provenance_check.txt
Rscript  scripts/02_heatmap_pheatmap.R    # -> results/figures/, data/derived/
python3 scripts/03_source_data.py         # -> results/SourceData_*.xlsx, prism/
python3 scripts/verify_source_data.py     # 29 checks, non-zero exit on failure
Rscript  scripts/04_compare_to_original.R # 9 checks: figure == original script
```

Requires R ≥ 4.1 with `pheatmap`, and Python ≥ 3.7 with `pandas`, `numpy`,
`openpyxl` (`scipy` only for the optional cross-check). See `requirements.txt`
and `environment.yml`. Tested on R 4.4.1 / pheatmap 1.0.13 and
Python 3.7.17 / pandas 1.1.5.

`verify_source_data.py` re-reads the 17 original per-length files as ground
truth — not `combined.csv` — so an error introduced while building
`combined.csv` cannot pass unnoticed. It also re-derives the z-scores from the
raw sheet and re-computes every region mean, and confirms the documented
18 overlapping / 68 unassigned rows of the archived scheme.

## Data

`data/raw/H3_{8..24}AA_unique_distribution.csv` — one file per CDR-H3 length.
Row *i* is position *i* of the loop, the 20 columns are the proteinogenic amino
acids in alphabetical one-letter order, and values are the percentage of
**unique** CDR-H3 amino acid sequences of that length carrying that residue at
that position. Every row sums to 100.

Counting unique sequences rather than reads means a clonally expanded lineage
contributes once, so the composition reflects repertoire diversity rather than
clone size.

`data/raw/combined.csv` is the 17 files concatenated with `AA_length` and
`position` key columns; `01_build_combined.py` reproduces it from the per-length
files and confirms agreement to 5 × 10⁻⁹. Its length blocks happen to be in
string order (10, 11, …, 24, 8, 9) from the original glob — cosmetic only, since
clustering is order-independent and the heatmap is reordered by its dendrograms.

## Method

1. Build the 20 × 272 matrix: rows = amino acids, columns = (length, position).
2. **z-score each column** — centre and scale across the 20 amino acids — so
   each position is expressed as relative enrichment/depletion rather than
   absolute abundance. Without this the near-invariant anchor positions
   dominate the distance matrix.
3. Euclidean distance, average linkage (UPGMA), on both margins.
4. Colour scale blue–white–red over **symmetric** breaks, ±max|z| = ±4.25, so
   white sits at 0.

> **Gotcha if you modify step 4.** These z-scores are strongly asymmetric —
> range −1.37 to +4.25 — because at any position 19 amino acids sit slightly
> below the mean and at most one sits far above it. `pheatmap` centres its
> colour breaks on zero *only* when `scale` is `"row"` or `"column"`
> (`pheatmap:::generate_breaks` is called with `center = scale != "none"`).
> This script z-scores up front and passes `scale = "none"` so the exact plotted
> matrix can be exported, which means the symmetric breaks have to be supplied
> by hand — otherwise pheatmap spreads the ramp over [−1.37, +4.25] and puts
> white at **+1.44**, colouring genuinely average cells as depleted. The same
> symmetric limits are applied to the conditional formatting in sheet 1 of the
> workbook.

## Source Data workbook

`results/SourceData_CDR3_residue_heatmap.xlsx`:

| Sheet | Contents |
|---|---|
| `0_README` | self-describing header: method, units, region definitions |
| `1_Heatmap_zscore_plotted` | 20 × 272 matrix **as drawn**, dendrogram order, with the blue–white–red scale applied |
| `2_Heatmap_raw_percent` | the same cells as raw %, same order |
| `3_Source_tidy` | one row per CDR-H3 position — use this to re-plot |
| `4_Col_dendrogram_order` | column leaf order + cluster cuts *k* = 2…6 |
| `5_Row_dendrogram_order` | row leaf order + cluster cuts *k* = 2…6 |
| `6_Region_groups` | region of every (length, position) pair |
| `7_Region_mean_composition` | mean and SD composition per region |
| `8_Region_mean_long` | the same, one row per region × amino acid |
| `9_Original_vs_corrected` | audit of the `mix1..mix6` groups (below) |

Sheets 1–3 are checked against the 17 original per-length files on every build;
sheet 1 is checked to be the exact z-score of sheet 2.

## Changes from the original script

`scripts/00_original_script_ARCHIVED.R` is kept verbatim.

**The figure itself is unchanged.** The `mix1..mix6` defect below affects only
the `mix*.csv` exports: in the original script those are computed on lines 22–44,
*after* `dev.off()`, and are never inputs to the `pheatmap()` call on lines 11–18.
Refactoring was checked against the original call and reproduces it exactly —
the same 20 columns, the same scaling to 9 × 10⁻¹⁶, and the identical dendrogram
leaf order and merge heights on both margins. Only the rendering changed
(annotation tracks, 300 dpi sizing, vector PDF). So the heatmap, and any
conclusion drawn from it, stands as published.

What changed and why:

**Positional region groups were not a partition.** The original `mix1..mix6`
had two defects:

- *Overlap* — `mix2` was `position == 4 | position == 5`, but `mix5` ("middle")
  excluded only positions 1–4. Position 5 therefore fell in **both** groups, for
  every length where 5 < L−4, i.e. 15 of 17 lengths. Short loops added three
  more collisions (`8AA_4` and `9AA_5` are also `mix6`; `8AA_5` is also `mix4`).
  **18 of 272 rows were double-counted.**
- *Gaps* — positions 1, 2, L−1 and L belonged to no group, silently dropping
  **68 of 272 rows (25%)**, including the three most conserved positions in the
  whole loop.

The corrected scheme makes `MID` start at position 6, which is what makes
`mix2 = {4, 5}` consistent, and adds explicit `N1`, `N2`, `C1`, `C0` regions for
the anchors. The result is a total, non-overlapping partition of all 272 rows.
For L ≤ 10 the N- and C-anchored windows meet and `MID` is empty; those lengths
are flagged in the `mid_empty` column rather than quietly mislabelled. Sheet 9
of the workbook lists the membership of every row under both schemes.

**The `mix*.csv` files were hand-edited and no longer matched the script.** All
but `mix5.csv` had an `ave` row appended in Excel, column counts had drifted
(22/22/22/21/24/21), and `mix1.csv`'s extra row was labelled `"mix3 ave"` — a
copy-paste slip. Those files are not carried over; per-region means are now
computed in code (sheet 7, and `prism/region_mean_percent_for_Prism.csv`).

**Smaller fixes.**

- Hardcoded absolute `setwd()` and `read.csv()` paths pointed at a directory
  that no longer exists; paths are now relative to the script.
- `perc[, c(-1, -2, -23)]` selected amino acid columns by position, which breaks
  silently on any column reorder — now selected by name, with an assertion.
- `png(width = 6000, height = 3000)` with no `res` is an 83 × 42 inch canvas at
  the default 72 dpi, so `fontsize = 24` rendered hair-thin; the figure is now
  sized in inches at 300 dpi, and a vector PDF is written alongside.
- `annotation_legend = TRUE` was passed with no annotation supplied, so nothing
  was drawn; columns now carry region and CDR-H3-length annotation tracks.
- The comment on `scale = "column"` read "Scale rows to have zero mean and unit
  variance". The code was right and the comment wrong — after `t()`, `column`
  scales per position, which is what is wanted.
- Added input validation (duplicate keys, missing amino acid columns, rows that
  do not sum to 100, zero-variance columns).

## Input provenance before regeneration

`make all`, `make check` and `run_all.sh` validate `data/raw/combined.csv` against the 17 processed per-length composition tables before downstream work. A mismatch, missing canonical table, invalid composition or duplicate key stops the build with a nonzero status. The committed combined table remains the canonical heatmap input, preserving its original order; `combined_rebuilt.csv` is a validation export, not an alternate silently substituted input. After an intentional data revision, reconcile and review the canonical combined table before regenerating downstream figures.
