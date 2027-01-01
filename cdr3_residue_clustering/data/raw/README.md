# Raw inputs

## `H3_{8..24}AA_unique_distribution.csv` (17 files)

Per-position amino acid composition of human CDR-H3, one file per CDR-H3 length.

| | |
|---|---|
| Rows | position 1..L of the CDR-H3 loop (row index = position) |
| Columns | the 20 proteinogenic amino acids, alphabetical one-letter code `ACDEFGHIKLMNPQRSTVWY` |
| Values | % of unique CDR-H3 amino acid sequences of that length carrying that residue at that position |
| Row sum | 100 (exactly, to 5 × 10⁻⁹) |

Derived from naive heavy-chain BCR repertoire sequencing. Composition is
computed over **unique** CDR-H3 amino acid sequences, not reads, so a clonally
expanded lineage contributes once — the numbers describe repertoire diversity
rather than clone size.

Lengths 8–24 aa are included; each file has exactly L rows, so the 17 files
contribute 8 + 9 + … + 24 = **272** (length, position) profiles in total.

## `combined.csv`

The 17 files concatenated, with `AA_length` and `position` added as key columns
(272 rows × 22 columns). This is the direct input to
`scripts/02_heatmap_pheatmap.R`.

Two things to know about it:

- Length blocks appear in **string** order — 10, 11, …, 24, 8, 9 — an artifact of
  the original `H3_*AA_unique_distribution.csv` glob. This is cosmetic:
  hierarchical clustering is order-independent and the heatmap is reordered by
  its own dendrograms. `scripts/01_build_combined.py` therefore compares on the
  `(AA_length, position)` key rather than by row position.
- It is **regenerable**. `scripts/01_build_combined.py` rebuilds it from the
  per-length files and confirms agreement to 5 × 10⁻⁹; the committed copy is
  kept so the R script runs without a Python step first.

## Not carried over

The original working directory also held `mix1.csv` … `mix6.csv` and
`H3_{L}AA_unique.tiff`. The `mix*.csv` files were hand-edited in Excel after the
script wrote them — all but `mix5.csv` had an `ave` row appended, column counts
had drifted, and `mix1.csv`'s extra row was labelled `"mix3 ave"`. Per-region
means are now computed in code instead; see the module README. The per-length
TIFFs are 19 MB each (≈ 330 MB total) and are superseded by
`results/figures/heatmap_average.pdf`.
