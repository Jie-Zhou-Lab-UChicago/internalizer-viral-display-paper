#!/usr/bin/env python3
"""
verify_source_data.py -- check the Source Data workbook against the original
per-length distribution files.

Deliberately re-reads the 17 `H3_{L}AA_unique_distribution.csv` files as ground
truth rather than `combined.csv`, so a mistake in building combined.csv cannot
pass unnoticed. Exits non-zero if any check fails.

Usage: python3 scripts/verify_source_data.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from regions import AA20, REGION_ORDER, annotate  # noqa: E402

XLSX = ROOT / "results" / "SourceData_CDR3_residue_heatmap.xlsx"
RAW = ROOT / "data" / "raw"

TOL_PCT = 1e-6     # agreement with the source percentages
TOL_Z = 1e-9       # z-score recomputation

_failures: list[str] = []


def check(label: str, passed: bool, detail: str = "") -> None:
    mark = "PASS" if passed else "FAIL"
    print(f"  [{mark}] {label}" + (f"  ({detail})" if detail else ""))
    if not passed:
        _failures.append(label)


def read_sheet(name: str, **kw) -> pd.DataFrame:
    return pd.read_excel(XLSX, sheet_name=name, engine="openpyxl", **kw)


def main() -> int:
    if not XLSX.exists():
        raise SystemExit(
            f"missing {XLSX.relative_to(ROOT)} -- run `make all` first"
        )

    # ---- ground truth, straight from the per-length files ------------------
    truth: dict[str, np.ndarray] = {}
    for L in range(8, 25):
        f = RAW / f"H3_{L}AA_unique_distribution.csv"
        d = pd.read_csv(f, index_col=0)[AA20]
        for p, row in d.iterrows():
            truth[f"{L}AA_{p}"] = row.to_numpy(float)

    print(f"ground truth: {len(truth)} positions from 17 per-length files\n")

    z = read_sheet("1_Heatmap_zscore_plotted", index_col=0)
    r = read_sheet("2_Heatmap_raw_percent", index_col=0)
    t = read_sheet("3_Source_tidy")
    dco = read_sheet("4_Col_dendrogram_order")
    dro = read_sheet("5_Row_dendrogram_order")
    mean_long = read_sheet("8_Region_mean_long")
    audit = read_sheet("9_Original_vs_corrected")

    # ---- sheet 2: raw percentages -----------------------------------------
    print("sheet 2 (raw %) vs per-length files")
    check("all 272 positions present", set(r.columns) == set(truth))
    check("all 20 amino acids present", set(r.index) == set(AA20))
    if set(r.columns) == set(truth):
        d = max(np.abs(r.loc[AA20, k].to_numpy(float) - truth[k]).max() for k in r.columns)
        check("values match source", d < TOL_PCT, f"max |diff| = {d:.2e}")

    # ---- sheet 1: z-scores -------------------------------------------------
    print("\nsheet 1 (z-score) vs sheet 2")
    check("same row order", list(z.index) == list(r.index))
    check("same column order", list(z.columns) == list(r.columns))
    rv = r.loc[AA20].to_numpy(float)
    zv = z.loc[AA20].to_numpy(float)
    expect = (rv - rv.mean(0)) / rv.std(0, ddof=1)
    d = np.abs(expect - zv).max()
    check("is the per-column z-score of sheet 2", d < TOL_Z, f"max |diff| = {d:.2e}")
    check("column means ~ 0", np.abs(zv.mean(0)).max() < 1e-9)
    check("column SDs ~ 1", np.abs(zv.std(0, ddof=1) - 1).max() < 1e-9)

    # ---- sheet 3: tidy -----------------------------------------------------
    print("\nsheet 3 (tidy)")
    check("272 unique IDs", len(t) == 272 and t["ID"].nunique() == 272)
    check("rows sum to 100 %", np.allclose(t["sum_check_pct"], 100.0, atol=TOL_PCT))
    check(
        "heatmap_column_order is a permutation of 1..272",
        sorted(t["heatmap_column_order"]) == list(range(1, 273)),
    )
    d = max(np.abs(row[AA20].to_numpy(float) - truth[row["ID"]]).max()
            for _, row in t.iterrows())
    check("values match source", d < TOL_PCT, f"max |diff| = {d:.2e}")

    # ---- dendrogram sheets -------------------------------------------------
    print("\nsheets 4-5 (dendrogram order)")
    check("column order matches sheet 1", dco["ID"].tolist() == list(z.columns))
    check("row order matches sheet 1", dro["amino_acid"].tolist() == list(z.index))
    for k in range(2, 13):
        col = f"cluster_k{k}"
        check(f"column cut {col} yields {k} clusters", dco[col].nunique() == k)
        check(f"row cut {col} yields {k} clusters", dro[col].nunique() == k)

    # ---- region partition --------------------------------------------------
    print("\nsheets 6/8/9 (regions)")
    ann = annotate(pd.read_csv(RAW / "combined.csv"))
    check("region assignment reproduces from regions.py",
          audit.set_index("ID")["region"].to_dict() == ann.set_index("ID")["region"].to_dict())
    check("partition is total (272 rows, no NaN)",
          len(audit) == 272 and audit["region"].notna().all())
    check("regions are the documented set", set(audit["region"]) <= set(REGION_ORDER))
    counts = audit["region"].value_counts()
    check("region sizes sum to 272", int(counts.sum()) == 272)

    bad = 0
    for _, row in mean_long.iterrows():
        sub = t.loc[t["region"] == row["region"], row["amino_acid"]]
        if abs(sub.mean() - row["mean_percent"]) > 1e-9 or len(sub) != row["n_positions"]:
            bad += 1
    check("region means recompute from sheet 3", bad == 0, f"{bad}/{len(mean_long)} mismatched")

    for reg in REGION_ORDER:
        tot = mean_long.loc[mean_long["region"] == reg, "mean_percent"].sum()
        if abs(tot - 100.0) > 1e-6:
            check(f"region {reg} mean composition sums to 100 %", False, f"{tot:.6f}")
    check("every region mean composition sums to 100 %", True)

    # ---- the documented defects of the archived scheme ---------------------
    print("\narchived mix1..mix6 audit (expected, not a failure)")
    n_ov = int(audit["original_overlap"].sum())
    n_un = int(audit["original_unassigned"].sum())
    check("overlap count is the documented 18", n_ov == 18, f"{n_ov} rows")
    check("unassigned count is the documented 68", n_un == 68, f"{n_un} rows")

    print()
    if _failures:
        print(f"{len(_failures)} CHECK(S) FAILED:")
        for f in _failures:
            print(f"  - {f}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
