#!/usr/bin/env python3
"""
03_source_data.py -- assemble the Excel Source Data workbook for the CDR-H3
residue-composition heatmap.

Reads the matrices and dendrogram orders exported by
`scripts/02_heatmap_pheatmap.R`, so the workbook and the published figure are
guaranteed to show the same numbers in the same order. Run script 02 first.

Input : data/raw/combined.csv
        data/derived/heatmap_matrix_zscore.csv
        data/derived/heatmap_matrix_raw.csv
        data/derived/dendrogram_order_rows.csv
        data/derived/dendrogram_order_cols.csv
Output: results/SourceData_CDR3_residue_heatmap.xlsx
        data/derived/region_groups.csv
        data/derived/region_mean_composition.csv
        data/derived/original_vs_corrected_groups.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from regions import AA20, REGION_LABEL, REGION_ORDER, annotate  # noqa: E402

RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"
RESULTS = ROOT / "results"

XLSX = RESULTS / "SourceData_CDR3_residue_heatmap.xlsx"

AA_NAME = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
}


def need(p: Path) -> Path:
    if not p.exists():
        raise SystemExit(
            f"missing input: {p.relative_to(ROOT)}\n"
            f"run `Rscript scripts/02_heatmap_pheatmap.R` first"
        )
    return p


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)

    # ---- inputs ------------------------------------------------------------
    comb = pd.read_csv(need(RAW / "combined.csv"))
    ann = annotate(comb)

    z = pd.read_csv(need(DERIVED / "heatmap_matrix_zscore.csv"), index_col=0)
    rawm = pd.read_csv(need(DERIVED / "heatmap_matrix_raw.csv"), index_col=0)
    dro = pd.read_csv(need(DERIVED / "dendrogram_order_rows.csv"))
    dco = pd.read_csv(need(DERIVED / "dendrogram_order_cols.csv"))

    # R's write.csv() mangles column names that start with a digit
    # ("10AA_1" -> "X10AA_1"); undo that so the labels match combined.csv.
    def unmangle(cols) -> list[str]:
        return [c[1:] if c.startswith("X") and c[1:2].isdigit() else c for c in cols]

    z.columns = unmangle(z.columns)
    rawm.columns = unmangle(rawm.columns)

    assert list(z.columns) == list(rawm.columns), "z-score / raw column order differ"
    assert list(z.index) == list(rawm.index), "z-score / raw row order differ"
    assert list(z.columns) == dco["ID"].tolist(), "matrix cols != dendrogram col order"
    assert list(z.index) == dro["amino_acid"].tolist(), "matrix rows != dendrogram row order"
    assert set(z.columns) == set(ann["ID"]), "matrix columns != combined.csv keys"

    plotted_order = list(z.columns)
    ann_by_id = ann.set_index("ID")

    # ---- tidy source table (one row per CDR-H3 position) -------------------
    tidy = ann[
        ["AA_length", "position", "ID", "region", "region_label",
         "pos_from_N", "pos_from_C"]
        + AA20
    ].copy()
    tidy = tidy.sort_values(["AA_length", "position"]).reset_index(drop=True)
    tidy.insert(
        3, "heatmap_column_order",
        tidy["ID"].map({k: i + 1 for i, k in enumerate(plotted_order)}),
    )
    tidy["sum_check_pct"] = tidy[AA20].sum(axis=1)

    # ---- region mean composition (replaces the hand-typed "ave" rows) ------
    g = ann.groupby("region", observed=True)[AA20]
    mean_comp = g.mean().reindex(REGION_ORDER)
    sd_comp = g.std(ddof=1).reindex(REGION_ORDER)
    n_comp = g.size().reindex(REGION_ORDER)

    mean_out = mean_comp.copy()
    mean_out.insert(0, "n_positions", n_comp)
    mean_out.insert(0, "region_label", [REGION_LABEL[r] for r in mean_out.index])
    mean_out.index.name = "region"
    mean_out = mean_out.reset_index()

    sd_out = sd_comp.copy()
    sd_out.insert(0, "n_positions", n_comp)
    sd_out.index.name = "region"
    sd_out = sd_out.reset_index()

    # long form: region x amino acid, mean +/- SD -- easiest to re-plot
    long_rows = []
    for r in REGION_ORDER:
        for a in AA20:
            long_rows.append({
                "region": r,
                "region_label": REGION_LABEL[r],
                "n_positions": int(n_comp[r]),
                "amino_acid": a,
                "amino_acid_3letter": AA_NAME[a],
                "mean_percent": mean_comp.loc[r, a],
                "sd_percent": sd_comp.loc[r, a],
            })
    mean_long = pd.DataFrame(long_rows)

    # ---- original mix groups vs corrected partition ------------------------
    audit = ann[
        ["AA_length", "position", "ID", "region", "original_mix_groups",
         "original_n_groups", "original_overlap", "original_unassigned", "mid_empty"]
    ].sort_values(["AA_length", "position"]).reset_index(drop=True)

    n_overlap = int(audit["original_overlap"].sum())
    n_unassigned = int(audit["original_unassigned"].sum())

    # ---- dendrogram sheets -------------------------------------------------
    dro_out = dro.copy()
    dro_out.insert(1, "amino_acid_3letter", dro_out["amino_acid"].map(AA_NAME))
    dro_out.insert(
        2, "mean_percent_all_positions",
        dro_out["amino_acid"].map(comb[AA20].mean()),
    )

    dco_out = dco.copy()
    dco_out["region_label"] = dco_out["region"].map(REGION_LABEL)

    # ---- panel blocks ------------------------------------------------------
    # The positional brackets drawn under the published panel correspond to
    # contiguous runs of the k = 12 column cut. Emitting them keeps the figure
    # annotation reproducible instead of hand-drawn.
    def panel_label(length: int, position: int) -> str:
        off = int(length) - int(position)
        if position <= 3:
            return f"position {position}"
        if off == 0:
            return "position n"
        if off <= 4:
            return f"position n-{off}"
        return "positions 4 to n-4"

    cut_col = "cluster_k12" if "cluster_k12" in dco_out.columns else dco_out.columns[-1]
    pb = dco_out.sort_values("plot_order").copy()
    pb["panel_position"] = [
        panel_label(L, p) for L, p in zip(pb["AA_length"], pb["position"])
    ]

    blocks = []
    prev = None
    for _, row in pb.iterrows():
        if prev is None or row[cut_col] != prev:
            blocks.append({"cluster": int(row[cut_col]), "members": []})
        blocks[-1]["members"].append(row["panel_position"])
        prev = row[cut_col]

    block_rows = []
    for i, b in enumerate(blocks, start=1):
        vc = pd.Series(b["members"]).value_counts()
        block_rows.append({
            "block_left_to_right": i,
            f"{cut_col}": b["cluster"],
            "n_columns": len(b["members"]),
            "dominant_panel_position": vc.index[0],
            "purity_pct": round(100 * vc.iloc[0] / len(b["members"]), 1),
            "composition": "; ".join(f"{k} x{v}" for k, v in vc.items()),
        })
    panel_blocks = pd.DataFrame(block_rows)

    # ---- README sheet ------------------------------------------------------
    readme = pd.DataFrame(
        [
            ("Source Data", "CDR-H3 residue composition heatmap with hierarchical clustering"),
            ("Figure", "heatmap_average.png / .pdf (results/figures/)"),
            ("Generated by", "scripts/02_heatmap_pheatmap.R then scripts/03_source_data.py"),
            ("", ""),
            ("WHAT THE DATA IS", ""),
            ("Observations", f"{len(comb)} CDR-H3 (length, position) combinations"),
            ("CDR-H3 lengths", "8-24 aa, all positions 1..L present"),
            ("Variables", "20 proteinogenic amino acids, % of unique CDR-H3 sequences"),
            ("Normalisation", "each row sums to 100 % (composition at that position)"),
            ("", ""),
            ("HOW THE FIGURE IS BUILT", ""),
            ("Matrix orientation", "rows = 20 amino acids, columns = 272 (length, position) pairs"),
            ("Scaling", "z-score down each column: (x - mean)/SD across the 20 amino acids"),
            ("", "so each position is shown as relative enrichment/depletion"),
            ("Distance", "euclidean, on the z-scored matrix"),
            ("Linkage", "average (UPGMA)"),
            ("Colour scale", "blue - white - red, 255 steps, symmetric about 0"),
            ("", ""),
            ("SHEETS", ""),
            ("1_Heatmap_zscore_plotted", "the matrix as drawn, in dendrogram order -- this IS the figure"),
            ("2_Heatmap_raw_percent", "the same cells as raw %, same row/column order"),
            ("3_Source_tidy", "one row per CDR-H3 position, raw % -- use this to re-plot"),
            ("4_Col_dendrogram_order", "column (position) leaf order + cluster cuts k=2..6"),
            ("5_Row_dendrogram_order", "row (amino acid) leaf order + cluster cuts k=2..6"),
            ("6_Region_groups", "positional region of every (length, position) pair"),
            ("7_Region_mean_composition", "mean +/- SD composition per region (wide)"),
            ("8_Region_mean_long", "the same, one row per region x amino acid"),
            ("9_Original_vs_corrected", "audit of the mix1..mix6 groups in the archived script"),
            ("10_Panel_blocks", "the positional brackets under the panel, as k=12 cut runs"),
            ("", ""),
            ("REGION DEFINITIONS (corrected)", ""),
            *[(r, REGION_LABEL[r]) for r in REGION_ORDER],
            ("", ""),
            ("NOTE ON THE ARCHIVED GROUPS", ""),
            ("Overlapping rows", f"{n_overlap} of {len(comb)} belonged to >1 mix group"),
            ("Unassigned rows", f"{n_unassigned} of {len(comb)} belonged to no mix group"),
            ("Cause", "mix2 = positions {4,5} but mix5 excluded only positions 1-4,"),
            ("", "so position 5 fell in both; positions 1, 2, L-1, L had no group."),
            ("Fix", "MID now starts at position 6; the corrected scheme is a total,"),
            ("", "non-overlapping partition of all 272 rows. See sheet 9."),
        ],
        columns=["Field", "Value"],
    )

    # ---- write -------------------------------------------------------------
    sheets: list[tuple[str, pd.DataFrame, bool]] = [
        ("0_README", readme, False),
        ("1_Heatmap_zscore_plotted", z.reset_index().rename(columns={"index": "amino_acid"}), False),
        ("2_Heatmap_raw_percent", rawm.reset_index().rename(columns={"index": "amino_acid"}), False),
        ("3_Source_tidy", tidy, False),
        ("4_Col_dendrogram_order", dco_out, False),
        ("5_Row_dendrogram_order", dro_out, False),
        ("6_Region_groups", audit.drop(columns=["original_n_groups"]), False),
        ("7_Region_mean_composition", mean_out, False),
        ("8_Region_mean_long", mean_long, False),
        ("9_Original_vs_corrected", audit, False),
        ("10_Panel_blocks", panel_blocks, False),
    ]

    with pd.ExcelWriter(XLSX, engine="openpyxl") as xw:
        for name, df, _ in sheets:
            df.to_excel(xw, sheet_name=name, index=False)

        # SD block appended under the means, clearly labelled
        ws = xw.sheets["7_Region_mean_composition"]
        start = len(mean_out) + 3
        ws.cell(row=start, column=1, value="SD (standard deviation across positions in the region)")
        for j, col in enumerate(sd_out.columns, start=1):
            ws.cell(row=start + 1, column=j, value=col)
        for i, (_, row) in enumerate(sd_out.iterrows(), start=start + 2):
            for j, col in enumerate(sd_out.columns, start=1):
                v = row[col]
                ws.cell(row=i, column=j, value=None if pd.isna(v) else v)

        _format(
            xw, sheets,
            n_aa=len(z.index), n_pos=len(plotted_order),
            zlim=float(np.abs(z.to_numpy(float)).max()),
        )

    # ---- sidecar CSVs ------------------------------------------------------
    audit.to_csv(DERIVED / "region_groups.csv", index=False)
    mean_long.to_csv(DERIVED / "region_mean_composition.csv", index=False)
    audit[audit["original_overlap"] | audit["original_unassigned"]].to_csv(
        DERIVED / "original_vs_corrected_groups.csv", index=False
    )

    # ---- Prism-ready tables ------------------------------------------------
    # GraphPad Prism grouped table: one row per amino acid, one column per
    # region. Paste straight into a Grouped data table.
    prism = ROOT / "prism"
    prism.mkdir(parents=True, exist_ok=True)

    p_mean = mean_comp.T.reindex(AA20)
    p_mean.index.name = "amino_acid"
    p_mean.insert(0, "amino_acid_3letter", [AA_NAME[a] for a in p_mean.index])
    p_mean.to_csv(prism / "region_mean_percent_for_Prism.csv")

    p_sd = sd_comp.T.reindex(AA20)
    p_sd.index.name = "amino_acid"
    p_sd.insert(0, "amino_acid_3letter", [AA_NAME[a] for a in p_sd.index])
    p_sd.to_csv(prism / "region_sd_percent_for_Prism.csv")

    # per-position values within each region, for scatter/box plots in Prism
    per_pos = ann[["region", "ID", "AA_length", "position"] + AA20].copy()
    per_pos["region"] = pd.Categorical(per_pos["region"], REGION_ORDER, ordered=True)
    per_pos = per_pos.sort_values(["region", "AA_length", "position"])
    per_pos.to_csv(prism / "region_per_position_percent_for_Prism.csv", index=False)

    print(f"wrote {XLSX.relative_to(ROOT)}")
    for name, df, _ in sheets:
        print(f"  {name:28s} {df.shape[0]:>4d} x {df.shape[1]:>3d}")
    print()
    print(f"archived mix groups: {n_overlap} overlapping rows, {n_unassigned} unassigned rows")
    print(f"corrected partition: {len(ann)} rows, "
          f"{ann['region'].nunique()} regions, no gaps, no overlaps")
    return 0


def _format(xw, sheets, n_aa: int, n_pos: int, zlim: float) -> None:
    """Freeze panes, size columns, and colour-scale the z-score sheet."""
    from openpyxl.formatting.rule import ColorScaleRule
    from openpyxl.styles import Alignment, Font
    from openpyxl.utils import get_column_letter

    bold = Font(bold=True)
    for name, df, _ in sheets:
        ws = xw.sheets[name]
        for c in range(1, df.shape[1] + 1):
            ws.cell(row=1, column=c).font = bold
        ws.freeze_panes = "B2"
        # size the first few columns to their contents; leave the wide numeric
        # blocks narrow so the sheet stays navigable
        for c in range(1, min(df.shape[1], 12) + 1):
            col = df.columns[c - 1]
            width = max(len(str(col)) + 2, 12)
            if name == "0_README":
                width = 34 if c == 1 else 76
            ws.column_dimensions[get_column_letter(c)].width = min(width, 80)

    ws = xw.sheets["0_README"]
    for r in range(1, len(sheets[0][1]) + 2):
        ws.cell(row=r, column=2).alignment = Alignment(wrap_text=False, vertical="top")

    # Blue-white-red scale on the plotted matrix, using the SAME symmetric
    # limits as the figure (+/- max|z|) so the workbook and the figure agree.
    # White must sit at 0: these z-scores run about -1.37 to +4.25, so an
    # uncentred scale would colour genuinely average cells as depleted.
    ws = xw.sheets["1_Heatmap_zscore_plotted"]
    last = f"{get_column_letter(n_pos + 1)}{n_aa + 1}"
    ws.conditional_formatting.add(
        f"B2:{last}",
        ColorScaleRule(
            start_type="num", start_value=-zlim, start_color="0000FF",
            mid_type="num", mid_value=0, mid_color="FFFFFF",
            end_type="num", end_value=zlim, end_color="FF0000",
        ),
    )
    ws.freeze_panes = "B2"


if __name__ == "__main__":
    sys.exit(main())
