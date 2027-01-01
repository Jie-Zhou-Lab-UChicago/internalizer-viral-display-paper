#!/usr/bin/env python3
"""
regions.py -- CDR-H3 positional region definitions.

Two schemes are provided side by side so the corrected analysis can be compared
against the figure that was originally produced:

ORIGINAL (as written in the archived H3_cluster_analysis.R, mix1..mix6)
----------------------------------------------------------------------
    mix1 = position 3
    mix2 = position 4 or 5
    mix3 = position L-2
    mix4 = position L-3
    mix6 = position L-4
    mix5 = "middle" = position not in {1,2,3,4} and not in {L, L-1, L-2, L-3, L-4}

  Two defects:
    (a) OVERLAP. mix2 contains position 5, but mix5 only excludes positions
        1-4, so position 5 is a member of BOTH mix2 and mix5 for every length
        where 5 < L-4 (i.e. L >= 10) -- 15 of 17 lengths. Short lengths add
        further collisions (8AA_4 and 9AA_5 are also mix6; 8AA_5 is also mix4).
    (b) GAPS. Positions 1, 2, L-1 and L belong to no group -- 68 of the 272
        (length, position) rows, i.e. 25 % of the data, are silently dropped.

CORRECTED (used for the published source data)
----------------------------------------------
  A total, non-overlapping partition. Every one of the 272 rows gets exactly
  one label. Positions are assigned from the N-terminus up to position 5, then
  from the C-terminus inwards:

    pos 1          -> N1      (anchor; ~90 % Ala)
    pos 2          -> N2      (anchor; ~50 % Arg)
    pos 3          -> N3
    pos 4, 5       -> N4_5
    pos == L       -> C0      (anchor)
    pos == L-1     -> C1      (anchor)
    pos == L-2     -> C2
    pos == L-3     -> C3
    pos == L-4     -> C4
    otherwise      -> MID     (loop apex)

  The only change in intent relative to the original is that MID now starts at
  position 6 rather than 5, which is what makes mix2 = {4,5} consistent. For
  L <= 10 the N- and C-anchored windows meet and MID is empty; those lengths
  are flagged in the `mid_empty` column rather than being quietly mislabelled.
"""
from __future__ import annotations

import pandas as pd

AA20 = list("ACDEFGHIKLMNPQRSTVWY")

#: corrected region order, N-terminus -> C-terminus
REGION_ORDER = ["N1", "N2", "N3", "N4_5", "MID", "C4", "C3", "C2", "C1", "C0"]

#: human-readable description of each corrected region
REGION_LABEL = {
    "N1": "position 1 (N-terminal anchor)",
    "N2": "position 2 (N-terminal anchor)",
    "N3": "position 3",
    "N4_5": "positions 4-5",
    "MID": "positions 6..L-5 (loop apex)",
    "C4": "position L-4",
    "C3": "position L-3",
    "C2": "position L-2",
    "C1": "position L-1 (C-terminal anchor)",
    "C0": "position L (C-terminal anchor)",
}

#: which corrected region each original mix group corresponds to
MIX_TO_REGION = {
    "mix1": "N3",
    "mix2": "N4_5",
    "mix3": "C2",
    "mix4": "C3",
    "mix5": "MID",
    "mix6": "C4",
}


def assign_region(length: int, position: int) -> str:
    """Corrected, total, non-overlapping region label for one (L, pos) pair."""
    L, p = int(length), int(position)
    if p == 1:
        return "N1"
    if p == 2:
        return "N2"
    if p == 3:
        return "N3"
    if p in (4, 5):
        return "N4_5"
    if p == L:
        return "C0"
    if p == L - 1:
        return "C1"
    if p == L - 2:
        return "C2"
    if p == L - 3:
        return "C3"
    if p == L - 4:
        return "C4"
    return "MID"


def original_mix_membership(length: int, position: int) -> list[str]:
    """
    Every original mix group this (L, pos) pair belongs to.

    Returns a list because the original definitions are not mutually exclusive;
    a length-2 result is an overlap, an empty result is a gap.
    """
    L, p = int(length), int(position)
    hits = []
    if p == 3:
        hits.append("mix1")
    if p in (4, 5):
        hits.append("mix2")
    if p == L - 2:
        hits.append("mix3")
    if p == L - 3:
        hits.append("mix4")
    if p not in (1, 2, 3, 4) and p not in (L, L - 1, L - 2, L - 3, L - 4):
        hits.append("mix5")
    if p == L - 4:
        hits.append("mix6")
    return hits


def annotate(df: pd.DataFrame) -> pd.DataFrame:
    """
    Add ID / region / original-mix annotation columns to a frame that has
    `AA_length` and `position` columns. Returns a new frame.
    """
    out = df.copy()
    out["ID"] = out["AA_length"].astype(str) + "AA_" + out["position"].astype(str)

    out["region"] = [
        assign_region(L, p) for L, p in zip(out["AA_length"], out["position"])
    ]
    out["region_label"] = out["region"].map(REGION_LABEL)

    mixes = [
        original_mix_membership(L, p)
        for L, p in zip(out["AA_length"], out["position"])
    ]
    out["original_mix_groups"] = [";".join(m) if m else "" for m in mixes]
    out["original_n_groups"] = [len(m) for m in mixes]
    out["original_overlap"] = out["original_n_groups"] > 1
    out["original_unassigned"] = out["original_n_groups"] == 0

    # MID is empty for lengths where the N- and C-anchored windows meet (L <= 10)
    out["mid_empty"] = out["AA_length"] <= 10

    # distance from each terminus, useful for plotting/annotation
    out["pos_from_N"] = out["position"]
    out["pos_from_C"] = out["AA_length"] - out["position"]
    return out


def region_categorical(values) -> pd.Categorical:
    """Region column as an ordered categorical in N->C order."""
    return pd.Categorical(values, categories=REGION_ORDER, ordered=True)


if __name__ == "__main__":
    # self-check: the corrected scheme must be a total partition of 272 rows
    rows = [
        {"AA_length": L, "position": p} for L in range(8, 25) for p in range(1, L + 1)
    ]
    ann = annotate(pd.DataFrame(rows))
    assert len(ann) == 272, len(ann)
    assert ann["region"].notna().all()
    assert set(ann["region"]) <= set(REGION_ORDER)
    print(f"corrected partition OK: {len(ann)} rows, no gaps, no overlaps")
    print(ann["region"].value_counts().reindex(REGION_ORDER).to_string())
    print()
    print(f"original scheme overlaps   : {int(ann['original_overlap'].sum())} rows")
    print(f"original scheme unassigned : {int(ann['original_unassigned'].sum())} rows")
