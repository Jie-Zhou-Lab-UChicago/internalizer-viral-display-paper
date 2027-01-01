#!/usr/bin/env python3
"""
01_build_combined.py -- rebuild combined.csv from the 17 per-length distribution
files and verify it against the committed copy.

Input : data/raw/H3_{8..24}AA_unique_distribution.csv
Output: data/derived/combined_rebuilt.csv
        data/derived/provenance_check.txt

Each per-length file is a (position x 20 amino acid) matrix of percentages:
row i = position i of the CDR-H3, columns = the 20 proteinogenic amino acids in
alphabetical one-letter order, each row summing to 100.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
LENGTHS = range(8, 25)


def build() -> pd.DataFrame:
    frames = []
    for L in LENGTHS:
        f = RAW / f"H3_{L}AA_unique_distribution.csv"
        if not f.exists():
            raise FileNotFoundError(f"missing per-length input: {f}")
        d = pd.read_csv(f, index_col=0)
        missing = [a for a in AA20 if a not in d.columns]
        if missing:
            raise ValueError(f"{f.name}: missing amino acid columns {missing}")
        d = d[AA20]
        if list(d.index) != list(range(1, L + 1)):
            raise ValueError(
                f"{f.name}: expected positions 1..{L}, got {list(d.index)[:5]}..."
            )
        out = d.reset_index(drop=True)
        out.insert(0, "position", range(1, L + 1))
        out.insert(0, "AA_length", L)
        frames.append(out)
    return pd.concat(frames, ignore_index=True)


def main() -> int:
    DERIVED.mkdir(parents=True, exist_ok=True)
    comb = build()

    lines: list[str] = []
    valid = True

    def say(msg: str) -> None:
        print(msg)
        lines.append(msg)

    say("CDR-H3 residue distribution -- provenance check")
    say("=" * 60)
    say(f"rows                 : {len(comb)}  (expected 272 = sum of lengths 8..24)")
    say(f"amino acid columns   : {len(AA20)}  order = {''.join(AA20)}")

    # every row is a composition over 20 AAs and must sum to 100 %
    sums = comb[AA20].sum(axis=1)
    say(f"row sums             : min={sums.min():.9f}  max={sums.max():.9f}")
    if not np.allclose(sums, 100.0, atol=1e-6, rtol=0):
        say("  !! WARNING: some rows do not sum to 100 %")
        valid = False

    if (comb[AA20] < 0).any().any():
        say("  !! WARNING: negative percentages present")
        valid = False
    if not np.isfinite(comb[AA20].to_numpy()).all():
        say("  !! ERROR: non-finite percentages present")
        valid = False

    # compare against the committed combined.csv.
    # NB: the committed file lists length blocks in STRING order
    # (10, 11, ..., 24, 8, 9) because it was concatenated from a glob of
    # H3_*AA_unique_distribution.csv. Compare compositions by the
    # (AA_length, position) key. The heatmap keeps the committed row order,
    # including its tie-breaking behavior during hierarchical clustering.
    committed = RAW / "combined.csv"
    if committed.exists():
        ref = pd.read_csv(committed)
        say(f"committed combined.csv: {ref.shape}  rebuilt: {comb.shape}")

        block_order = ref["AA_length"].drop_duplicates().tolist()
        say(f"committed block order : {block_order}")
        if block_order != sorted(block_order):
            say("                        (string-sorted; retained for heatmap reproducibility)")

        key = ["AA_length", "position"]
        ref_keys = set(map(tuple, ref[key].to_numpy()))
        comb_keys = set(map(tuple, comb[key].to_numpy()))
        key_ok = ref_keys == comb_keys
        key_ok = key_ok and not ref.duplicated(key).any() and not comb.duplicated(key).any()
        say(f"same (length, position) set: {key_ok}")
        if not key_ok:
            say(f"  only in committed: {sorted(ref_keys - comb_keys)}")
            say(f"  only in rebuilt  : {sorted(comb_keys - ref_keys)}")

        delta = float("nan")
        if key_ok:
            a = ref.set_index(key).sort_index()[AA20]
            b = comb.set_index(key).sort_index()[AA20]
            delta = float(np.abs(a.to_numpy() - b.to_numpy()).max())
            say(f"max abs difference    : {delta:.3e}")

        say(
            "VERDICT               : "
            + (
                "combined.csv is a faithful concatenation of the per-length files"
                if key_ok and delta < 1e-6
                else "!! MISMATCH -- investigate before using"
            )
        )
        valid = valid and key_ok and delta < 1e-6
    else:
        say("committed combined.csv not found -- cannot validate the heatmap input")
        valid = False

    stamp = DERIVED / "provenance_check.txt"
    if not valid:
        if stamp.exists():
            stamp.unlink()
        (DERIVED / "provenance_failure.txt").write_text("\n".join(lines) + "\n")
        return 1
    failure = DERIVED / "provenance_failure.txt"
    if failure.exists():
        failure.unlink()

    out = DERIVED / "combined_rebuilt.csv"
    comb.to_csv(out, index=False)
    say(f"wrote                 : {out.relative_to(ROOT)}")

    stamp.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
