#!/usr/bin/env python3
"""
Reproduce the internalizing-arm tumor-selectivity figure and per-cancer
statistics from the included extracted per-sample table (no 8 GB download).

Compares candidate internalizing-arm targets (CDCP1, MET, EphA2) against the
fast-internalizing but broadly-expressed receptors conventionally used as
eTPD/uptake effector arms (TfR1/TFRC, CXCR7/ACKR3, CI-M6PR/IGF2R, ASGPR/ASGR1,
LDLR, sortilin/SORT1, LRP1), with HER2 (ERBB2) and EGFR as validated ADC-target
controls.

Input : data/extracted/InternalizingArm_RAW_persample_log2TPM.csv
Output: results/figures/InternalizingArm_tumor_upregulation_dotsbar.(png|svg)
        data/derived/InternalizingArm_perCancer_delta.csv, _stats_summary.csv

Run:   python scripts/make_figures.py        (from repo root)   or:  make
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
from matplotlib.patches import Patch
from scipy import stats
import scipy

NM = "InternalizingArm"
RNG = np.random.default_rng(0)
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW  = os.path.join(HERE, "data", "extracted", f"{NM}_RAW_persample_log2TPM.csv")
FIGDIR = os.path.join(HERE, "results", "figures")
DERIVED = os.path.join(HERE, "data", "derived")

ARMS = ["CDCP1", "MET", "EPHA2"]
CTRL = ["ERBB2", "EGFR"]
EFF  = ["TFRC", "ACKR3", "IGF2R", "LDLR", "SORT1", "LRP1", "ASGR1"]
ORDER = ARMS + CTRL + EFF
ALIAS = {"TFRC": "TFRC (TfR1)", "ACKR3": "ACKR3 (CXCR7)", "IGF2R": "IGF2R (CI-M6PR)",
         "ASGR1": "ASGR1 (ASGPR)", "SORT1": "SORT1 (sortilin)", "EPHA2": "EphA2",
         "ERBB2": "ERBB2 (HER2)"}
GTEX_MATCH = {"ACC":"Adrenal Gland","BLCA":"Bladder","BRCA":"Breast","CESC":"Cervix Uteri","CHOL":"Liver",
 "COAD":"Colon","DLBC":"Blood","ESCA":"Esophagus","GBM":"Brain","KICH":"Kidney","KIRC":"Kidney","KIRP":"Kidney",
 "LAML":"Bone Marrow","LGG":"Brain","LIHC":"Liver","LUAD":"Lung","LUSC":"Lung","OV":"Ovary","PAAD":"Pancreas",
 "PCPG":"Adrenal Gland","PRAD":"Prostate","READ":"Colon","SKCM":"Skin","STAD":"Stomach","TGCT":"Testis",
 "THCA":"Thyroid","THYM":"Blood","UCEC":"Uterus","UCS":"Uterus"}

def stars(q): return "****" if q<1e-4 else "***" if q<1e-3 else "**" if q<1e-2 else "*" if q<0.05 else "ns"
def bh(p):
    """BH sensitivity analysis, preserving the input gene order."""
    return pd.Series(stats.false_discovery_control(p.to_numpy(dtype=float), method="bh"), index=p.index)

def nominal_p(delta):
    """Two-sided Wilcoxon tests on the canonical exported analysis table."""
    return pd.Series({g: stats.wilcoxon(delta[g].dropna(), alternative="two-sided",
                                      zero_method="wilcox", correction=False,
                                      method="auto").pvalue for g in delta})

def main():
    df = pd.read_csv(RAW)
    cancers = sorted(GTEX_MATCH)
    delta = pd.DataFrame(index=cancers, columns=ORDER, dtype=float)
    for c in cancers:
        tum = df[(df.group=="Tumor_TCGA") & (df.cancer_abbr==c)]
        nor = df[((df.group=="Normal_TCGA") & (df.cancer_abbr==c)) |
                 ((df.group=="Normal_GTEx") & (df.tissue==GTEX_MATCH[c]))]
        if len(tum) and len(nor):
            for g in ORDER: delta.loc[c,g] = tum[g].median() - nor[g].median()
    delta.index.name = "Cancer"
    os.makedirs(DERIVED, exist_ok=True)
    # Preserve the three-decimal analysis precision of the manuscript source
    # table. Retain unrounded deltas separately for a labelled sensitivity check.
    unrounded = delta.copy()
    unrounded.to_csv(os.path.join(DERIVED, f"{NM}_perCancer_delta_unrounded.csv"), float_format="%.17g")
    delta = delta.round(3)
    delta.to_csv(os.path.join(DERIVED, f"{NM}_perCancer_delta.csv"), float_format="%.3f")
    meanD = {g: delta[g].dropna().mean() for g in ORDER}
    p = nominal_p(delta)
    q = bh(p)
    pd.DataFrame({"gene": ORDER,
                  "class": ["arm" if g in ARMS else "control" if g in CTRL else "effector" for g in ORDER],
                  "mean_delta": [meanD[g] for g in ORDER],
                  "sd_delta": [delta[g].std(ddof=1) for g in ORDER],
                  "n": [delta[g].count() for g in ORDER],
                  "n_up": [int((delta[g].dropna()>0).sum()) for g in ORDER],
                  "wilcoxon_p_nominal": [p[g] for g in ORDER],
                  "sig": [stars(p[g]) for g in ORDER]}
                 ).sort_values("mean_delta", ascending=False
                 ).to_csv(os.path.join(DERIVED, f"{NM}_stats_summary.csv"), index=False)
    pd.DataFrame({"gene":ORDER, "nominal_p_3dp":p.reindex(ORDER),
                  "BH_q_3dp_sensitivity":q.reindex(ORDER),
                  "nominal_p_unrounded_sensitivity":nominal_p(unrounded).reindex(ORDER)}
                 ).to_csv(os.path.join(DERIVED, f"{NM}_sensitivity.csv"), index=False)
    with open(os.path.join(DERIVED, f"{NM}_analysis_policy.json"), "w") as f:
        json.dump({"primary":"nominal P values; no multiple-comparison adjustment",
                   "analysis_delta_decimals":3, "rounding":"pandas round, ties to even",
                   "wilcoxon":{"alternative":"two-sided","zero_method":"wilcox",
                               "correction":False,"method":"auto"},
                   "scipy_version":scipy.__version__,"numpy_version":np.__version__,
                   "pandas_version":pd.__version__,
                   "matplotlib_version":matplotlib.__version__,
                   "sensitivity":"BH across 12 genes and unrounded-delta tests are separate; not primary stars"}, f, indent=2)

    colmap = {**{g:"#c0392b" for g in ARMS}, **{g:"#e8a33d" for g in CTRL}, **{g:"#5b6b7a" for g in EFF}}
    gs = sorted(ORDER, key=lambda g: meanD[g])
    fig, ax = plt.subplots(figsize=(10.5,8.4))
    for i,g in enumerate(gs):
        d = delta[g].dropna().values
        ax.barh(i, meanD[g], color=colmap[g], alpha=.85, height=.62, zorder=2, edgecolor="black", linewidth=0.5)
        ax.errorbar(meanD[g], i, xerr=d.std(ddof=1), fmt="none", ecolor="black", capsize=2, lw=.8, zorder=4)
        ax.scatter(d, RNG.normal(i,0.07,len(d)), s=13, color="black", alpha=.45, zorder=3, linewidths=0)
        s = stars(p[g])
        ax.text(max(meanD[g], d.max())+0.15, i, s, va="center", fontsize=10,
                fontweight="bold" if s!="ns" else "normal", color="#111" if s!="ns" else "#999")
    ax.axvline(0, color="k", lw=.8)
    ax.set_yticks(range(len(gs))); ax.set_yticklabels([ALIAS.get(g,g) for g in gs], fontsize=11)
    for t,g in zip(ax.get_yticklabels(), gs):
        t.set_color(colmap[g] if g in ARMS+CTRL else "#333"); t.set_fontweight("bold" if g in ARMS+CTRL else "normal")
    ax.set_xlabel("Tumor - Normal   delta median log2(TPM+1)   (dot = one cancer type, bar = mean)", fontsize=11)
    ax.set_title("Tumor–normal expression across 29 cancer types",
                 fontsize=12, fontweight="bold")
    ax.legend(handles=[Patch(facecolor="#c0392b", label="Candidate internalizing arm (CDCP1, MET, EphA2)"),
                       Patch(facecolor="#e8a33d", label="Validated ADC-target control (HER2, EGFR)"),
                       Patch(facecolor="#5b6b7a", label="Conventional eTPD / uptake receptor")],
              frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(0.5,-0.10))
    ax.text(0.5, -0.24, "Two-sided one-sample Wilcoxon vs 0; nominal P (exploratory), n=29. Bars: mean +/- SD.\n"
            "**** P<1e-4  *** P<1e-3  ** P<1e-2  * P<0.05; ns P>=0.05",
            transform=ax.transAxes, ha="center", fontsize=8, color="#666")
    ax.spines[["top","right"]].set_visible(False); ax.margins(y=0.01)
    plt.tight_layout()
    os.makedirs(FIGDIR, exist_ok=True)
    fig.savefig(os.path.join(FIGDIR, f"{NM}_tumor_upregulation_dotsbar.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIGDIR, f"{NM}_tumor_upregulation_dotsbar.svg"), bbox_inches="tight")
    print("Wrote figure + derived tables.")

if __name__ == "__main__":
    main()
