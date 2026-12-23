#!/usr/bin/env python3
"""Figure 6: separating the agonal state makes Alzheimer's disease signatures more reproducible.

Reads the aggregate tables written by code/41_unmasking.R (results/run_unmasking) and code/42_benchmark.R
(results/run_benchmark) and writes figures/Figure6.png.

  a  agreement of AD signatures (Spearman rho of AD t statistics) over the 15 pairs of cohort-region sets
  b  meta-analytic AD genes without adjustment, after 200 random signatures and after the slow-death score
  c  replication of unmasked genes in sets of other cohorts against strength-matched genes
  d  within-cohort AUROC without and with the slow-death score (gene features, 30 RNA tasks x 4 learners)
  e  AD classifiers trained in ROSMAP and applied unchanged to MayoRNAseq
  f  change in AUROC of AD classifiers applied unchanged to sets of other cohorts

Usage (from the repository root):  python figures/figure6_ad_signatures.py [results_dir]
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

RES = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results")
OUT = Path("figures/Figure6.png")

RED, GREY, PURPLE, DARK = "#B8403A", "#8C8C8C", "#6A4C9C", "#333333"
plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.linewidth": 0.6,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42,
})


def read(path):
    return pd.read_csv(RES / path, sep="\t")


u2 = read("run_unmasking/U2_pairwise_agreement.tsv")
r2 = read("run_benchmark/R2_replication_of_unmasked.tsv")
t1 = read("run_benchmark/T1_cross_cohort_transfer.tsv")
b2 = read("run_benchmark/B2_pooled_auroc.tsv")
report = (RES / "run_unmasking/report.txt").read_text()
m = re.search(r"AD genes base (\d+) -> adjusted (\d+) \(unmasked \d+, masked \d+\); random signatures: "
              r"median (\d+) AD genes \(95th (\d+)\), P=([\d.]+)", report)
meta = dict(zip(["base", "adj", "rmed", "r95", "P"], [float(x) for x in m.groups()]))

within = (b2[(b2.layer == "gene") & (b2.clinical == "alone") & b2.features.isin(["before", "after"])]
          .pivot_table(index=["task", "model"], columns="features", values="pooled_auc").dropna())
r2["target"] = r2.discovery.str.split("|").str[2]
rep = r2[(r2.layer == "gene") & r2.target.isin(["AD", "Braak_5_6"])
         & ~r2.discovery.str.contains("frontal_pole") & ~r2.replication.str.contains("frontal_pole")]

fig, axs = plt.subplots(2, 3, figsize=(6.1, 5.2), layout="constrained")

# a  agreement between sets
ax = axs[0, 0]
for _, r in u2.iterrows():
    up = r.rho_adjusted > r.rho_base
    ax.plot([0, 1], [r.rho_base, r.rho_adjusted], color=GREY if up else "#BDBDBD", lw=0.9, ls="-" if up else "--", zorder=1)
ax.plot([0, 1], [u2.rho_base.median(), u2.rho_adjusted.median()], color=RED, lw=2.4, marker="o", ms=6, zorder=3)
ax.text(1.08, u2.rho_adjusted.median(), "median", color=RED, fontsize=7.5, va="center")
ax.set_xticks([0, 1]); ax.set_xticklabels(["without", "with"])
ax.set_xlabel("slow-death score\n11 of 15 pairs higher, P = 0.048")
ax.set_xlim(-0.2, 1.6); ax.set_ylim(0.08, 0.8)
ax.set_ylabel("agreement of AD signatures\n(Spearman ρ between sets)")
ax.set_title("Agreement rises")

# b  meta-analysis against random signatures
ax = axs[0, 1]
ax.plot([meta["rmed"], meta["r95"]], [1, 1], color=GREY, lw=3, solid_capstyle="butt", zorder=1)
ax.plot(meta["rmed"], 1, "o", color=GREY, ms=6, zorder=2)
ax.plot(meta["r95"], 1, "|", color=GREY, ms=10, mew=1.5)
ax.plot(meta["base"], 2, "o", color=DARK, ms=6, mfc="white", mew=1.5)
ax.plot(meta["adj"], 0, "o", color=RED, ms=7)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels(["none", "random\n(n = 200)", "slow-death\nscore"])
ax.set_ylim(-0.6, 2.6)
ax.set_xlabel("meta-analytic AD genes\n(six sets, FDR < 0.05)")
ax.set_xticks([10800, 11100, 11400]); ax.set_xticklabels(["10.8k", "11.1k", "11.4k"]); ax.set_xlim(10550, 11480)
ax.text(meta["rmed"], 1.3, "median", fontsize=7.5, color=GREY, ha="center")
ax.text(meta["r95"], 1.3, "95th pct", fontsize=7.5, color=GREY, ha="center")
ax.text(meta["adj"], -0.45, f"P = {meta['P']:.3f}", fontsize=7.5, color=RED, ha="right")
ax.set_title("Beats random")

# c  replication of unmasked genes
ax = axs[0, 2]
for target, marker in [("AD", "o"), ("Braak_5_6", "s")]:
    d = rep[rep.target == target]; s = d.P_concordance < 0.05
    ax.scatter(d.concordance_matched[s], d.sign_concordance[s], marker=marker, s=18, color=PURPLE, zorder=3)
    ax.scatter(d.concordance_matched[~s], d.sign_concordance[~s], marker=marker, s=18, facecolor="white", edgecolor=PURPLE, zorder=3)
ax.plot([0.52, 1], [0.52, 1], color=GREY, lw=0.8, ls="--", zorder=1)
ax.set_xlim(0.52, 1); ax.set_ylim(0.52, 1); ax.set_xticks([0.6, 0.8, 1.0]); ax.set_yticks([0.6, 0.8, 1.0])
ax.set_xlabel("concordance,\nmatched genes"); ax.set_ylabel("concordance,\nunmasked genes")
ax.set_title("Genes replicate")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=PURPLE, label="AD"),
                   Line2D([], [], marker="s", ls="", color=PURPLE, label="Braak")],
          loc="lower right", handletextpad=0.1, borderaxespad=0.1)

# d  within-cohort accuracy
ax = axs[1, 0]
ax.scatter(within.before, within.after, s=9, color=GREY, alpha=0.7, edgecolor="none")
ax.plot([0.45, 0.95], [0.45, 0.95], color=DARK, lw=0.8, ls="--")
ax.set_xlim(0.45, 0.95); ax.set_ylim(0.45, 0.95); ax.set_xticks([0.5, 0.7, 0.9]); ax.set_yticks([0.5, 0.7, 0.9])
ax.set_xlabel("AUROC without\nslow-death score"); ax.set_ylabel("AUROC with\nslow-death score")
ax.set_title("No loss within")
ax.text(0.94, 0.47, "none differ\nafter FDR", fontsize=7.5, color=DARK, ha="right", va="bottom")

# e  ROSMAP -> MayoRNAseq
ax = axs[1, 1]
tr = (t1[(t1.layer == "gene") & (t1.train == "ROSMAP__DLPFC") & (t1.test == "Mayo__TCX")]
      .set_index("model").loc[["LR", "RF", "SVM", "XGB"]])
for i, (_, r) in enumerate(tr.iterrows()):
    ax.annotate("", xy=(r.auc_after, i), xytext=(r.auc_before, i),
                arrowprops=dict(arrowstyle="->", color=RED, lw=1.4, shrinkA=4, shrinkB=4))
    ax.plot(r.auc_before, i, "o", mfc="white", mec=DARK, ms=6, mew=1.3)
    ax.plot(r.auc_after, i, "o", color=RED, ms=6)
    if r.FDR_after_vs_before < 0.05:
        ax.text(r.auc_after + 0.007, i, f"FDR {r.FDR_after_vs_before:.3f}", va="center", fontsize=7.5, color=RED)
ax.set_yticks(range(4)); ax.set_yticklabels(list(tr.index)); ax.set_ylim(3.5, -1.3)
ax.set_xlim(0.74, 0.93); ax.set_xticks([0.75, 0.8, 0.85, 0.9])
ax.set_xlabel("AUROC for AD in MayoRNAseq\n(trained in ROSMAP)")
ax.set_title("ROSMAP → Mayo")
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec=DARK, label="without"),
                   Line2D([], [], marker="o", ls="", color=RED, label="with score")],
          loc="upper left", handletextpad=0.1, ncols=2, columnspacing=0.5, borderaxespad=0.1)

# f  transfer between all cohorts
ax = axs[1, 2]
gg = t1[t1.layer == "gene"].copy(); gg["d"] = gg.auc_after - gg.auc_before
names = {"ROSMAP__DLPFC": "ROSMAP", "Mayo__TCX": "Mayo", "MSBB__frontal_pole": "MSBB FP",
         "MSBB__inferior_frontal_gyrus": "MSBB IFG", "MSBB__superior_temporal_gyrus": "MSBB STG",
         "MSBB__parahippocampal_gyrus": "MSBB PHG"}
order = [k for k in names if k in set(gg.train)]
rng = np.random.default_rng(1)
for i, train in enumerate(order):
    d = gg[gg.train == train]; sig = (d.FDR_after_vs_before < 0.05).values
    y = i + rng.uniform(-0.2, 0.2, len(d))
    ax.scatter(d.d, y, s=11, c=np.where(d.d > 0, RED, GREY), edgecolor="none", alpha=0.85)
    ax.scatter(d.d[sig], y[sig], s=40, facecolor="none", edgecolor=DARK, lw=0.9)
ax.axvline(0, color=DARK, lw=0.8)
ax.set_yticks(range(len(order))); ax.set_yticklabels([names[o] for o in order]); ax.set_ylim(len(order) + 0.9, -0.6)
ax.set_xlim(-0.05, 0.11); ax.set_xticks([0, 0.05, 0.1])
ax.set_xlabel("ΔAUROC in other cohorts\n(with − without score)")
ax.set_title("All cohort pairs")
n_up, n_all = int((gg.d > 0).sum()), len(gg)
ax.text(0.108, len(order) + 0.7, f"{n_up} of {n_all} up\nP = 0.022", ha="right", va="bottom", fontsize=7.5, color=DARK)

for ax, letter in zip(axs.flat, "abcdef"):
    ax.text(-0.36, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom", ha="left")

OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT)
print(f"written {OUT}")
