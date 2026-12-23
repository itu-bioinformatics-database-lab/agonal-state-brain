#!/usr/bin/env python3
"""01c_qc_diagnostics.py - is sample exclusion independent of the variables we will test?

For every cohort x tissue (data/<set>/qc_all.tsv written by 01_assemble.py):
  * share of samples flagged at 2.5 / 3 / 4 MAD and distributions of library size and mapping fraction;
  * association of the flag with technical variables and, crucially, with the variables of interest
    (GTEx: Hardy scale; AMP-AD: diagnosis), with chi-square / Fisher tests;
  * TMM normalization factors (data/<set>/tmm_factors.tsv): samples beyond 3 MAD of log factor.
Output: results/01c_qc/report.txt (+ tables) and results/01c_qc.zip
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RES = Path("results/01c_qc")
RES.mkdir(parents=True, exist_ok=True)
lines = []


def p(*a):
    msg = " ".join(str(x) for x in a)
    print(msg)
    lines.append(msg)


def assoc(df, flag, var):
    if var not in df or df[var].nunique(dropna=True) < 2:
        return
    tab = pd.crosstab(df[var].astype(str), df[flag])
    if tab.shape[1] < 2:
        p(f"    {var}: no flagged samples")
        return
    chi2, pv, _, _ = stats.chi2_contingency(tab)
    rate = (tab[True] / tab.sum(axis=1)).round(3)
    p(f"    {var}: flagged share by level {rate.to_dict()}  | chi-square P = {pv:.3g}")


def mad_out(x, k=3.0):
    x = np.asarray(x, float)
    med = np.median(x)
    mad = 1.4826 * np.median(np.abs(x - med))
    return np.abs(x - med) > k * mad if mad > 0 else np.zeros(len(x), bool)


for d in sorted(Path("data").glob("*__*")):
    q = d / "qc_all.tsv"
    if not q.exists():
        continue
    df = pd.read_csv(q, sep="\t", index_col=0, low_memory=False)
    n = len(df)
    p(f"\n=== {d.name}: {n} samples")
    p(f"  flagged: 2.5 MAD {df['qc_outlier_2p5'].mean():.1%} | 3 MAD {df['qc_outlier'].mean():.1%} | 4 MAD {df['qc_outlier_4'].mean():.1%}"
      f" | sex mismatch {int(df['sex_mismatch'].sum())}")
    for col in ["lib_size", "uniq_frac"]:
        a, b = df.loc[~df["qc_outlier"], col], df.loc[df["qc_outlier"], col]
        p(f"  {col}: kept median {a.median():.4g} (IQR {a.quantile(.25):.4g}-{a.quantile(.75):.4g}); "
          f"flagged median {b.median() if len(b) else float('nan'):.4g} (range {b.min() if len(b) else float('nan'):.4g}-{b.max() if len(b) else float('nan'):.4g})")
    p("  association of the 3-MAD flag with:")
    for var in ["hardy", "extraction", "centre", "age_group", "sex", "contribution", "batch", "diagnosis", "cogdx", "runType", "CERAD"]:
        if var == "batch" and df.get(var, pd.Series()).nunique() > 30:
            continue
        assoc(df, "qc_outlier", var)
    if "hardy" in df:
        ok = df[df["hardy"].isin([2, 4])]
        if len(ok) and ok["qc_outlier"].any():
            t = pd.crosstab(ok["hardy"], ok["qc_outlier"])
            if t.shape == (2, 2):
                orr, pf = stats.fisher_exact(t.values)
                p(f"  PRIMARY CONTRAST (Hardy 4 vs 2): flagged {t.loc[4, True]}/{t.loc[4].sum()} vs {t.loc[2, True]}/{t.loc[2].sum()}; "
                  f"Fisher odds ratio {orr:.2f}, P = {pf:.3g}")
    tm = d / "tmm_factors.tsv"
    if tm.exists():
        t = pd.read_csv(tm, sep="\t")
        o = mad_out(np.log2(t["norm_factor"]))
        p(f"  TMM factors: median {t['norm_factor'].median():.3f}, range {t['norm_factor'].min():.3f}-{t['norm_factor'].max():.3f}; "
          f"beyond 3 MAD of log2 factor: {int(o.sum())} samples ({o.mean():.1%})")
        t.assign(tmm_outlier=o).to_csv(RES / f"tmm__{d.name}.tsv", sep="\t", index=False)
    df.to_csv(RES / f"qc__{d.name}.tsv", sep="\t")

(RES / "report.txt").write_text("\n".join(lines) + "\n")
z = shutil.make_archive(str(RES), "zip", root_dir=RES)
print(f"\nZIP for upload: {z}")
