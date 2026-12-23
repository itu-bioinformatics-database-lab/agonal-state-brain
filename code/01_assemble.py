#!/usr/bin/env python3
"""01_assemble.py - assemble raw counts and sample tables for every cohort and tissue, with sample QC.

For GTEx (brain), ROSMAP, Mayo and MSBB:
  1. match count columns to the sample metadata and apply consortium exclusions;
  2. clean genes (drop STAR summary rows, strip Ensembl versions, drop PAR_Y copies);
  3. sample QC flags (recorded, NOT used for exclusion: in GTEx the mapping-rate distribution sits at its ceiling,
     so MAD rules flag healthy samples, and the flags were associated with Hardy scale and diagnosis - a selection
     bias; low-depth samples are down-weighted by voom instead). Flags are computed within cohort x tissue x technical protocol stratum (RNA extraction in GTEx, data-contribution batch in
     ROSMAP, read type in MSBB): zero libraries, and lower-tail outliers (> 3 MAD below the stratum median) of log library
     size and of the uniquely mapped fraction; strata with fewer than 20 samples are pooled with the rest of the tissue.
     Protocols differ systematically in these metrics, so a tissue-wide rule would remove whole protocol groups.
     Sensitivity counts at 2.5 and 4 MAD are reported;
  4. exclusions: consortium exclusions, sex mismatch (predicted from XIST versus Y-linked genes), and
  5. one sample per individual and tissue (the sample with the largest library is kept).

Outputs (per cohort x tissue):  data/<cohort>__<tissue>/counts.tsv.gz  (genes x samples, integers)
                                data/<cohort>__<tissue>/samples.tsv     (one row per kept sample)
                                results/01_assemble_report.txt
No outcome variable is used anywhere in this step.

Run from ~/pmbrain:  python code/01_assemble.py
"""
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("raw")
H = RAW / "synapse/harmonization"
DATA = Path("data")
REPORT = Path("results/01_assemble_report.txt")
MAD_K, MAD_SENS = 3.0, (2.5, 4.0)
Y_GENES = ["ENSG00000129824", "ENSG00000067048", "ENSG00000114374", "ENSG00000012817", "ENSG00000198692",
           "ENSG00000099725", "ENSG00000183878"]          # RPS4Y1, DDX3Y, USP9Y, KDM5D, EIF1AY, ZFY, UTY
XIST = "ENSG00000229807"
GTEX_CORTEX = {"Brain - Frontal Cortex (BA9)", "Brain - Cortex", "Brain - Anterior cingulate cortex (BA24)"}
log_lines = []


def log(msg=""):
    print(msg)
    log_lines.append(msg)


def clean_genes(c):
    c = c.loc[[i for i in c.index if not str(i).startswith("N_")]]
    c = c.loc[[i for i in c.index if not str(i).endswith("_PAR_Y")]]
    c.index = [str(i).split(".")[0] for i in c.index]
    if c.index.duplicated().any():
        c = c.groupby(level=0).sum()
    return c


def age_censored(v):
    s = v.astype(str).str.strip()
    cens = s.str.contains(r"90\+|90_or_over|^90$", regex=True)
    num = pd.to_numeric(s.str.replace("90+", "90", regex=False).str.replace("90_or_over", "90", regex=False), errors="coerce")
    return num.clip(upper=90), cens.astype(int)


def mad_low(x, k):
    x = np.asarray(x, float)
    med = np.nanmedian(x)
    mad = 1.4826 * np.nanmedian(np.abs(x - med))
    return x < med - k * mad if mad > 0 else np.zeros(len(x), bool)


def predicted_sex(counts):
    lib = counts.sum(axis=0).replace(0, np.nan)
    cpm = np.log2(counts.div(lib, axis=1) * 1e6 + 1)
    y = [g for g in Y_GENES if g in cpm.index]
    if XIST not in cpm.index or not y:
        return pd.Series(np.nan, index=counts.columns)
    return pd.Series(np.where(cpm.loc[y].mean(axis=0) > cpm.loc[XIST], "male", "female"), index=counts.columns)


def flags_by_stratum(s, k, strata_col):
    ll = np.log10(s["lib_size"].values)
    uf = s["uniq_frac"].values
    out = np.zeros(len(s), bool)
    if strata_col is None or strata_col not in s:
        return mad_low(ll, k) | mad_low(uf, k)
    st = s[strata_col].astype(str).values
    small = [g for g in np.unique(st) if (st == g).sum() < 20]
    st = np.where(np.isin(st, small), "__pooled__", st)
    for g in np.unique(st):
        m = st == g
        out[m] = mad_low(ll[m], k) | mad_low(uf[m], k)
    return out


def qc_and_write(cohort, tissue, counts, s, uniq_frac, batch_col, strata_col=None):
    """counts: genes x samples (already restricted to s.index); s: sample table indexed by sample ID."""
    tag = f"{cohort}__{re.sub(r'[^A-Za-z0-9]+', '_', tissue).strip('_')}"
    n0 = s.shape[0]
    lib = counts.sum(axis=0)
    s = s.assign(lib_size=lib.reindex(s.index).values, uniq_frac=uniq_frac.reindex(s.index).values)
    zero = s["lib_size"] <= 0
    s = s[~zero]
    counts = counts[s.index]
    flags = {k: flags_by_stratum(s, k, strata_col) for k in (MAD_K,) + MAD_SENS}
    out = flags[MAD_K]
    s = s.assign(qc_outlier=out)
    sex_pred = predicted_sex(counts)
    s = s.assign(sex_predicted=sex_pred.values)
    mismatch = s["sex"].notna() & s["sex_predicted"].notna() & (s["sex"] != s["sex_predicted"])
    keep = ~mismatch                       # MAD flags are NOT used for exclusion (see 01c: they track Hardy / diagnosis)
    d0 = DATA / tag
    d0.mkdir(parents=True, exist_ok=True)
    s.assign(sex_mismatch=mismatch.values, qc_outlier_2p5=flags[2.5], qc_outlier_4=flags[4.0]).to_csv(d0 / "qc_all.tsv", sep="\t")
    s2 = s[keep].sort_values("lib_size", ascending=False)
    dup = s2.duplicated("individualID", keep="first")
    s2 = s2[~dup].sort_index()
    c2 = counts[s2.index].astype(np.int64)
    d = DATA / tag
    d.mkdir(parents=True, exist_ok=True)
    c2.to_csv(d / "counts.tsv.gz", sep="\t", compression="gzip")
    s2.to_csv(d / "samples.tsv", sep="\t")
    log(f"  {tag:45s} samples {n0:5d} -> zero lib {int(zero.sum())}, QC outliers {int(out.sum())} "
        f"(2.5 MAD: {int(flags[2.5].sum())}, 4 MAD: {int(flags[4.0].sum())}), sex mismatch {int(mismatch.sum())}, "
        f"duplicate individuals {int(dup.sum())}; QC strata: {s[strata_col].astype(str).value_counts().to_dict() if strata_col in s else 'none'} -> kept {len(s2)} samples / {s2['individualID'].nunique()} individuals; "
        f"genes {c2.shape[0]}; batches {s2[batch_col].nunique() if batch_col in s2 else 'n/a'}")


# --------------------------------------------------------------------------- AMP-AD helpers
def read_star(paths):
    st = pd.concat([pd.read_csv(p, sep="\t") for p in paths], ignore_index=True)
    st = st.drop_duplicates("Sample").set_index("Sample")
    return pd.to_numeric(st["Uniquely mapped reads %"].astype(str).str.rstrip("%"), errors="coerce") / 100


def rosmap():
    log("\nROSMAP")
    counts = pd.concat([pd.read_csv(p, sep="\t", index_col=0) for p in sorted(H.glob("ROSMAP_batch*_gene_all_counts_matrix_clean.txt"))], axis=1)
    counts = counts.loc[:, ~counts.columns.duplicated()]
    counts = clean_genes(counts)
    uniq = read_star(sorted(H.glob("ROSMAP_batch*_Star_Log_Merged_clean.txt")))
    cov = pd.read_csv(H / "ROSMAP_Covariates_ages_censored.tsv", sep="\t", dtype={"individualID": str})
    clin = pd.read_csv(RAW / "synapse/rosmap_meta/ROSMAP_clinical.csv", dtype={"individualID": str, "projid": str})
    s = cov.merge(clin[["individualID", "projid", "Study", "educ", "cogdx", "braaksc", "ceradsc", "cts_mmse30_lv", "apoe_genotype"]],
                  on="individualID", how="left")
    s["age"], s["age_censored"] = age_censored(s["age_death"])
    s = s.rename(columns={"final_batch": "batch"}).set_index("specimenID")
    s["cohort"] = "ROSMAP"
    s["contribution"] = s["batch"].astype(str).str.split("_").str[0]
    log(f"  count columns {counts.shape[1]}; curated covariate samples {len(s)}; matched {s.index.isin(counts.columns).sum()}")
    s = s[s.index.isin(counts.columns)]
    for t in sorted(s["tissue"].unique()):
        st = s[s["tissue"] == t]
        qc_and_write("ROSMAP", t, counts[st.index], st, uniq, "batch", "contribution")


def mayo():
    log("\nMayo")
    counts = clean_genes(pd.read_csv(H / "Mayo_gene_all_counts_matrix_clean.txt", sep="\t", index_col=0))
    uniq = read_star([H / "Mayo_Star_Log_Merged_clean.txt"])
    s = pd.read_csv(H / "Mayo_Covariates_ages_censored.tsv", sep="\t", dtype={"individualID": str})
    ind = pd.read_csv(RAW / "synapse/mayo_meta/MayoRNAseq_individual_metadata.csv", dtype={"individualID": str})
    s = s.merge(ind[["individualID", "Braak", "Thal"]].drop_duplicates("individualID"), on="individualID", how="left")
    s["age"], s["age_censored"] = age_censored(s["age_death"])
    s = s.rename(columns={"flowcell": "batch"}).set_index("specimenID")
    s["cohort"] = "Mayo"
    log(f"  count columns {counts.shape[1]}; curated covariate samples {len(s)}; matched {s.index.isin(counts.columns).sum()}")
    s = s[s.index.isin(counts.columns)]
    for t in sorted(s["tissue"].unique()):
        st = s[s["tissue"] == t]
        qc_and_write("Mayo", t, counts[st.index], st, uniq, "batch")


def msbb():
    log("\nMSBB")
    counts = clean_genes(pd.read_csv(H / "MSBB_gene_all_counts_matrix_clean.txt", sep="\t", index_col=0))
    uniq = read_star([H / "MSBB_Star_Log_Merged_clean.txt"])
    assay = pd.read_csv(RAW / "synapse/msbb_meta/MSBB_assay_rnaSeq_metadata.csv", dtype=str)
    bio = pd.read_csv(RAW / "synapse/msbb_meta/MSBB_biospecimen_metadata.csv", dtype=str)
    ind = pd.read_csv(RAW / "synapse/msbb_meta/MSBB_individual_metadata.csv", dtype=str)
    bio = bio[bio["assay"] == "rnaSeq"]
    bio = bio[bio["exclude"].astype(str).str.lower() != "true"]
    # match count columns to specimen IDs: exact, or after removing a trailing '_<sequencingBatch>' token
    known = set(bio["specimenID"])
    col2spec = {}
    for c in counts.columns:
        if c in known:
            col2spec[c] = c
        else:
            base = c.rsplit("_", 1)[0]
            if base in known:
                col2spec[c] = base
    log(f"  count columns {counts.shape[1]}; matched to non-excluded rnaSeq specimens {len(col2spec)}; "
        f"unmatched {counts.shape[1] - len(col2spec)} (e.g. {[c for c in counts.columns if c not in col2spec][:5]})")
    s = pd.DataFrame({"column": list(col2spec), "specimenID": list(col2spec.values())})
    s = s.merge(bio[["specimenID", "individualID", "tissue"]], on="specimenID", how="left")
    s = s.merge(assay[["specimenID", "RIN", "sequencingBatch", "runType"]].drop_duplicates("specimenID"), on="specimenID", how="left")
    s = s.merge(ind[["individualID", "sex", "ageDeath", "pmi", "CERAD", "Braak", "CDR", "apoeGenotype", "race"]], on="individualID", how="left")
    s["age"], s["age_censored"] = age_censored(s["ageDeath"])
    s["pmi"] = pd.to_numeric(s["pmi"], errors="coerce") / 60.0          # minutes -> hours
    s["RIN"] = pd.to_numeric(s["RIN"], errors="coerce")
    s = s.rename(columns={"sequencingBatch": "batch"}).set_index("column")
    s["cohort"] = "MSBB"
    for t in sorted(s["tissue"].dropna().unique()):
        st = s[s["tissue"] == t]
        qc_and_write("MSBB", t, counts[st.index], st, uniq, "batch", "runType")


def gtex():
    log("\nGTEx (brain)")
    sa = pd.read_csv(RAW / "GTEx/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sp = pd.read_csv(RAW / "GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    gct = RAW / "GTEx/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"
    with gzip.open(gct, "rt") as f:
        f.readline(); f.readline()
        header = f.readline().rstrip("\n").split("\t")
    br = sa[(sa["SMTS"] == "Brain") & sa["SAMPID"].isin(header)].copy()
    cols = ["Name"] + br["SAMPID"].tolist()
    log(f"  reading {len(br)} brain samples from the counts file ...")
    counts = pd.read_csv(gct, sep="\t", skiprows=2, usecols=cols, index_col=0, dtype={c: np.int32 for c in cols[1:]})
    counts = clean_genes(counts)
    br["individualID"] = br["SAMPID"].str.split("-").str[:2].str.join("-")
    s = br.merge(sp, left_on="individualID", right_on="SUBJID", how="left")
    s["sex"] = s["SEX"].map({1: "male", 2: "female"})
    s = s.rename(columns={"SMTSD": "tissue", "SMRIN": "RIN", "SMTSISCH": "ischaemic_time", "SMNABTCHT": "extraction",
                          "SMGEBTCH": "batch", "AGE": "age_group", "DTHHRDY": "hardy", "SMCENTER": "centre"})
    s["cortex_primary"] = s["tissue"].isin(GTEX_CORTEX)
    s["cohort"] = "GTEx"
    uniq = pd.Series(pd.to_numeric(s["SMMAPRT"], errors="coerce").values, index=s["SAMPID"].values)  # mapping rate
    s = s.set_index("SAMPID")[["individualID", "tissue", "cortex_primary", "sex", "age_group", "hardy", "RIN", "ischaemic_time",
                              "extraction", "batch", "centre", "cohort"]]
    for t in sorted(s["tissue"].unique()):
        st = s[s["tissue"] == t]
        qc_and_write("GTEx", t, counts[st.index], st, uniq, "batch", "extraction")


def main():
    for fn in (gtex, rosmap, mayo, msbb):
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            log(f"  !! {fn.__name__} failed: {type(e).__name__}: {e}")
            log(traceback.format_exc())
    REPORT.parent.mkdir(exist_ok=True)
    REPORT.write_text("\n".join(log_lines) + "\n")
    print(f"\nWritten: {REPORT}")


if __name__ == "__main__":
    main()
