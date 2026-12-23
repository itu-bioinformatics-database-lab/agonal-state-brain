#!/usr/bin/env python3
"""05_metabolome_prepare.py - brain metabolomes of ROSMAP (DLPFC) and Mayo (TCX), processed identically, and mapped
between cohorts.

Processing (same for both cohorts): named metabolites only (a Metabolon sub-pathway is required for interpretation);
probabilistic quotient normalization (Dieterle et al. 2006); log2; metabolites with > 25% missing values removed (the
ADMC rule, Batra et al. 2023; counts for 10-40% are reported); k-nearest-neighbour imputation (k = 10) on the log scale.
ROSMAP: the 2026 re-curated, batch-normalized release (annotation: data dictionary, sheet 'Chemical Annotation').
Mayo: the raw Metabolon export (sheet 'OrigScale', includes PSP); per-batch median scaling first if a batch row exists.
If the raw layout cannot be parsed safely, the processed AD + control file is used and this is reported.

Cross-cohort mapping (one-to-one): COMP_ID -> HMDB -> KEGG -> normalized name; ambiguous hits are left unmapped.
Outputs: data/metab/{ROSMAP,Mayo}_metabolome.tsv (individuals x metabolites, log2), {ROSMAP,Mayo}_annotation.tsv,
         data/metab/cross_cohort_map.tsv, results/05_metabolome/ (report, mapping_summary.csv)
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import KNNImputer

RAW = Path("raw/synapse")
OUT = Path("data/metab")
RES = Path("results/05_metabolome")
MISS = 0.25
lines = []


def log(m=""):
    print(m)
    lines.append(str(m))


def norm_name(s):
    s = str(s).lower().replace("*", "")
    return re.sub(r"[^a-z0-9]", "", s)


def pqn(X):
    """Probabilistic quotient normalization on the linear scale (rows = samples)."""
    ref = np.nanmedian(X, axis=0)
    q = X / ref
    f = np.nanmedian(q, axis=1)
    return X / f[:, None], f


def process(X, label):
    """X: samples x metabolites, linear scale with NaN for missing."""
    miss = np.isnan(X).mean(axis=0)
    for t in (0.10, 0.20, 0.25, 0.30, 0.40):
        log(f"  {label}: metabolites with <= {int(t * 100)}% missing: {(miss <= t).sum()} of {X.shape[1]}")
    keep = miss <= MISS
    Xn, f = pqn(X[:, keep])
    log(f"  {label}: PQN dilution factors median {np.median(f):.3f} (range {f.min():.3f}-{f.max():.3f})")
    L = np.log2(Xn)
    L[~np.isfinite(L)] = np.nan
    imp = KNNImputer(n_neighbors=10).fit_transform(L)
    return imp, keep


# ---------------------------------------------------------------- ROSMAP
def rosmap():
    log("ROSMAP")
    d = pd.read_csv(RAW / "rosmap_metab/ROSMAP_Brain514_recurated_batch_normalized_DATA_20260505_1518.csv", low_memory=False)
    dd = next((RAW / "rosmap_metab").glob("DATA DICTIONARY*Recurated*.xlsx"))
    ann = pd.read_excel(dd, sheet_name="Chemical Annotation")
    ann.columns = [str(c).strip().upper().replace(" ", "_") for c in ann.columns]
    ann["CHEM_ID"] = ann["CHEM_ID"].astype(str).str.replace(r"\.0$", "", regex=True)
    ids = d["individualID"].astype(str)
    chem_cols = [c for c in d.columns if c not in ("individualID", "PARENT_SAMPLE_NAME")]
    named = ann.loc[ann["SUB_PATHWAY"].notna() & (ann["SUB_PATHWAY"].astype(str).str.strip() != ""), "CHEM_ID"]
    chem_cols = [c for c in chem_cols if str(c) in set(named)]
    log(f"  samples {len(d)}, individuals {ids.nunique()}; named metabolites {len(chem_cols)}")
    dup = ids.duplicated(keep="first")
    if dup.any():
        log(f"  duplicated individuals removed: {int(dup.sum())}")
    d, ids = d[~dup.values], ids[~dup.values]
    X = np.array(d[chem_cols].apply(pd.to_numeric, errors="coerce"), dtype=float, copy=True)
    X[X <= 0] = np.nan
    L, keep = process(X, "ROSMAP")
    cols = [c for c, k in zip(chem_cols, keep) if k]
    M = pd.DataFrame(L, index=ids.values, columns=[f"R{c}" for c in cols])
    a = ann.set_index("CHEM_ID").loc[cols]
    A = pd.DataFrame({"metabolite": [f"R{c}" for c in cols], "name": a.get("CHEMICAL_NAME", a.get("PLOT_NAME")).values,
                      "super_pathway": a["SUPER_PATHWAY"].values, "sub_pathway": a["SUB_PATHWAY"].values,
                      "comp_id": a["COMP_ID"].astype(str).str.replace(r"\.0$", "", regex=True).values,
                      "hmdb": a.get("HMDB", pd.Series([None] * len(a))).values, "kegg": a.get("KEGG", pd.Series([None] * len(a))).values})
    return M, A


# ---------------------------------------------------------------- Mayo
def mayo_raw():
    f = RAW / "batra_bundle/mayo_all_metabolon_raw.XLSX"
    raw = pd.read_excel(f, sheet_name="OrigScale", header=None)
    hit = [(r, c) for r in range(min(40, raw.shape[0])) for c in range(min(30, raw.shape[1]))
           if str(raw.iat[r, c]).strip().upper() == "CLIENT IDENTIFIER"]
    hdr = [r for r in range(min(80, raw.shape[0])) if any(str(raw.iat[r, c]).strip().upper() == "BIOCHEMICAL" for c in range(min(30, raw.shape[1])))]
    if not hit or not hdr:
        raise ValueError("layout markers (CLIENT IDENTIFIER / BIOCHEMICAL) not found")
    r0, c0 = hit[0]
    h = hdr[0]
    samples = [str(x).strip() for x in raw.iloc[r0, c0 + 1:].tolist()]
    sc = [j for j, s in enumerate(samples) if re.match(r"^\d+_TCX$", s)]
    if len(sc) < 50:
        raise ValueError(f"only {len(sc)} sample columns of the form <id>_TCX found")
    annh = [str(x).strip().upper().replace(" ", "_") for x in raw.iloc[h, :c0 + 1].tolist()]
    body = raw.iloc[h + 1:, :]
    ann = body.iloc[:, :c0 + 1].copy()
    ann.columns = annh
    vals = body.iloc[:, [c0 + 1 + j for j in sc]].apply(pd.to_numeric, errors="coerce")
    vals.columns = [samples[j] for j in sc]
    ok = ann["BIOCHEMICAL"].notna().values
    ann, vals = ann[ok], vals[ok]
    batch = None
    for r in range(r0 + 1, h):
        lab = str(raw.iat[r, c0]).strip().upper()
        if "BATCH" in lab or "RUN DAY" in lab:
            batch = pd.Series([raw.iat[r, c0 + 1 + j] for j in sc], index=vals.columns)
            log(f"  Mayo raw: batch row '{lab}' found ({batch.nunique()} batches)")
            break
    return ann, vals, batch


def mayo():
    log("Mayo")
    try:
        ann, vals, batch = mayo_raw()
        source = "raw (OrigScale, all diagnoses)"
        X = vals.T                                                  # samples x metabolites
        if batch is not None:
            X = X.groupby(batch.values).transform(lambda c: c / np.nanmedian(c))
    except Exception as e:  # noqa: BLE001
        log(f"  !! raw Mayo file could not be parsed safely ({e}); using the processed AD + control file instead")
        raw = pd.read_excel(RAW / "batra_bundle/mayo_all_metabolon_raw.XLSX", sheet_name="OrigScale", header=None, nrows=30)
        raw.iloc[:30, :16].to_csv(RES / "mayo_raw_head_for_inspection.tsv", sep="\t", index=False, header=False)
        f = RAW / "batra_bundle/mayo_tcx_metabolomics_processed_data.xlsx"
        p = pd.read_excel(f, sheet_name="processed_tcx_ad_ctrl_samples", index_col=0)
        info = pd.read_excel(f, sheet_name="metabolite_info", index_col=0)
        info.columns = [str(c).strip().upper().replace(" ", "_") for c in info.columns]
        ann = info.rename(columns={"HMDB": "HMDB"})
        X = (2 ** p).T if np.nanmax(p.values) < 50 else p.T             # back to linear if stored as log
        ann = ann.loc[X.columns]
        source = "processed (AD + control only)"
    log(f"  source: {source}")
    sub = next(c for c in ann.columns if c in ("SUB_PATHWAY", "SUB-PATHWAY"))
    sup = next(c for c in ann.columns if c in ("SUPER_PATHWAY", "SUPER-PATHWAY"))
    keep_named = ann[sub].notna().values & (ann[sub].astype(str).str.strip() != "").values
    ann = ann[keep_named]
    X = X.loc[:, X.columns[keep_named]] if X.shape[1] == len(keep_named) else X[[c for c, k in zip(X.columns, keep_named) if k]]
    ids = pd.Series([str(s).split("_")[0] for s in X.index], index=X.index)
    dup = ids.duplicated(keep="first")
    X, ids = X[~dup.values], ids[~dup.values]
    log(f"  samples {len(X)}, named metabolites {X.shape[1]}")
    Xa = np.array(X, dtype=float, copy=True)
    Xa[Xa <= 0] = np.nan
    L, keep = process(Xa, "Mayo")
    cols = [c for c, k in zip(range(X.shape[1]), keep) if k]
    names = [f"M{i}" for i in cols]
    M = pd.DataFrame(L, index=ids.values, columns=names)
    a = ann.iloc[cols]
    comp = next((c for c in a.columns if c in ("COMP_ID", "COMP_IDSTR")), None)
    hm = next((c for c in a.columns if "HMDB" in str(c).upper()), None)     # the raw Mayo file labels it 'Group HMDB'
    kg = next((c for c in a.columns if "KEGG" in str(c).upper()), None)
    A = pd.DataFrame({"metabolite": names, "name": a["BIOCHEMICAL"].values if "BIOCHEMICAL" in a else a.index.values,
                      "super_pathway": a[sup].values, "sub_pathway": a[sub].values,
                      "comp_id": a[comp].astype(str).str.replace(r"\.0$", "", regex=True).values if comp else None,
                      "hmdb": a[hm].values if hm else None, "kegg": a[kg].values if kg else None})
    log(f"  Mayo identifier columns: HMDB <- {hm}, KEGG <- {kg}; HMDB present for {int(A.hmdb.notna().sum()) if hm else 0} metabolites")
    return M, A, source


# ---------------------------------------------------------------- cross-cohort mapping
def split_ids(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return set()
    return {t.strip() for t in re.split(r"[,;|]", str(x)) if t.strip() and t.strip().lower() != "nan"}


def cross_map(AR, AM):
    rows, mapped, used_r = [], {}, {}
    layers = [("COMP_ID", lambda a: split_ids(a.comp_id)), ("HMDB", lambda a: split_ids(a.hmdb)),
              ("KEGG", lambda a: split_ids(a.kegg)), ("normalized name", lambda a: {norm_name(a.name)} if str(a.name) != "nan" else set())]
    for lname, fn in layers:
        idx = {}
        for a in AR.itertuples():
            for k in fn(a):
                idx.setdefault(k, set()).add(a.metabolite)
        n = 0
        for a in AM.itertuples():
            if a.metabolite in mapped:
                continue
            cand = set()
            for k in fn(a):
                cand |= idx.get(k, set())
            cand -= set(used_r)
            if len(cand) == 1:
                r = cand.pop()
                mapped[a.metabolite] = (r, lname)
                used_r[r] = a.metabolite
                n += 1
        rows.append(dict(step=lname, mapped=n))
    tab = pd.DataFrame([dict(mayo=m, rosmap=r, method=l) for m, (r, l) in mapped.items()])
    summ = pd.DataFrame(rows)
    summ.loc[len(summ)] = dict(step="total mapped (one-to-one)", mapped=len(tab))
    summ["percent_of_Mayo"] = (100 * summ["mapped"] / len(AM)).round(2)
    summ["percent_of_ROSMAP"] = (100 * summ["mapped"] / len(AR)).round(2)
    return tab, summ


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    MR, AR = rosmap()
    MM, AM, source = mayo()
    MR.to_csv(OUT / "ROSMAP_metabolome.tsv", sep="\t")
    MM.to_csv(OUT / "Mayo_metabolome.tsv", sep="\t")
    AR.to_csv(OUT / "ROSMAP_annotation.tsv", sep="\t", index=False)
    AM.to_csv(OUT / "Mayo_annotation.tsv", sep="\t", index=False)
    tab, summ = cross_map(AR, AM)
    tab.to_csv(OUT / "cross_cohort_map.tsv", sep="\t", index=False)
    summ.to_csv(RES / "mapping_summary.csv", index=False)
    log(f"\nCROSS-COHORT MAPPING (Mayo {len(AM)} -> ROSMAP {len(AR)} metabolites):\n{summ.to_string(index=False)}")
    for lab, A in (("ROSMAP", AR), ("Mayo", AM)):
        log(f"{lab} super-pathways: {A['super_pathway'].value_counts().to_dict()}")
    log(f"Mayo source: {source}")
    (RES / "report.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
