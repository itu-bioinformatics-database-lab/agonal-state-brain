#!/usr/bin/env python3
"""00_inventory.py - structure-only inventory of the raw data (no outcome analysis).

Reports, for every downloaded file: dimensions, column names, identifier formats and the distribution of design
variables (tissue, diagnosis, batch, Hardy scale, cell types). It computes no association with any outcome, so it
can be run before the analysis protocol is registered.

Run from ~/pmbrain:   python code/00_inventory.py
Output: results/00_inventory.txt
"""
import gzip
import io
import sys
import traceback
from pathlib import Path

import pandas as pd

R = Path("raw")
OUT = Path("results/00_inventory.txt")
OUT.parent.mkdir(exist_ok=True)
buf = io.StringIO()


def p(*a):
    print(*a)
    print(*a, file=buf)


def section(title):
    p("\n" + "=" * 100 + f"\n{title}\n" + "=" * 100)


def safe(fn):
    def wrap(*a, **k):
        try:
            fn(*a, **k)
        except Exception as e:  # noqa: BLE001
            p(f"  !! {type(e).__name__}: {e}")
            p("  " + traceback.format_exc().strip().splitlines()[-2][:200])
    return wrap


def show_cols(df, max_cols=200):
    cols = list(df.columns)
    p(f"  columns ({len(cols)}): {cols[:max_cols]}{' ...' if len(cols) > max_cols else ''}")


def value_counts(df, cols, top=15):
    for c in cols:
        if c in df.columns:
            vc = df[c].astype(str).value_counts(dropna=False)
            p(f"  {c}: {vc.size} distinct; top: {vc.head(top).to_dict()}")


def numeric_summary(df, cols):
    for c in cols:
        if c in df.columns:
            v = pd.to_numeric(df[c], errors="coerce")
            p(f"  {c}: n={v.notna().sum()} / {len(v)}; min={v.min()}, median={v.median()}, max={v.max()}")


def find_cols(df, keys):
    out = []
    for c in df.columns:
        lc = str(c).lower()
        if any(k in lc for k in keys):
            out.append(c)
    return out


DESIGN_KEYS = ["tissue", "region", "diagnos", "dx", "cogdx", "braak", "cerad", "sex", "msex", "age", "pmi", "rin", "ph",
               "batch", "platform", "sequenc", "flowcell", "libraryprep", "readlength", "runtype", "assay", "exclude",
               "specimen", "individual", "study", "apoe", "race", "notes", "organ", "nucleicacid"]


@safe
def table(path, sep=None, header_only=False, design=True, index_hint=None):
    path = Path(path)
    p(f"\n--- {path}  ({path.stat().st_size / 1e6:.1f} MB)")
    if header_only:
        with open(path) as f:
            head = [next(f) for _ in range(3)]
        cols = head[0].rstrip("\n").split(sep or "\t")
        p(f"  header fields: {len(cols)}; first: {cols[:6]}; last: {cols[-3:]}")
        p(f"  row 2 first fields: {head[1].split(sep or chr(9))[:4]}")
        return
    df = pd.read_csv(path, sep=sep, engine="python" if sep is None else "c", low_memory=False)
    p(f"  shape: {df.shape}")
    show_cols(df)
    p(f"  first row: {df.iloc[0].astype(str).tolist()[:12]}")
    if design:
        cols = find_cols(df, DESIGN_KEYS)
        cat = [c for c in cols if df[c].dtype == object or df[c].nunique() <= 30]
        num = [c for c in cols if c not in cat]
        value_counts(df, cat)
        numeric_summary(df, num)


@safe
def counts_matrix(path):
    path = Path(path)
    p(f"\n--- {path}  ({path.stat().st_size / 1e6:.1f} MB)")
    df = pd.read_csv(path, sep="\t", index_col=0)
    p(f"  shape: {df.shape} (genes x samples)")
    p(f"  first gene IDs: {list(df.index[:5])}; last: {list(df.index[-5:])}")
    p(f"  first sample IDs: {list(df.columns[:5])}")
    special = [i for i in df.index if str(i).startswith("N_")]
    p(f"  STAR summary rows (N_*): {special}")
    genes = df.loc[[i for i in df.index if not str(i).startswith("N_")]]
    lib = genes.sum(0)
    p(f"  library size (assigned reads, millions): min={lib.min() / 1e6:.1f}, median={lib.median() / 1e6:.1f}, max={lib.max() / 1e6:.1f}")
    p(f"  all integer: {bool((genes.values == genes.values.round()).all())}; any negative: {bool((genes.values < 0).any())}")


@safe
def excel(path):
    path = Path(path)
    if "proteomics" in path.name.lower():
        p(f"\n--- {path}: skipped (proteomics is not used in this study)")
        return
    p(f"\n--- {path}  ({path.stat().st_size / 1e6:.1f} MB)")
    xl = pd.ExcelFile(path)
    for sh in xl.sheet_names:
        df = xl.parse(sh, nrows=2000)
        p(f"  sheet '{sh}': first rows read {df.shape}; columns ({df.shape[1]}): {list(df.columns[:25])}{' ...' if df.shape[1] > 25 else ''}")


@safe
def gtex():
    section("GTEx v8")
    sa = pd.read_csv(R / "GTEx/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sp = pd.read_csv(R / "GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    p(f"  sample attributes: {sa.shape}; subject phenotypes: {sp.shape}")
    show_cols(sa)
    p(f"  subject phenotype columns: {list(sp.columns)}")
    br = sa[sa["SMTS"] == "Brain"].copy()
    br["SUBJID"] = br["SAMPID"].str.split("-").str[:2].str.join("-")
    p(f"  brain samples in attributes: {len(br)}; with RNA-seq (SMAFRZE=RNASEQ): {(br.get('SMAFRZE') == 'RNASEQ').sum()}")
    p(f"  brain regions (SMTSD): {br['SMTSD'].value_counts().to_dict()}")
    with gzip.open(R / "GTEx/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz", "rt") as f:
        f.readline()
        dims = f.readline().split()
        hdr = f.readline().rstrip("\n").split("\t")
    in_counts = set(hdr[2:])
    brc = br[br["SAMPID"].isin(in_counts)]
    p(f"  counts file: {dims[0]} genes x {dims[1]} samples; brain samples present in counts: {len(brc)}; donors: {brc['SUBJID'].nunique()}")
    m = brc.merge(sp, on="SUBJID", how="left")
    donors = m.drop_duplicates("SUBJID")
    p(f"  Hardy scale (DTHHRDY) among brain donors: {donors['DTHHRDY'].value_counts(dropna=False).sort_index().to_dict()}")
    p(f"  samples per donor: {m.groupby('SUBJID').size().describe().round(1).to_dict()}")
    for c in ["SMRIN", "SMTSISCH", "SMNABTCH", "SMGEBTCH", "SMCENTER", "SMNABTCHT", "SMGEBTCHT"]:
        if c in m.columns:
            if m[c].dtype == object:
                p(f"  {c}: {m[c].nunique()} distinct; top: {m[c].value_counts().head(8).to_dict()}")
            else:
                p(f"  {c}: median {m[c].median():.1f}, range {m[c].min()}-{m[c].max()}, missing {m[c].isna().sum()}")
    for h in sorted(donors["DTHHRDY"].dropna().unique()):
        s = m[m["DTHHRDY"] == h]
        p(f"  Hardy {h:.0f}: donors {s['SUBJID'].nunique()}, samples {len(s)}, median RIN {s['SMRIN'].median():.1f}, "
          f"median ischaemic time {s['SMTSISCH'].median():.0f} min, age groups {s['AGE'].value_counts().to_dict()}")


@safe
def snrna():
    section("ROSMAP single-nucleus RNA-seq: cell annotations")
    for fn in ["cell-annotation.n437.csv", "cell-annotation.full-atlas.csv"]:
        path = R / "synapse/snrnaseq" / fn
        if not path.exists():
            continue
        df = pd.read_csv(path, low_memory=False)
        p(f"\n--- {path}: {df.shape}")
        show_cols(df)
        p(f"  first row: {df.iloc[0].astype(str).tolist()}")
        for c in df.columns:
            nu = df[c].nunique()
            if 1 < nu <= 120:
                p(f"  {c}: {nu} distinct; {df[c].value_counts().head(40).to_dict()}")
            elif nu > 120 and df[c].dtype == object:
                p(f"  {c}: {nu} distinct (e.g. {df[c].iloc[:3].tolist()})")
    big = sorted((R / "synapse/snrnaseq").glob("*.h5Seurat"))
    p(f"\n  h5Seurat files present: {[f'{b.name} ({b.stat().st_size / 1e9:.1f} GB)' for b in big]}")


def main():
    section("Harmonized RNA-seq: raw counts (clean)")
    for f in sorted((R / "synapse/harmonization").glob("*gene_all_counts_matrix_clean.txt")):
        counts_matrix(f)
    section("Harmonized RNA-seq: QC metrics and STAR logs (header only)")
    for f in sorted((R / "synapse/harmonization").glob("*Study_all_metrics_matrix_clean.txt")):
        table(f, sep="\t", design=False)
    for f in sorted((R / "synapse/harmonization").glob("*Star_Log_Merged_clean.txt")):
        table(f, sep="\t", design=False)
    section("Harmonized RNA-seq: metadata, covariates, provenance, gene annotation")
    for f in sorted((R / "synapse/harmonization").glob("*combined_metadata.csv")):
        table(f, sep=",")
    for f in sorted((R / "synapse/harmonization").glob("*Covariates_ages_censored.tsv")):
        table(f, sep="\t")
    for f in sorted((R / "synapse/harmonization").glob("*provenance.csv")):
        table(f, sep=",", design=False)
    table(R / "synapse/harmonization/ROSMAP_BioMart_query_results.tsv", sep="\t", design=False)
    section("Study metadata")
    for d in ["rosmap_meta", "mayo_meta", "msbb_meta"]:
        for f in sorted((R / "synapse" / d).glob("*.csv")):
            table(f, sep=",")
    section("Metabolomics")
    for f in sorted((R / "synapse/rosmap_metab").glob("*.csv")):
        table(f, sep=",", design=False)
    for f in sorted((R / "synapse/rosmap_metab").glob("*.xlsx")):
        excel(f)
    for f in sorted((R / "synapse/batra_bundle").glob("*.xls*")) + sorted((R / "synapse/batra_bundle").glob("*.XLS*")):
        excel(f)
    gtex()
    snrna()
    OUT.write_text(buf.getvalue())
    print(f"\nWritten: {OUT}")


if __name__ == "__main__":
    sys.exit(main())
