#!/usr/bin/env python3
"""03a_gene_mapping.py - map gene identifiers across data sets and report mapping rates.

1. snRNA-seq gene symbols -> Ensembl gene IDs (the identifiers of all bulk data):
   step 1  exact HGNC symbol in the BioMart table of the AMP-AD harmonization (same Ensembl release as the counts);
   step 2  symbols with several Ensembl IDs: keep the ID on a primary chromosome (1-22, X, Y, MT) that is present in
           the bulk counts; if still ambiguous, leave unmapped and report;
   step 3  remaining symbols: MyGene.info (scopes symbol, alias, retired symbols); accepted only if it returns exactly
           one Ensembl ID that is present in the bulk counts.
2. Overlap of Ensembl IDs between GTEx v8 and the AMP-AD harmonized counts (version suffix removed).
3. Annotation of every bulk gene (symbol, biotype, chromosome) for later use.

Outputs: data/genes/symbol_to_ensembl.tsv, data/genes/gene_annotation.tsv
         results/03a_mapping/mapping_summary.csv  (one row per data set and step - for the paper)
         results/03a_mapping/unmapped_symbols.tsv, results/03a_mapping.zip
Needs internet for MyGene (run on the login node). Use --offline to skip step 3.
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd

RES = Path("results/03a_mapping")
OUT = Path("data/genes")
PRIMARY = {str(c) for c in range(1, 23)} | {"X", "Y", "MT"}


def bulk_gene_universe():
    genes = set()
    for d in sorted(Path("data").glob("*__*")):
        f = d / "counts.tsv.gz"
        if f.exists():
            genes |= set(pd.read_csv(f, sep="\t", usecols=[0], keep_default_na=False).iloc[:, 0].astype(str))
    return genes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args()
    RES.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    bm = pd.read_csv("raw/synapse/harmonization/ROSMAP_BioMart_query_results.tsv", sep="\t", dtype=str, keep_default_na=False)
    bm = bm.rename(columns={"ensembl_gene_id": "ensembl", "hgnc_symbol": "symbol", "chromosome_name": "chromosome", "gene_biotype": "biotype"})
    universe = bulk_gene_universe()
    rows = []

    # ---- (3) annotation of bulk genes
    ann = bm.drop_duplicates("ensembl").set_index("ensembl")[["symbol", "biotype", "chromosome", "gene_length"]]
    ann = ann.reindex(sorted(universe))
    ann.index.name = "ensembl"
    ann.to_csv(OUT / "gene_annotation.tsv", sep="\t")
    rows.append(dict(dataset="bulk (all AMP-AD and GTEx sets)", step="Ensembl IDs in counts", n=len(universe)))
    rows.append(dict(dataset="bulk (all AMP-AD and GTEx sets)", step="annotated in BioMart", n=int(ann["biotype"].notna().sum())))

    # ---- (2) GTEx vs AMP-AD overlap
    def ids(prefix):
        s = set()
        for d in Path("data").glob(f"{prefix}__*"):
            f = d / "counts.tsv.gz"
            if f.exists():
                s |= set(pd.read_csv(f, sep="\t", usecols=[0], keep_default_na=False).iloc[:, 0].astype(str))
        return s
    g, amp = ids("GTEx"), ids("ROSMAP") | ids("Mayo") | ids("MSBB")
    rows += [dict(dataset="GTEx v8", step="Ensembl IDs", n=len(g)), dict(dataset="AMP-AD harmonized", step="Ensembl IDs", n=len(amp)),
             dict(dataset="GTEx v8 and AMP-AD", step="shared Ensembl IDs", n=len(g & amp))]

    # ---- (1) snRNA symbols -> Ensembl
    syms = set()
    for f in sorted(Path("data/snrna").glob("pseudobulk__*.tsv.gz")):
        syms |= set(pd.read_csv(f, sep="\t", usecols=[0], keep_default_na=False).iloc[:, 0].astype(str))
    syms = sorted(syms)
    bm_sym = bm[bm["symbol"] != ""]
    by_sym = bm_sym.groupby("symbol")
    mapping, method = {}, {}
    ambiguous = []
    for s_ in syms:
        if s_ not in by_sym.groups:
            continue
        cand = by_sym.get_group(s_)
        ens = cand["ensembl"].unique()
        if len(ens) == 1:
            mapping[s_], method[s_] = ens[0], "BioMart exact (unique)"
            continue
        c2 = cand[cand["chromosome"].isin(PRIMARY) & cand["ensembl"].isin(universe)]["ensembl"].unique()
        if len(c2) == 1:
            mapping[s_], method[s_] = c2[0], "BioMart exact (resolved: primary chromosome, present in counts)"
        else:
            ambiguous.append(s_)
    unmapped = [s_ for s_ in syms if s_ not in mapping and s_ not in ambiguous]
    mygene_n = 0
    if not a.offline and unmapped:
        import mygene
        mg = mygene.MyGeneInfo()
        res = mg.querymany(unmapped, scopes="symbol,alias,retired", fields="ensembl.gene", species="human",
                           as_dataframe=False, returnall=False, verbose=False)
        found = {}
        for r in res:
            if r.get("notfound"):
                continue
            e = r.get("ensembl")
            ens = [x["gene"] for x in (e if isinstance(e, list) else [e])] if e else []
            found.setdefault(r["query"], set()).update(ens)
        for s_, ens in found.items():
            ens = {x for x in ens if x in universe}
            if len(ens) == 1:
                mapping[s_], method[s_] = ens.pop(), "MyGene (symbol/alias/retired; unique, present in counts)"
                mygene_n += 1
    # a mapped Ensembl ID must be used by one symbol only; otherwise drop all symbols sharing it
    m = pd.Series(mapping)
    dup_ids = m[m.duplicated(keep=False)]
    for s_ in dup_ids.index:
        mapping.pop(s_); method[s_] = "dropped: Ensembl ID shared by several symbols"
    tab = pd.DataFrame({"symbol": syms})
    tab["ensembl"] = tab["symbol"].map(mapping)
    tab["method"] = tab["symbol"].map(lambda x: method.get(x, "ambiguous (several IDs)" if x in ambiguous else "not found"))
    tab["in_bulk_counts"] = tab["ensembl"].isin(universe)
    tab.to_csv(OUT / "symbol_to_ensembl.tsv", sep="\t", index=False)
    tab[tab["ensembl"].isna()].to_csv(RES / "unmapped_symbols.tsv", sep="\t", index=False)
    n = len(syms)
    for k, v in tab["method"].value_counts().items():
        rows.append(dict(dataset="snRNA-seq ROSMAP (gene symbols)", step=k, n=int(v)))
    rows += [dict(dataset="snRNA-seq ROSMAP (gene symbols)", step="total symbols", n=n),
             dict(dataset="snRNA-seq ROSMAP (gene symbols)", step="mapped to an Ensembl ID present in bulk counts",
                  n=int(tab["in_bulk_counts"].sum()))]
    summ = pd.DataFrame(rows)
    tot = {"snRNA-seq ROSMAP (gene symbols)": n, "bulk (all AMP-AD and GTEx sets)": len(universe)}
    summ["percent_of_dataset"] = [round(100 * r.n / tot[r.dataset], 2) if r.dataset in tot else None for r in summ.itertuples()]
    summ.to_csv(RES / "mapping_summary.csv", index=False)
    print(summ.to_string(index=False))
    print(f"\nMyGene added {mygene_n} symbols" + (" (skipped: --offline)" if a.offline else ""))
    z = shutil.make_archive(str(RES), "zip", root_dir=RES)
    print(f"ZIP for upload: {z}")


if __name__ == "__main__":
    main()
