#!/usr/bin/env python3
"""02_snrna_pseudobulk.py - single-nucleus data (ROSMAP DLPFC, 437 individuals) -> pseudobulk counts and proportions.

For every *.h5Seurat object:
  * the raw count matrix is read directly from HDF5 (no Seurat load), in column chunks;
  * correctness check: per-cell totals rebuilt from the matrix must equal Seurat's stored nCount_RNA exactly
    (if nCount_RNA is stored); otherwise the job stops;
  * counts are summed per individual x cell type (cell type from cell-annotation.n437.csv, column 'cell.type';
    the vascular niche is also summed as one group 'Vascular niche').
Also:
  * measured cell-type proportions per individual (all 437 individuals, from the annotation file alone);
  * reliability curve for the minimum number of cells per pseudobulk profile: for individuals with many cells, two
    disjoint random subsets of n cells are summed and the correlation of their log-CPM profiles is recorded, for a grid
    of n; the minimum n is chosen later from this curve (protocol 5.5).

Outputs: data/snrna/pseudobulk__<cell type>.tsv.gz  (genes x individuals; gene symbols as stored in the objects;
         read with keep_default_na=False so that symbols such as 'NA' are not turned into missing values)
         data/snrna/cells_per_group.tsv, data/snrna/proportions.tsv
         results/02_snrna/  (report, tables)  and  results/02_snrna.zip
Run from ~/pmbrain:  python code/02_snrna_pseudobulk.py      (uses all allocated cores)
"""
import os
import re
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

SN = Path("raw/synapse/snrnaseq")
OUTD = Path("data/snrna")
RES = Path("results/02_snrna")
ANN = SN / "cell-annotation.n437.csv"
CHUNK = 20000
GRID = [5, 10, 20, 30, 50, 75, 100, 150, 200, 300]
REL_INDIVIDUALS = 40
SEED = 20261013
VASC = {"Endothelial", "Pericytes", "Fibroblast", "SMC"}


def log(msg, fh=None):
    line = f"{time.strftime('%H:%M:%S')} {msg}"
    print(line, flush=True)
    if fh:
        fh.write(line + "\n"); fh.flush()


def _decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def describe(h5, path="/", depth=0, out=None, max_depth=4):
    out = [] if out is None else out
    if depth > max_depth:
        return out
    for k in h5[path].keys():
        obj = h5[path][k]
        p = f"{path.rstrip('/')}/{k}"
        if isinstance(obj, h5py.Dataset):
            out.append(f"{'  ' * depth}{p}  dataset shape={obj.shape} dtype={obj.dtype}")
        else:
            attrs = {a: (obj.attrs[a].tolist() if hasattr(obj.attrs[a], 'tolist') else obj.attrs[a]) for a in obj.attrs}
            out.append(f"{'  ' * depth}{p}/  group attrs={attrs}")
            describe(h5, p, depth + 1, out, max_depth)
    return out


def find_counts(h5):
    for cand in ["assays/RNA/counts", "assays/RNA/layers/counts", "assays/RNA/data"]:
        if cand in h5 and isinstance(h5[cand], h5py.Group) and {"data", "indices", "indptr"} <= set(h5[cand].keys()):
            return cand
    raise RuntimeError("no sparse count matrix found under assays/RNA (see structure in the report)")


def features(h5, counts_path):
    for cand in ["assays/RNA/features", counts_path + "/features", "assays/RNA/meta.features/_index"]:
        if cand in h5 and isinstance(h5[cand], h5py.Dataset):
            return _decode(h5[cand][:])
    raise RuntimeError("feature names not found")


def cell_names(h5):
    for cand in ["cell.names", "meta.data/_index"]:
        if cand in h5 and isinstance(h5[cand], h5py.Dataset):
            return _decode(h5[cand][:])
    raise RuntimeError("cell names not found")


def stored_ncount(h5):
    for cand in ["meta.data/nCount_RNA"]:
        if cand in h5 and isinstance(h5[cand], h5py.Dataset):
            return np.asarray(h5[cand][:], float)
    return None


def process_file(fpath, ann_path, outdir, resdir):
    """Returns per-file summary dict; writes partial pseudobulk matrices per cell type for this object."""
    name = Path(fpath).name.replace(".h5Seurat", "")
    flog = open(Path(resdir) / f"log__{name}.txt", "w")
    t0 = time.time()
    ann = pd.read_csv(ann_path, usecols=["cell", "cell.type", "individualID"], dtype=str).set_index("cell")
    with h5py.File(fpath, "r") as h5:
        (Path(resdir) / f"structure__{name}.txt").write_text("\n".join(describe(h5)))
        cp = find_counts(h5)
        g = h5[cp]
        dims = g.attrs.get("dims")
        feats = features(h5, cp)
        cells = cell_names(h5)
        indptr = g["indptr"][:]
        ncol = len(indptr) - 1
        if ncol == len(cells):
            orient = "genes x cells (CSC)"
            n_genes = len(feats)
        elif ncol == len(feats):
            raise RuntimeError("matrix stored cells x genes; not handled - send the structure file")
        else:
            raise RuntimeError(f"cannot orient matrix: {ncol} columns, {len(cells)} cells, {len(feats)} features")
        log(f"[{name}] {cp}: {orient}; {n_genes} genes x {len(cells)} cells; dims attr={None if dims is None else list(dims)}", flog)
        nct = stored_ncount(h5)
        # map cells to groups
        a = ann.reindex(cells)
        known = a["cell.type"].notna().values
        log(f"[{name}] cells in annotation: {known.sum()} / {len(cells)}", flog)
        types = a["cell.type"].fillna("__unannotated__").values
        inds = a["individualID"].fillna("__unannotated__").values
        group_keys = pd.Series(list(zip(types, inds)))
        codes, uniq = pd.factorize(group_keys)
        n_groups = len(uniq)
        acc = np.zeros((n_genes, n_groups), dtype=np.float64)
        rebuilt = np.zeros(len(cells))
        # reliability: choose, per cell type, up to REL_INDIVIDUALS individuals with >= 2 x max(GRID) cells; their columns
        # are collected from the chunks already in memory (no extra reads)
        rng = np.random.default_rng(SEED)
        a2 = pd.DataFrame({"type": types, "ind": inds, "col": np.arange(len(cells))})
        a2 = a2[a2["type"] != "__unannotated__"]
        rel_sel = {}
        for ct, sub in a2.groupby("type"):
            sizes = sub.groupby("ind").size()
            eligible = sizes[sizes >= 2 * min(GRID)].index.values          # random individuals, not the largest ones
            for indv in rng.permutation(eligible)[:REL_INDIVIDUALS]:
                rel_sel[(ct, indv)] = np.sort(sub.loc[sub["ind"] == indv, "col"].values)
        col_owner = {}
        for key, cols in rel_sel.items():
            for c in cols:
                col_owner[c] = key
        rel_cols = {key: [] for key in rel_sel}
        data_ds, idx_ds = g["data"], g["indices"]
        for start in range(0, ncol, CHUNK):
            stop = min(start + CHUNK, ncol)
            lo, hi = indptr[start], indptr[stop]
            block = sp.csc_matrix((data_ds[lo:hi], idx_ds[lo:hi], indptr[start:stop + 1] - lo), shape=(n_genes, stop - start))
            rebuilt[start:stop] = np.asarray(block.sum(axis=0)).ravel()
            ind = sp.csr_matrix((np.ones(stop - start), (np.arange(stop - start), codes[start:stop])), shape=(stop - start, n_groups))
            acc += (block @ ind).toarray()
            local = [c for c in range(start, stop) if c in col_owner]
            if local:
                sub_block = block[:, [c - start for c in local]]
                for j, c in enumerate(local):
                    rel_cols[col_owner[c]].append(sub_block[:, j])
        if nct is not None:
            diff = np.max(np.abs(rebuilt - nct))
            log(f"[{name}] CHECK rebuilt per-cell totals vs stored nCount_RNA: max abs difference {diff:.6g}", flog)
            if diff > 1e-6:
                raise RuntimeError(f"count reconstruction check FAILED for {name} (max difference {diff})")
        else:
            log(f"[{name}] CHECK skipped: nCount_RNA not stored", flog)
        if not np.allclose(acc.sum(), rebuilt.sum()):
            raise RuntimeError("aggregation check failed: grouped total != total counts")
        # gene set per cell type from the aggregate of ALL individuals (CPM >= 1, the edgeR convention): independent of
        # the individual and of the two subsets, so the split-half correlation is unbiased
        keep_ct = {}
        for ct in set(k[0] for k in uniq):
            cols = [i for i, k in enumerate(uniq) if k[0] == ct]
            tot = acc[:, cols].sum(axis=1)
            keep_ct[ct] = tot / max(tot.sum(), 1) * 1e6 >= 1.0
        rel = []
        for (ct, indv), parts_ in rel_cols.items():
            m = sp.hstack(parts_).tocsc()
            keep = keep_ct[ct]
            for n in GRID:
                if m.shape[1] < 2 * n:                                       # each n uses individuals with >= 2n cells
                    continue
                perm = rng.permutation(m.shape[1])
                p1 = np.asarray(m[:, perm[:n]].sum(axis=1)).ravel()
                p2 = np.asarray(m[:, perm[n:2 * n]].sum(axis=1)).ravel()
                l1 = np.log2(p1[keep] / max(p1.sum(), 1) * 1e6 + 1)
                l2 = np.log2(p2[keep] / max(p2.sum(), 1) * 1e6 + 1)
                rel.append(dict(object=name, cell_type=ct, individual=indv, n_cells=n, r=float(np.corrcoef(l1, l2)[0, 1])))
    # partial matrices for this object, returned in memory (genes may differ between objects)
    partial = {}
    summ = []
    for ct in sorted(set(k[0] for k in uniq)):
        if ct == "__unannotated__":
            continue
        sel = [i for i, k in enumerate(uniq) if k[0] == ct and k[1] != "__unannotated__"]
        partial[ct] = (list(feats), [uniq[i][1] for i in sel], acc[:, sel].astype(np.int64))
        summ.append(dict(object=name, cell_type=ct, individuals=len(sel)))
    cpg = pd.DataFrame({"cell_type": [k[0] for k in uniq], "individual": [k[1] for k in uniq],
                        "n_cells": np.bincount(codes, minlength=n_groups)})
    cpg.insert(0, "object", name)
    log(f"[{name}] done in {(time.time() - t0) / 60:.1f} min", flog)
    flog.close()
    return dict(name=name, summary=summ, cells=cpg, rel=rel, partial=partial)


def main():
    OUTD.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    rep = open(RES / "report.txt", "w")
    files = sorted(SN.glob("*.h5Seurat"))
    log(f"objects: {[f.name for f in files]}", rep)
    if len(files) != 7:
        log("WARNING: expected 7 objects", rep)
    # measured proportions from the annotation alone (all 437 individuals)
    ann = pd.read_csv(ANN, usecols=["cell", "grouping.by", "cell.type", "individualID"], dtype=str)
    prop_major = pd.crosstab(ann["individualID"], ann["grouping.by"], normalize="index")
    prop_fine = pd.crosstab(ann["individualID"], ann["cell.type"], normalize="index")
    counts_major = pd.crosstab(ann["individualID"], ann["grouping.by"])
    prop_major.to_csv(OUTD / "proportions_major.tsv", sep="\t")
    prop_fine.to_csv(OUTD / "proportions_fine.tsv", sep="\t")
    counts_major.to_csv(RES / "cells_per_individual_major.tsv", sep="\t")
    log(f"proportions: {prop_major.shape[0]} individuals; major types {list(prop_major.columns)}", rep)
    log("cells per individual (major types): " + counts_major.describe().loc[["min", "25%", "50%", "mean"]].round(0).to_string().replace("\n", " | "), rep)
    workers = min(len(files), int(os.environ.get("SLURM_CPUS_ON_NODE", os.cpu_count() or 1)))
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(process_file, str(f), str(ANN), str(OUTD), str(RES)): f.name for f in files}
        for fu, nm in futs.items():
            try:
                results.append(fu.result())
                log(f"finished {nm}", rep)
            except Exception as e:  # noqa: BLE001
                log(f"!! {nm} FAILED: {type(e).__name__}: {e}", rep)
                rep.close()
                pack()
                sys.exit(1)
    # merge partial matrices per cell type across objects, in memory, on the union of genes and individuals
    def merge(parts):
        genes = sorted(set(g for gl, _, _ in parts for g in gl))
        inds = sorted(set(i for _, il, _ in parts for i in il))
        gi = {g: k for k, g in enumerate(genes)}
        ii = {i: k for k, i in enumerate(inds)}
        out = np.zeros((len(genes), len(inds)), dtype=np.int64)
        for gl, il, mat in parts:
            rows = np.array([gi[g] for g in gl])
            cols = np.array([ii[i] for i in il])
            out[np.ix_(rows, cols)] += mat
        total_parts = sum(int(m.sum()) for _, _, m in parts)
        if int(out.sum()) != total_parts:
            raise RuntimeError("merge check failed: merged total differs from the sum of parts")
        return pd.DataFrame(out, index=pd.Index(genes, name="gene"), columns=inds)

    by_ct = {}
    for r in results:
        for ct, part in r["partial"].items():
            by_ct.setdefault(ct, []).append((r["name"], part))
    merged = {}
    for ct, items in sorted(by_ct.items()):
        m = merge([p for _, p in items])
        merged[ct] = m
        fn = re.sub(r"[^A-Za-z0-9]+", "_", ct)
        m.to_csv(OUTD / f"pseudobulk__{fn}.tsv.gz", sep="\t", compression="gzip")
        log(f"pseudobulk {fn}: {m.shape[0]} genes x {m.shape[1]} individuals; from {[n for n, _ in items]}", rep)
    vparts = [(list(merged[c].index), list(merged[c].columns), merged[c].values) for c in sorted(VASC) if c in merged]
    if vparts:
        v = merge(vparts)
        v.to_csv(OUTD / "pseudobulk__Vascular_niche.tsv.gz", sep="\t", compression="gzip")
        log(f"pseudobulk Vascular_niche: {v.shape[0]} genes x {v.shape[1]} individuals; from {[c for c in sorted(VASC) if c in merged]}", rep)
    cells = pd.concat([r["cells"] for r in results])
    cells.to_csv(OUTD / "cells_per_group.tsv", sep="\t", index=False)
    cells.to_csv(RES / "cells_per_group.tsv", sep="\t", index=False)
    rel = pd.DataFrame([x for r in results for x in r["rel"]])
    rel.to_csv(RES / "reliability_curve_raw.tsv", sep="\t", index=False)
    if len(rel):
        curve = rel.groupby(["cell_type", "n_cells"])["r"].agg(["median", "count", lambda x: np.percentile(x, 10)]).reset_index()
        # note: n_individuals falls with n because only individuals with >= 2n cells contribute
        curve.columns = ["cell_type", "n_cells", "median_r", "n_individuals", "p10_r"]
        curve.to_csv(RES / "reliability_curve.tsv", sep="\t", index=False)
        log("reliability curve (median split-half r of pseudobulk log-CPM):\n" + curve.pivot(index="n_cells", columns="cell_type", values="median_r").round(3).to_string(), rep)
    rep.close()
    pack()


def pack():
    z = shutil.make_archive(str(RES), "zip", root_dir=RES)
    print(f"\nZIP for upload: {z}")


if __name__ == "__main__":
    main()
