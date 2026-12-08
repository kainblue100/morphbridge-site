#!/usr/bin/env python3
"""Freeze scClassify labels for all xenium_multi samples using LUAD reference."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestCentroid

REF = Path("/mnt/storage/bzhang/breast-3d/data/luad_ref")
ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_multi")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/scclassify_labels")
CT_COL = "Cell_subtype.unimodel"
SEED = 0

# Map fine LUAD subtypes → coarse panels used for pairing / metrics
COARSE = {
    "Tumor": ["tS1", "tS2", "tS3", "EPCs"],
    "Fibroblast": [
        "COL13A1+ matrix FBs", "COL14A1+ matrix FBs", "Myofibroblasts",
        "Smooth muscle cells", "Pericytes",
    ],
    "Endothelial": ["Stalk-like ECs", "Tip-like ECs", "Tumor ECs", "Lymphatic ECs"],
    "T cell": [
        "CD4+ Th", "Naive CD4+ T", "Treg", "Exhausted Tfh",
        "Cytotoxic CD8+ T", "CD8 low T", "Naive CD8+ T", "Exhausted CD8+ T",
        "CD8+/CD4+ Mixed Th",
    ],
    "B cell": [
        "Follicular B cells", "MALT B cells", "GC B cells in the DZ",
        "GC B cells in the LZ", "Plasma",
    ],
    "Myeloid": [
        "Alveolar Mac", "Pleural Mac", "mo-Mac", "Monocytes",
        "Activated DCs", "CD141+ DCs", "CD163+CD14+ DCs", "CD1c+ DCs",
        "CD207+CD1a+ LCs", "pDCs",
    ],
    "Mast": ["MAST"],
    "NK": ["NK"],
}


def build_coarse_map(types):
    inv = {}
    for coarse, fines in COARSE.items():
        for f in fines:
            inv[f] = coarse
    # any unseen fine type → other
    for t in types:
        inv.setdefault(t, "Other")
    return inv


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("loading reference...", flush=True)
    # matrix is genes x cells in file; transpose to cells x genes
    m = pd.read_csv(REF / "cell_matrix_sce_8LUADs.csv.gz", index_col=0)
    m = m.T
    m.index = [str(i).strip('"') for i in m.index]
    ann = pd.read_csv(REF / "cell_annotation_sce_8LUADs.csv", index_col=0)
    ct = ann[CT_COL].astype(str)
    common = sorted(set(m.index) & set(ct.index))
    m = m.loc[common]
    ct = ct.loc[common]
    print("ref cells", m.shape, "types", ct.nunique(), flush=True)

    samples = sorted(p for p in ROOT.iterdir() if (p / "expr.npy").exists())
    panel = sorted(set.intersection(*[set((p / "genes.txt").read_text().splitlines()) for p in samples]))
    genes_ref = list(m.columns)
    # strip possible quotes
    genes_ref = [str(g).strip('"') for g in genes_ref]
    m.columns = genes_ref
    common_genes = [g for g in panel if g in set(genes_ref)]
    print("overlap genes", len(common_genes), "/", len(panel), flush=True)
    m = m[common_genes]

    rng = np.random.RandomState(SEED)
    cell_types = np.unique(ct.values)
    keep = []
    for t in cell_types:
        ids = np.where(ct.values == t)[0]
        if len(ids) < 5:
            continue
        if len(ids) > 400:
            ids = rng.choice(ids, 400, replace=False)
        keep.append(ids)
    keep = np.sort(np.concatenate(keep))
    X_ref = np.nan_to_num(m.values[keep].astype(np.float32))
    y_ref = ct.values[keep]
    mu = X_ref.mean(0, keepdims=True)
    sd = X_ref.std(0, keepdims=True) + 1e-8
    Xz = (X_ref - mu) / sd

    clf = NearestCentroid()
    clf.fit(Xz, y_ref)
    print("classifier fitted", Xz.shape, "kept_types", len(np.unique(y_ref)), flush=True)

    coarse_map = build_coarse_map(cell_types)
    summary = {
        "method": "NearestCentroid on LUAD Zenodo 10588937; coarse map for pairing",
        "n_ref_train": int(len(keep)),
        "n_fine_types": int(len(cell_types)),
        "n_overlap_genes": int(len(common_genes)),
        "common_genes": common_genes,
        "coarse_map": coarse_map,
        "samples": {},
    }
    np.save(OUT / "ref_mu.npy", mu.astype(np.float32))
    np.save(OUT / "ref_sd.npy", sd.astype(np.float32))
    (OUT / "common_genes.txt").write_text("\n".join(common_genes))

    for p in samples:
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        gi = {g: i for i, g in enumerate(genes)}
        Xq = np.nan_to_num(expr[:, [gi[g] for g in common_genes]])
        Xqz = (Xq - mu) / sd
        fine = clf.predict(Xqz)
        coarse = np.array([coarse_map.get(t, "Other") for t in fine], dtype=object)
        np.save(p / "type_fine_scclassify.npy", fine)
        np.save(p / "type_coarse_scclassify.npy", coarse)
        # also central copy
        d = OUT / p.name
        d.mkdir(exist_ok=True)
        np.save(d / "type_fine.npy", fine)
        np.save(d / "type_coarse.npy", coarse)
        counts = {t: int((coarse == t).sum()) for t in sorted(set(coarse))}
        summary["samples"][p.name] = {"n": int(len(coarse)), "coarse_counts": counts}
        print(p.name, counts, flush=True)

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_ANNOT", flush=True)


if __name__ == "__main__":
    main()
