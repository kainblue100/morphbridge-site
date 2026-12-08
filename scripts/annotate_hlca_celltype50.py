#!/usr/bin/env python3
"""Attach HLCA cell_type (~50-class) fine labels to HEX-SIFT packs."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import scanpy as sc
from sklearn.neighbors import NearestCentroid

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
HLCA = Path("/mnt/storage/bzhang/CELLxGENE_HLCA_core_688185ad.h5ad")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/cxg_hlca_celltype50")
SEED = 0
PER_TYPE = 300
BAD = {"None", "nan", "NA", "", "Unknown", "unknown", "NaN"}


def gene_names(ad):
    if "feature_name" in ad.var.columns:
        return ad.var["feature_name"].astype(str).tolist()
    return ad.var_names.astype(str).tolist()


def to_dense(x):
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray(), np.float32)
    return np.asarray(x, np.float32)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples = sorted(p for p in ROOT.iterdir() if p.is_dir() and (p / "expr.npy").exists())
    panel = (samples[0] / "genes.txt").read_text().splitlines()
    print("samples", len(samples), "panel", len(panel), flush=True)

    ad = sc.read_h5ad(HLCA, backed="r")
    label_col = "cell_type" if "cell_type" in ad.obs.columns else "ann_finest_level"
    names = gene_names(ad)
    name_to_i = {g: i for i, g in enumerate(names)}
    common = [g for g in panel if g in name_to_i]
    y_all = ad.obs[label_col].astype(str).to_numpy()
    ok = np.array([t not in BAD for t in y_all])
    types = [t for t in np.unique(y_all[ok]) if (y_all[ok] == t).sum() >= 20]
    print("label", label_col, "n_types", len(types), "overlap", len(common), flush=True)
    rng = np.random.RandomState(SEED)
    keep = []
    for t in types:
        ids = np.flatnonzero((y_all == t) & ok)
        if len(ids) > PER_TYPE:
            ids = rng.choice(ids, PER_TYPE, replace=False)
        keep.append(ids)
    keep = np.sort(np.concatenate(keep))
    X = to_dense(ad[keep, [name_to_i[g] for g in common]].X)
    if X.max() > 50:
        X = np.log1p(X)
    mu = X.mean(0, keepdims=True).astype(np.float32)
    sd = (X.std(0, keepdims=True) + 1e-8).astype(np.float32)
    clf = NearestCentroid().fit((X - mu) / sd, y_all[keep])
    ad.file.close()

    summary = {"label_col": label_col, "n_types": len(types), "types": types, "overlap": len(common), "samples": {}}
    for p in samples:
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        gi = {g: i for i, g in enumerate(genes)}
        Xq = np.nan_to_num(expr[:, [gi[g] for g in common]].astype(np.float32))
        fine = clf.predict((Xq - mu) / sd)
        np.save(p / "type_fine_hlca_celltype.npy", fine)
        # keep a coarse map for pairing
        counts = {t: int((fine == t).sum()) for t in sorted(set(fine))}
        summary["samples"][p.name] = {"n": int(len(fine)), "n_types_present": len(counts), "top": dict(list(counts.items())[:12])}
        print(p.name, "types", len(counts), flush=True)

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_HLCA_CELLTYPE50", flush=True)


if __name__ == "__main__":
    main()
