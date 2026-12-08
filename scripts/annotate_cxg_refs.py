#!/usr/bin/env python3
"""Annotate all xenium_multi cells with CELLxGENE LUAD + HLCA references."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import scanpy as sc
from sklearn.neighbors import NearestCentroid

ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_multi")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/cxg_labels")
LUAD = Path("/mnt/storage/bzhang/CELLxGENE_LUAD_histologic_subtypes_229e74ee.h5ad")
HLCA = Path("/mnt/storage/bzhang/CELLxGENE_HLCA_core_688185ad.h5ad")
SEED = 0
PER_TYPE = 500

# Fine → coarse for pairing / image head
LUAD_COARSE = {
    "Epithelial": "Epithelial",
    "T.CD4": "T cell",
    "T.CD8": "T cell",
    "Treg": "T cell",
    "Tgd": "T cell",
    "Lymphoid.Prolif": "T cell",
    "B": "B cell",
    "Plasma": "B cell",
    "Mac.Infiltrated": "Myeloid",
    "Mon": "Myeloid",
    "cDC": "Myeloid",
    "pDC": "Myeloid",
    "Myeloid.Prolif": "Myeloid",
    "Mast": "Mast",
    "NK-like": "NK",
    "ILC": "NK",
    "Fibroblast": "Fibroblast",
    "Pericyte": "Fibroblast",
    "Endothelial": "Endothelial",
}

HLCA_COARSE = {
    "AT1": "Alveolar epi",
    "AT2": "Alveolar epi",
    "AT2 proliferating": "Alveolar epi",
    "Secretory": "Secretory",
    "Multiciliated lineage": "Ciliated",
    "Basal": "Basal",
    "Rare": "Epithelial other",
    "Ionocyte": "Epithelial other",
    "Tuft": "Epithelial other",
    "Neuroendocrine": "Epithelial other",
    "T cell lineage": "T cell",
    "B cell lineage": "B cell",
    "Innate lymphoid cell NK": "NK",
    "Macrophages": "Myeloid",
    "Monocytes": "Myeloid",
    "Dendritic cells": "Myeloid",
    "Mast cells": "Mast",
    "Fibroblasts": "Fibroblast",
    "Myofibroblasts": "Fibroblast",
    "Smooth muscle": "Fibroblast",
    "Pericytes": "Fibroblast",
    "Mesothelium": "Fibroblast",
    "EC arterial": "Endothelial",
    "EC capillary": "Endothelial",
    "EC venous": "Endothelial",
    "Lymphatic EC": "Endothelial",
    "EC aerocyte capillary": "Endothelial",
}


def panel_genes():
    samples = sorted(p for p in ROOT.iterdir() if (p / "expr.npy").exists())
    genes = sorted(set.intersection(*[set((p / "genes.txt").read_text().splitlines()) for p in samples]))
    return samples, genes


def gene_names(ad):
    if "feature_name" in ad.var.columns:
        return ad.var["feature_name"].astype(str).tolist()
    return ad.var_names.astype(str).tolist()


def to_dense(x):
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray(), dtype=np.float32)
    return np.asarray(x, dtype=np.float32)


def fit_ref(path, label_col, panel, per_type=PER_TYPE):
    print(f"loading {path.name} ...", flush=True)
    ad = sc.read_h5ad(path, backed="r")
    names = gene_names(ad)
    name_to_i = {g: i for i, g in enumerate(names)}
    common = [g for g in panel if g in name_to_i]
    print(f"  shape {ad.shape} overlap {len(common)}/{len(panel)} label={label_col}", flush=True)
    y_all = ad.obs[label_col].astype(str).to_numpy()
    # drop None/nan
    ok = np.array([t not in ("None", "nan", "NA", "") for t in y_all])
    types = [t for t in np.unique(y_all[ok]) if (y_all[ok] == t).sum() >= 20]
    rng = np.random.RandomState(SEED)
    keep = []
    for t in types:
        ids = np.flatnonzero((y_all == t) & ok)
        if len(ids) > per_type:
            ids = rng.choice(ids, per_type, replace=False)
        keep.append(ids)
    keep = np.sort(np.concatenate(keep))
    print(f"  subsample {len(keep)} cells / {len(types)} types", flush=True)
    cols = [name_to_i[g] for g in common]
    # backed fancy index: take rows then columns
    X = to_dense(ad[keep, cols].X)
    X = np.log1p(X) if X.max() > 50 else X
    y = y_all[keep]
    mu = X.mean(0, keepdims=True)
    sd = X.std(0, keepdims=True) + 1e-8
    clf = NearestCentroid()
    clf.fit((X - mu) / sd, y)
    ad.file.close()
    return {"clf": clf, "mu": mu.astype(np.float32), "sd": sd.astype(np.float32), "genes": common, "types": types}


def predict_sample(pack, expr, genes):
    gi = {g: i for i, g in enumerate(genes)}
    X = expr[:, [gi[g] for g in pack["genes"]]].astype(np.float32)
    X = np.nan_to_num(X)
    # xenium expr already log1p in cache
    Xz = (X - pack["mu"]) / pack["sd"]
    return pack["clf"].predict(Xz)


def map_coarse(fine, mapping):
    return np.array([mapping.get(t, "Other") for t in fine], dtype=object)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples, panel = panel_genes()
    print("samples", len(samples), "panel", len(panel), flush=True)

    luad = fit_ref(LUAD, "author_cell_type_level_1", panel)
    hlca = fit_ref(HLCA, "ann_level_3", panel)

    summary = {
        "luad_file": str(LUAD),
        "hlca_file": str(HLCA),
        "luad_label_col": "author_cell_type_level_1",
        "hlca_label_col": "ann_level_3",
        "luad_overlap_genes": len(luad["genes"]),
        "hlca_overlap_genes": len(hlca["genes"]),
        "luad_types": luad["types"],
        "hlca_types": hlca["types"],
        "samples": {},
    }

    for p in samples:
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        fine_l = predict_sample(luad, expr, genes)
        fine_h = predict_sample(hlca, expr, genes)
        coarse_l = map_coarse(fine_l, LUAD_COARSE)
        coarse_h = map_coarse(fine_h, HLCA_COARSE)
        np.save(p / "type_fine_luad_cxg.npy", fine_l)
        np.save(p / "type_coarse_luad_cxg.npy", coarse_l)
        np.save(p / "type_fine_hlca_cxg.npy", fine_h)
        np.save(p / "type_coarse_hlca_cxg.npy", coarse_h)
        d = OUT / p.name
        d.mkdir(exist_ok=True)
        np.save(d / "type_fine_luad.npy", fine_l)
        np.save(d / "type_coarse_luad.npy", coarse_l)
        np.save(d / "type_fine_hlca.npy", fine_h)
        np.save(d / "type_coarse_hlca.npy", coarse_h)
        cl = {t: int((coarse_l == t).sum()) for t in sorted(set(coarse_l))}
        ch = {t: int((coarse_h == t).sum()) for t in sorted(set(coarse_h))}
        summary["samples"][p.name] = {"luad_coarse": cl, "hlca_coarse": ch, "n": int(len(expr))}
        print(p.name, "LUAD", cl, flush=True)
        print(p.name, "HLCA", ch, flush=True)

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_CXG_ANNOT", flush=True)


if __name__ == "__main__":
    main()
