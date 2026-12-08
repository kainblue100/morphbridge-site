#!/usr/bin/env python3
"""Annotate HEX-SIFT xenium packs with all 5 CELLxGENE reference h5ads.

Writes per-ref fine/coarse labels into each sample folder:
  type_fine_<tag>.npy / type_coarse_<tag>.npy
Also mirrors type_*_luad_cxg.npy for the LUAD tag (compat with e2e).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import scanpy as sc
from sklearn.neighbors import NearestCentroid

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
OUT = Path(os.environ.get("ANNOT_OUT", "/mnt/storage/bzhang/morphgate/results/cellfield/cxg_all5_labels"))
SEED = 0
PER_TYPE = int(os.environ.get("PER_TYPE", "400"))

# tag -> (path, preferred label columns in priority order, coarse map or None)
REFS = {
    "luad": (
        Path("/mnt/storage/bzhang/CELLxGENE_LUAD_histologic_subtypes_229e74ee.h5ad"),
        ["author_cell_type_level_1", "cell_type"],
        {
            "Epithelial": "Epithelial", "T.CD4": "T cell", "T.CD8": "T cell", "Treg": "T cell",
            "Tgd": "T cell", "Lymphoid.Prolif": "T cell", "B": "B cell", "Plasma": "B cell",
            "Mac.Infiltrated": "Myeloid", "Mon": "Myeloid", "cDC": "Myeloid", "pDC": "Myeloid",
            "Myeloid.Prolif": "Myeloid", "Mast": "Mast", "NK-like": "NK", "ILC": "NK",
            "Fibroblast": "Fibroblast", "Pericyte": "Fibroblast", "Endothelial": "Endothelial",
        },
    ),
    "hlca_core": (
        Path("/mnt/storage/bzhang/CELLxGENE_HLCA_core_688185ad.h5ad"),
        ["ann_level_3", "ann_level_2", "cell_type"],
        {
            "AT1": "Alveolar epi", "AT2": "Alveolar epi", "AT2 proliferating": "Alveolar epi",
            "Secretory": "Secretory", "Multiciliated lineage": "Ciliated", "Basal": "Basal",
            "Rare": "Epithelial other", "Ionocyte": "Epithelial other", "Tuft": "Epithelial other",
            "Neuroendocrine": "Epithelial other", "T cell lineage": "T cell", "B cell lineage": "B cell",
            "Innate lymphoid cell NK": "NK", "Macrophages": "Myeloid", "Monocytes": "Myeloid",
            "Dendritic cells": "Myeloid", "Mast cells": "Mast", "Fibroblasts": "Fibroblast",
            "Myofibroblasts": "Fibroblast", "Smooth muscle": "Fibroblast", "Pericytes": "Fibroblast",
            "Mesothelium": "Fibroblast", "EC arterial": "Endothelial", "EC capillary": "Endothelial",
            "EC venous": "Endothelial", "Lymphatic EC": "Endothelial",
            "EC aerocyte capillary": "Endothelial",
        },
    ),
    "hlca_full": (
        Path("/mnt/storage/bzhang/CELLxGENE_HLCA_full_5f863718.h5ad"),
        ["ann_level_3", "ann_level_2", "cell_type"],
        None,  # reuse hlca_core map at runtime
    ),
    "luca_core": (
        Path("/mnt/storage/bzhang/CELLxGENE_LuCA_core_46e0287b.h5ad"),
        ["ann_coarse", "cell_type_major", "ann_fine", "cell_type"],
        {
            "Macrophage/Monocyte": "Myeloid", "T cell": "T cell", "Epithelial cell": "Epithelial",
            "NK cell": "NK", "B cell": "B cell", "Endothelial cell": "Endothelial",
            "cDC": "Myeloid", "Plasma cell": "B cell", "Stromal": "Fibroblast",
            "Mast cell": "Mast", "Neutrophils": "Myeloid", "pDC": "Myeloid",
        },
    ),
    "luca_ext": (
        Path("/mnt/storage/bzhang/CELLxGENE_LuCA_extended_5b319723.h5ad"),
        ["ann_coarse", "cell_type_major", "ann_fine", "cell_type"],
        {
            "Macrophage/Monocyte": "Myeloid", "T cell": "T cell", "Epithelial cell": "Epithelial",
            "NK cell": "NK", "B cell": "B cell", "Endothelial cell": "Endothelial",
            "cDC": "Myeloid", "Plasma cell": "B cell", "Stromal": "Fibroblast",
            "Mast cell": "Mast", "Neutrophils": "Myeloid", "pDC": "Myeloid",
        },
    ),
}


def gene_names(ad):
    if "feature_name" in ad.var.columns:
        return ad.var["feature_name"].astype(str).tolist()
    return ad.var_names.astype(str).tolist()


def to_dense(x):
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray(), dtype=np.float32)
    return np.asarray(x, dtype=np.float32)


def pick_label_col(ad, candidates):
    cols = set(ad.obs.columns)
    for c in candidates:
        if c in cols:
            return c
    # fallback: first obs col with cell_type in name and 5–200 unique
    for c in ad.obs.columns:
        if "cell_type" in c.lower() or c.startswith("ann_"):
            n = ad.obs[c].astype(str).nunique()
            if 5 <= n <= 200:
                return c
    raise RuntimeError(f"no label col among {candidates}; have {list(ad.obs.columns)[:30]}")


def auto_coarse(types):
    """Heuristic coarse map when no hand map: keep type if <=12 classes else collapse by prefix."""
    types = [t for t in types if t not in ("None", "nan", "NA", "")]
    if len(types) <= 12:
        return {t: t for t in types}
    mapping = {}
    for t in types:
        key = t.split("(")[0].strip()
        key = key.split(":")[0].strip() if key.startswith("CL") else key
        # light collapse
        low = key.lower()
        if any(k in low for k in ("t cell", "cd4", "cd8", "treg", "t_cell")):
            mapping[t] = "T cell"
        elif any(k in low for k in ("b cell", "plasma", "b_cell")):
            mapping[t] = "B cell"
        elif any(k in low for k in ("macroph", "monocyte", "dendritic", "myeloid", "dc ")):
            mapping[t] = "Myeloid"
        elif "nk" in low or "innate lymphoid" in low:
            mapping[t] = "NK"
        elif "mast" in low:
            mapping[t] = "Mast"
        elif any(k in low for k in ("fibro", "pericyte", "smooth muscle", "mesothel", "myofibro")):
            mapping[t] = "Fibroblast"
        elif any(k in low for k in ("endothel", "ec ", "capillary", "arterial", "venous", "lymphatic")):
            mapping[t] = "Endothelial"
        elif any(k in low for k in ("at1", "at2", "alveolar epi", "club", "goblet", "basal", "ciliated", "secretory", "epithelial")):
            mapping[t] = "Epithelial"
        else:
            mapping[t] = key if len(key) < 40 else "Other"
    # if still too many coarse, keep top by leaving as-is for rare→Other later
    return mapping


def fit_ref(path, candidates, panel, per_type=PER_TYPE):
    print(f"loading {path.name} ...", flush=True)
    ad = sc.read_h5ad(path, backed="r")
    label_col = pick_label_col(ad, candidates)
    names = gene_names(ad)
    name_to_i = {g: i for i, g in enumerate(names)}
    common = [g for g in panel if g in name_to_i]
    print(f"  shape {ad.shape} overlap {len(common)}/{len(panel)} label={label_col}", flush=True)
    y_all = ad.obs[label_col].astype(str).to_numpy()
    bad = {"None", "nan", "NA", "", "Unknown", "unknown", "NaN"}
    ok = np.array([t not in bad for t in y_all])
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
    X = to_dense(ad[keep, cols].X)
    if X.max() > 50:
        X = np.log1p(X)
    y = y_all[keep]
    mu = X.mean(0, keepdims=True)
    sd = X.std(0, keepdims=True) + 1e-8
    clf = NearestCentroid()
    clf.fit((X - mu) / sd, y)
    ad.file.close()
    return {
        "clf": clf,
        "mu": mu.astype(np.float32),
        "sd": sd.astype(np.float32),
        "genes": common,
        "types": types,
        "label_col": label_col,
        "file": str(path),
    }


def predict_sample(pack, expr, genes):
    gi = {g: i for i, g in enumerate(genes)}
    X = expr[:, [gi[g] for g in pack["genes"]]].astype(np.float32)
    X = np.nan_to_num(X)
    return pack["clf"].predict((X - pack["mu"]) / pack["sd"])


def map_coarse(fine, mapping):
    return np.array([mapping.get(t, "Other") for t in fine], dtype=object)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples = sorted(p for p in ROOT.iterdir() if (p / "expr.npy").exists())
    if not samples:
        raise SystemExit(f"no packs in {ROOT}")
    panel = (samples[0] / "genes.txt").read_text().splitlines()
    print("samples", len(samples), "panel", len(panel), flush=True)

    # share HLCA coarse map
    hlca_map = REFS["hlca_core"][2]
    summary = {"panel": len(panel), "refs": {}, "samples": {}}

    packs = {}
    for tag, (path, cols, cmap) in REFS.items():
        if not path.exists():
            print("MISSING", tag, path, flush=True)
            continue
        pack = fit_ref(path, cols, panel)
        if cmap is None:
            cmap = hlca_map if tag.startswith("hlca") else auto_coarse(pack["types"])
        pack["coarse_map"] = cmap
        packs[tag] = pack
        summary["refs"][tag] = {
            "file": pack["file"],
            "label_col": pack["label_col"],
            "n_types_fine": len(pack["types"]),
            "types_fine": pack["types"],
            "overlap_genes": len(pack["genes"]),
            "coarse_classes": sorted(set(cmap.values())),
        }
        print(tag, "coarse", summary["refs"][tag]["coarse_classes"], flush=True)

    for p in samples:
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        entry = {"n": int(len(expr))}
        for tag, pack in packs.items():
            fine = predict_sample(pack, expr, genes)
            coarse = map_coarse(fine, pack["coarse_map"])
            np.save(p / f"type_fine_{tag}.npy", fine)
            np.save(p / f"type_coarse_{tag}.npy", coarse)
            # compat aliases
            if tag == "luad":
                np.save(p / "type_fine_luad_cxg.npy", fine)
                np.save(p / "type_coarse_luad_cxg.npy", coarse)
            if tag == "hlca_core":
                np.save(p / "type_fine_hlca_cxg.npy", fine)
                np.save(p / "type_coarse_hlca_cxg.npy", coarse)
            counts = {t: int((coarse == t).sum()) for t in sorted(set(coarse))}
            entry[tag] = counts
            print(p.name, tag, counts, flush=True)
        summary["samples"][p.name] = entry

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_ALL5_ANNOT", flush=True)


if __name__ == "__main__":
    main()
