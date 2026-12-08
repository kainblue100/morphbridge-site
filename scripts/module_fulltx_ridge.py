#!/usr/bin/env python3
"""M2 full-transcriptome imputation (stPainter-style ridge from CXG LuCA reference).

Maps Xenium panel expression → LuCA extended gene space via type-conditional ridge.
Not generative diffusion; honest baseline for panel completion.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import scanpy as sc
from sklearn.linear_model import Ridge

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
REF = Path("/mnt/storage/bzhang/CELLxGENE_LuCA_core_46e0287b.h5ad")
OUT = Path(os.environ.get("OUT_ROOT", "/mnt/storage/bzhang/morphgate/results/cellfield/fulltx_ridge"))
LABEL = "type_fine_luca_core.npy"
SEED = 0
PER_TYPE = 200
N_TARGET = 2000  # impute top-variance genes beyond panel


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
    samples = sorted(p for p in ROOT.iterdir() if p.is_dir() and (p / "expr.npy").exists() and (p / LABEL).exists())
    panel = (samples[0] / "genes.txt").read_text().splitlines()
    print("samples", len(samples), "panel", len(panel), flush=True)

    ad = sc.read_h5ad(REF, backed="r")
    names = gene_names(ad)
    name_to_i = {g: i for i, g in enumerate(names)}
    panel_i = [name_to_i[g] for g in panel if g in name_to_i]
    panel_g = [g for g in panel if g in name_to_i]
    # target genes: high variance outside panel
    # subsample cells for var estimate
    rng = np.random.RandomState(SEED)
    n = ad.n_obs
    idx = rng.choice(n, min(20000, n), replace=False)
    idx = np.sort(idx)
    # use a random gene subset for speed if huge
    cand = [i for i, g in enumerate(names) if g not in set(panel_g)]
    if len(cand) > 8000:
        cand = list(rng.choice(cand, 8000, replace=False))
    Xs = to_dense(ad[idx, cand].X)
    if Xs.max() > 50:
        Xs = np.log1p(Xs)
    var = Xs.var(0)
    top = np.argsort(var)[::-1][:N_TARGET]
    target_i = [cand[i] for i in top]
    target_g = [names[i] for i in target_i]
    print("panel_overlap", len(panel_g), "targets", len(target_g), flush=True)

    # fit ridge on reference subsample
    ycol = "ann_coarse" if "ann_coarse" in ad.obs.columns else "cell_type"
    y = ad.obs[ycol].astype(str).to_numpy()
    keep = []
    for t in np.unique(y):
        ids = np.flatnonzero(y == t)
        if len(ids) < 20:
            continue
        if len(ids) > PER_TYPE:
            ids = rng.choice(ids, PER_TYPE, replace=False)
        keep.append(ids)
    keep = np.sort(np.concatenate(keep))
    Xp = to_dense(ad[keep, panel_i].X)
    Xt = to_dense(ad[keep, target_i].X)
    if Xp.max() > 50:
        Xp = np.log1p(Xp)
    if Xt.max() > 50:
        Xt = np.log1p(Xt)
    model = Ridge(alpha=10.0, random_state=SEED)
    model.fit(Xp, Xt)
    ad.file.close()

    meta = {"panel": panel_g, "targets": target_g, "ref": str(REF), "samples": {}}
    for p in samples[:6]:  # first 6 for disk
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        gi = {g: i for i, g in enumerate(genes)}
        X = np.nan_to_num(expr[:, [gi[g] for g in panel_g]])
        pred = model.predict(X).astype(np.float32)
        outdir = OUT / p.name
        outdir.mkdir(parents=True, exist_ok=True)
        np.save(outdir / "expr_imputed_extra.npy", pred)
        (outdir / "imputed_genes.txt").write_text("\n".join(target_g))
        meta["samples"][p.name] = {"n": int(len(expr)), "n_imputed_genes": len(target_g)}
        print(p.name, "imputed", pred.shape, flush=True)

    (OUT / "summary.json").write_text(json.dumps(meta, indent=2))
    print("DONE_FULLTX_RIDGE", flush=True)


if __name__ == "__main__":
    main()
