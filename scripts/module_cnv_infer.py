#!/usr/bin/env python3
"""M6 CNV + crude clone inference from expression (HisToSpatialCNV / article-8 style).

Uses epithelial/tumor-enriched cells vs immune/stroma reference; chromosome-bin smoothed scores.
Honest: transcription-inferred CNV proxy, not WGS.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
OUT = Path(os.environ.get("OUT_ROOT", "/mnt/storage/bzhang/morphgate/results/cellfield/cnv_infer"))
LABEL = "type_coarse_luca_core.npy"
# chromosome gene lists unavailable → use sliding windows over gene index as proxy bins
N_CLONES = 4
SAMPLES = [
    "Xenium_LUAD_No14",
    "Xenium_LUAD_No16",
    "Xenium_LUAD_No17",
    "Xenium_TSU-41",
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {"protocol": "windowed expr z vs reference → CNV proxy + KMeans clones", "samples": {}}
    for name in SAMPLES:
        p = ROOT / name
        if not (p / "expr.npy").exists():
            continue
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        lab = np.load(p / LABEL, allow_pickle=True).astype(str) if (p / LABEL).exists() else np.array(["Unknown"] * len(expr))
        # reference: immune/stroma; query: epithelial
        ref_m = np.isin(lab, ["T cell", "B cell", "Myeloid", "NK", "Fibroblast", "Endothelial", "Mast",
                              "Macrophage/Monocyte", "Stromal", "Endothelial cell", "NK cell", "Plasma cell"])
        epi_m = np.isin(lab, ["Epithelial", "Epithelial cell", "Alveolar epi"])
        if ref_m.sum() < 200 or epi_m.sum() < 200:
            # fallback: random half as ref
            rng = np.random.RandomState(0)
            ref_m = np.zeros(len(expr), bool)
            ref_m[rng.choice(len(expr), len(expr) // 2, replace=False)] = True
            epi_m = ~ref_m
        ref_mu = expr[ref_m].mean(0)
        ref_sd = expr[ref_m].std(0) + 1e-6
        z = (expr[epi_m] - ref_mu) / ref_sd
        # bin genes into 30 windows
        n_bins = 30
        edges = np.linspace(0, z.shape[1], n_bins + 1).astype(int)
        bins = np.zeros((z.shape[0], n_bins), np.float32)
        for i in range(n_bins):
            a, b = edges[i], edges[i + 1]
            if b > a:
                bins[:, i] = z[:, a:b].mean(1)
        # smooth
        kern = np.array([0.25, 0.5, 0.25], np.float32)
        sm = np.apply_along_axis(lambda x: np.convolve(x, kern, mode="same"), 1, bins)
        km = KMeans(n_clusters=min(N_CLONES, max(2, len(sm) // 500)), n_init=10, random_state=0)
        clones = km.fit_predict(sm)
        outdir = OUT / name
        outdir.mkdir(parents=True, exist_ok=True)
        np.save(outdir / "cnv_bins.npy", sm)
        np.save(outdir / "clone_ids.npy", clones.astype(np.int32))
        np.save(outdir / "epi_index.npy", np.flatnonzero(epi_m))
        counts = {int(i): int((clones == i).sum()) for i in np.unique(clones)}
        summary["samples"][name] = {
            "n_epi": int(epi_m.sum()),
            "n_ref": int(ref_m.sum()),
            "n_bins": n_bins,
            "clone_counts": counts,
            "n_genes": len(genes),
        }
        print(name, summary["samples"][name], flush=True)

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_CNV_INFER", flush=True)


if __name__ == "__main__":
    main()
