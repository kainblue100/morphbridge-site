#!/usr/bin/env python3
"""M5 spatial subtype / domain composition (VISTA/PRISM-style proxy on predicted or measured expr)."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans
from sklearn.neighbors import NearestNeighbors

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
OUT = Path(os.environ.get("OUT_ROOT", "/mnt/storage/bzhang/morphgate/results/cellfield/spatial_subtype"))
LABEL = "type_coarse_luca_core.npy"
SAMPLES = [
    "Xenium_LUAD_No14",
    "Xenium_LUAD_No16",
    "Xenium_LUAD_No17",
    "Xenium_TSU-25",
    "Xenium_TSU-41",
]
N_DOM = 8


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {"protocol": "kNN-smoothed expr + KMeans domains; composition by CXG coarse types", "samples": {}}
    for name in SAMPLES:
        p = ROOT / name
        if not (p / "expr.npy").exists():
            continue
        expr = np.load(p / "expr.npy").astype(np.float32)
        coords = np.load(p / "coords.npy").astype(np.float32)
        lab = np.load(p / LABEL, allow_pickle=True).astype(str) if (p / LABEL).exists() else np.array(["NA"] * len(expr))
        # spatial smooth
        k = min(16, len(expr) - 1)
        idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
        sm = expr.copy()
        for i in range(len(expr)):
            sm[i] = 0.5 * expr[i] + 0.5 * expr[idx[i]].mean(0)
        # PCA-ish via random projection for speed
        rng = np.random.RandomState(0)
        R = rng.normal(size=(expr.shape[1], 32)).astype(np.float32)
        feat = sm @ R
        feat = (feat - feat.mean(0)) / (feat.std(0) + 1e-6)
        dom = KMeans(n_clusters=N_DOM, n_init=10, random_state=0).fit_predict(feat)
        outdir = OUT / name
        outdir.mkdir(parents=True, exist_ok=True)
        np.save(outdir / "domains.npy", dom.astype(np.int32))
        comps = {}
        for d in range(N_DOM):
            m = dom == d
            vc = {t: int((lab[m] == t).sum()) for t in sorted(set(lab[m].tolist()))}
            comps[str(d)] = {"n": int(m.sum()), "composition": vc}
        summary["samples"][name] = {"n_domains": N_DOM, "domains": comps}
        print(name, "domains done", flush=True)

    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_SPATIAL_SUBTYPE", flush=True)


if __name__ == "__main__":
    main()
