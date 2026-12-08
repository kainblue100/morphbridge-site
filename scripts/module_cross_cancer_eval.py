#!/usr/bin/env python3
"""M4 cross-ref / cross-cancer label agreement (Loki-style multi-atlas check).

Compares fine labels from LUAD / HLCA / LuCA on the same HEX-SIFT cells (no H&E train).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_hexsift")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/cross_cancer")
PAIRS = [
    ("type_coarse_luad.npy", "type_coarse_luca_core.npy"),
    ("type_coarse_hlca_core.npy", "type_coarse_luca_core.npy"),
    ("type_coarse_luad.npy", "type_coarse_hlca_core.npy"),
]


def normalize(t: str) -> str:
    t = t.replace(" cell", "").replace(" cells", "")
    m = {
        "T": "T cell", "T cell": "T cell",
        "B": "B cell", "B cell": "B cell", "Plasma": "B cell", "Plasma cell": "B cell",
        "Myeloid": "Myeloid", "Macrophage/Monocyte": "Myeloid", "cDC": "Myeloid", "pDC": "Myeloid",
        "NK": "NK", "NK cell": "NK",
        "Fibroblast": "Fibroblast", "Stromal": "Fibroblast",
        "Endothelial": "Endothelial", "Endothelial cell": "Endothelial",
        "Epithelial": "Epithelial", "Epithelial cell": "Epithelial", "Alveolar epi": "Epithelial",
        "Mast": "Mast", "Mast cell": "Mast",
        "Basal": "Epithelial", "Secretory": "Epithelial", "Ciliated": "Epithelial",
    }
    return m.get(t, t)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples = sorted(p for p in ROOT.iterdir() if p.is_dir() and (p / "expr.npy").exists())
    summary = {"protocol": "cross-atlas coarse agreement after synonym normalize", "samples": {}, "macro": {}}
    pair_scores = {f"{a}|{b}": [] for a, b in PAIRS}
    for p in samples:
        entry = {}
        for a, b in PAIRS:
            pa, pb = p / a, p / b
            # fallbacks
            if not pa.exists() and a.endswith("luad.npy"):
                pa = p / "type_coarse_luad_cxg.npy"
            if not pb.exists() and "luca" in b:
                pb = p / "type_coarse_luca_core.npy"
            if not pa.exists() or not pb.exists():
                continue
            ya = np.array([normalize(t) for t in np.load(pa, allow_pickle=True).astype(str)])
            yb = np.array([normalize(t) for t in np.load(pb, allow_pickle=True).astype(str)])
            acc = float((ya == yb).mean())
            key = f"{a}|{b}"
            entry[key] = acc
            pair_scores[key].append(acc)
        summary["samples"][p.name] = entry
        print(p.name, entry, flush=True)
    for k, vals in pair_scores.items():
        summary["macro"][k] = float(np.mean(vals)) if vals else None
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_CROSS_CANCER", flush=True)


if __name__ == "__main__":
    main()
