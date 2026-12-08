#!/usr/bin/env python3
"""M3 spatial proteomics stub (Hist2Prot / STEP-aligned).

Records interface + marker→pseudo-protein scores from Xenium panel until HEMIT/CODEX lands.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_hexsift")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/proteomics_stub")
# proxy proteins from overlapping transcript markers (not true protein)
PROXY = {
    "PanCK": ["KRT8", "KRT18", "KRT19", "EPCAM"],
    "CD3": ["CD3E", "CD3D", "CD3G"],
    "CD8": ["CD8A", "CD8B"],
    "CD20": ["MS4A1"],
    "CD68": ["CD68", "CD14"],
    "aSMA": ["ACTA2"],
    "CD31": ["PECAM1", "VWF"],
    "PDPN": ["PDPN"],
}
SAMPLES = ["Xenium_LUAD_No14", "Xenium_LUAD_No16", "Xenium_LUAD_No17", "Xenium_TSU-41"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {
        "protocol": "Transcript-proxy protein scores (Hist2Prot placeholder until HEMIT/CODEX)",
        "next": ["download HEMIT", "Hist2Prot train", "STEP Xenium+CITE+IMC path"],
        "proteins": list(PROXY.keys()),
        "samples": {},
    }
    for name in SAMPLES:
        p = ROOT / name
        if not (p / "expr.npy").exists():
            continue
        expr = np.load(p / "expr.npy").astype(np.float32)
        genes = (p / "genes.txt").read_text().splitlines()
        gi = {g: i for i, g in enumerate(genes)}
        mats = []
        used = {}
        for prot, gs in PROXY.items():
            ids = [gi[g] for g in gs if g in gi]
            used[prot] = [genes[i] for i in ids]
            mats.append(expr[:, ids].mean(1) if ids else np.zeros(len(expr), np.float32))
        P = np.stack(mats, 1).astype(np.float32)
        outdir = OUT / name
        outdir.mkdir(parents=True, exist_ok=True)
        np.save(outdir / "protein_proxy.npy", P)
        (outdir / "proteins.txt").write_text("\n".join(PROXY.keys()))
        summary["samples"][name] = {"n": int(len(expr)), "gene_map": used}
        print(name, P.shape, flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE_PROTEOMICS_STUB", flush=True)


if __name__ == "__main__":
    main()
