#!/usr/bin/env python3
"""Build CellField HER2ST pack with MorphBridge CTransPath spot embeds."""
import json
from pathlib import Path

import numpy as np

BASE = Path("/mnt/storage/bzhang/CellField/data/her2st")
EMBED = Path("/mnt/storage/bzhang/morphgate/results/embed_ctranspath")
OUT = Path("/mnt/storage/bzhang/CellField/data/her2st_ctrans")


def main():
    sample = np.load(BASE / "sample.npy", allow_pickle=True)
    patient = np.load(BASE / "patient.npy", allow_pickle=True)
    coords = np.load(BASE / "coords.npy")
    expr = np.load(BASE / "expr.npy")
    genes = (BASE / "genes.txt").read_text().splitlines()

    cache = {}
    rows = []
    for s in sample:
        if s not in cache:
            path = EMBED / f"{s}.npy"
            if not path.exists():
                raise FileNotFoundError(path)
            cache[s] = {"arr": np.load(path).astype(np.float32), "i": 0}
        pack = cache[s]
        i = pack["i"]
        rows.append(pack["arr"][i])
        pack["i"] = i + 1

    for s, pack in cache.items():
        if pack["i"] != len(pack["arr"]):
            raise RuntimeError(f"{s}: used {pack['i']} of {len(pack['arr'])}")

    X = np.stack(rows).astype(np.float32)
    OUT.mkdir(parents=True, exist_ok=True)
    np.save(OUT / "X.npy", X)
    np.save(OUT / "coords.npy", coords)
    np.save(OUT / "expr.npy", expr)
    np.save(OUT / "sample.npy", sample)
    np.save(OUT / "patient.npy", patient)
    (OUT / "genes.txt").write_text("\n".join(genes))
    meta = {"embed": str(EMBED), "X_shape": list(X.shape), "n_samples": len(cache)}
    (OUT / "meta.json").write_text(json.dumps(meta, indent=2))
    print("saved", OUT, meta)


if __name__ == "__main__":
    main()
