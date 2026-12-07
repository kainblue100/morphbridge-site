#!/usr/bin/env python3
import numpy as np
from pathlib import Path

for p in [
    Path("/mnt/storage/bzhang/morphgate/results/morphbridge/HER2ST_morphbridge_open.npz"),
    Path("/mnt/storage/bzhang/morphgate/results/morphbridge/HER2ST_morphbridge.npz"),
    Path("/mnt/storage/bzhang/morphgate/results/cache/A1.npz"),
]:
    print("===" , p)
    if not p.exists():
        print("missing")
        continue
    z = np.load(p, allow_pickle=True)
    print("files", z.files)
    for k in z.files:
        v = z[k]
        print(" ", k, getattr(v, "shape", None), v.dtype)
        if getattr(v, "dtype", None) == object:
            item = v.item() if v.shape == () else v
            print("   ->", type(item))
            if isinstance(item, dict):
                print("   dict n", len(item), "keys sample", list(item)[:5])
                kk = list(item)[0]
                vv = item[kk]
                print("   first", kk, type(vv), getattr(vv, "shape", None) if hasattr(vv, "shape") else vv)
                if isinstance(vv, dict):
                    print("   first dict keys", list(vv))
            elif isinstance(item, (list, tuple, np.ndarray)):
                print("   len", len(item), "elem0", type(item[0]), getattr(item[0], "shape", None))
