#!/bin/bash
set -e
echo === CellField umap_annotate / make_figures ===
sed -n '1,200p' /mnt/storage/bzhang/CellField/cellfield/umap_annotate.py
echo =====
sed -n '1,160p' /mnt/storage/bzhang/CellField/cellfield/make_figures.py
echo === data packs ===
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
from pathlib import Path
for name in ['xenium_luad_he','xenium_luad_uni','xenium_luad']:
    p=Path('/mnt/storage/bzhang/CellField/data')/name
    print('---', name)
    for f in sorted(p.glob('*')):
        if f.suffix=='.npy':
            a=np.load(f, allow_pickle=True)
            print(f.name, a.shape, a.dtype)
        else:
            print(f.name, f.stat().st_size)
PY
echo === GHIST xenium outputs ===
ls /home/bzhang/GHIST 2>/dev/null | head
find /home/bzhang/GHIST -maxdepth 3 -type d 2>/dev/null | head -40
find /mnt/storage/bzhang -maxdepth 3 -iname '*ghist*' 2>/dev/null | head -40
ls /mnt/storage/bzhang/CellField/data/xenium_luad_he/pred_expr.npy 2>/dev/null
ls /mnt/storage/bzhang/morphgate/results/cellfield/ 2>/dev/null
