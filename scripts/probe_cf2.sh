#!/bin/bash
set -e
PY=/home/bzhang/annotile-env/bin/python
echo === UNI / HE / DINOv2 shapes ===
$PY - <<'PY'
import numpy as np
from pathlib import Path
for name in ['xenium_luad','xenium_luad_he','xenium_luad_uni','xenium_luad_dinov2','her2st']:
    p=Path('/mnt/storage/bzhang/CellField/data')/name
    X=np.load(p/'X.npy', allow_pickle=True)
    expr=np.load(p/'expr.npy', allow_pickle=True)
    print(name, 'X', X.shape, 'expr', expr.shape)
PY
echo === her2st_run_v4 tail ===
tail -n 40 /mnt/storage/bzhang/CellField/her2st_run_v4.log 2>/dev/null || true
echo === any xenium logs ===
ls -lt /mnt/storage/bzhang/CellField/*.log 2>/dev/null | head
echo === extract_uni / he heads ===
head -n 40 /mnt/storage/bzhang/CellField/cellfield/extract_uni_features.py
echo ---
head -n 40 /mnt/storage/bzhang/CellField/cellfield/prepare_her2st.py
echo === DESIGN.md ===
head -n 80 /mnt/storage/bzhang/CellField/DESIGN.md 2>/dev/null || true
