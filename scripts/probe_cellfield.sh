#!/bin/bash
echo === train_her2st fold/zscore ===
sed -n '120,230p' /mnt/storage/bzhang/CellField/cellfield/train_her2st.py
echo === train_xenium head ===
head -n 120 /mnt/storage/bzhang/CellField/cellfield/train_xenium.py
echo === prepare_xenium head ===
head -n 80 /mnt/storage/bzhang/CellField/cellfield/prepare_xenium.py
echo === xenium data ===
ls -la /mnt/storage/bzhang/CellField/data/xenium_luad/
wc -l /mnt/storage/bzhang/CellField/data/xenium_luad/genes.txt
/home/bzhang/annotile-env/bin/python - <<'PY'
import numpy as np
from pathlib import Path
p=Path('/mnt/storage/bzhang/CellField/data/xenium_luad')
for f in ['X.npy','expr.npy','coords.npy','cell_ids.npy']:
    a=np.load(p/f, allow_pickle=True)
    print(f, a.shape, a.dtype)
print('genes', len((p/'genes.txt').read_text().splitlines()))
PY
echo === gpu ===
nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv
