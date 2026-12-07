#!/bin/bash
echo === morphbridge_x tree ===
find /mnt/storage/bzhang/morphgate/results/morphbridge_x -maxdepth 3 -type d 2>/dev/null | head -80
echo === embed npy samples ===
find /mnt/storage/bzhang/morphgate/results -iname '*ctrans*' -maxdepth 4 2>/dev/null | head -40
ls /mnt/storage/bzhang/morphgate/results/morphbridge_x/ 2>/dev/null
ls /mnt/storage/bzhang/morphgate/results/embed_ctranspath/ 2>/dev/null | head
ls /mnt/storage/bzhang/morphgate/results/embed_densenet121/ 2>/dev/null | head
# check one densenet file shape used by CellField her2st
/home/bzhang/annotile-env/bin/python - <<'PY'
from pathlib import Path
import numpy as np
p=Path('/mnt/storage/bzhang/morphgate/results/embed_densenet121')
files=sorted(p.glob('*.npy'))[:3]
print('densenet files', len(list(p.glob('*.npy'))), 'eg', files)
for f in files:
    a=np.load(f)
    print(f.name, a.shape)
# how does CellField her2st X align?
base=Path('/mnt/storage/bzhang/CellField/data/her2st')
sample=np.load(base/'sample.npy', allow_pickle=True)
print('unique samples', sorted(set(sample.tolist()))[:10], 'n', len(set(sample.tolist())))
print('counts', {s:int((sample==s).sum()) for s in sorted(set(sample.tolist()))[:5]})
PY
