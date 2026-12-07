#!/bin/bash
echo === takano outputs ===
find /home/bzhang/GHIST/takano -maxdepth 4 \( -name '*.npy' -o -name '*expr*' -o -name '*predict*' -o -name '*csv' \) 2>/dev/null | head -80
echo === experiments ===
find /home/bzhang/GHIST/experiments -maxdepth 3 -type d 2>/dev/null | head -40
ls /home/bzhang/GHIST/experiments 2>/dev/null
# any cell expression preds with 541 genes?
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
from pathlib import Path
import numpy as np
cands=[]
for root in [Path('/home/bzhang/GHIST'), Path('/mnt/storage/bzhang/morphgate/results')]:
    for p in root.rglob('*.npy'):
        try:
            if p.stat().st_size < 1_000_000: continue
            if p.stat().st_size > 500_000_000: continue
            # peek shape cheaply via memmap
            a=np.load(p, mmap_mode='r')
            if getattr(a,'ndim',0)==2 and a.shape[-1] in (541,500,785) and a.shape[0]>1000:
                cands.append((str(p), a.shape))
        except Exception:
            pass
print('cands', len(cands))
for c in cands[:30]:
    print(c)
PY
echo === HER2ST ghist spot ===
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
p='/mnt/storage/bzhang/morphgate/results/comparison/HER2ST_ghist_spot.npz'
z=np.load(p, allow_pickle=True)
print(list(z.keys()))
for k in z.files:
    a=z[k]
    print(k, getattr(a,'shape',None), a.dtype if hasattr(a,'dtype') else type(a))
PY
