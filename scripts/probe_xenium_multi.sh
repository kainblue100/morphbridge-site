#!/bin/bash
echo === multi ===
ls -la /mnt/storage/bzhang/CellField/data/xenium_multi/ | head
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
from pathlib import Path
p=Path('/mnt/storage/bzhang/CellField/data/xenium_multi')
for f in sorted(p.glob('*'))[:20]:
    if f.suffix=='.npy':
        a=np.load(f, allow_pickle=True)
        print(f.name, getattr(a,'shape',None), a.dtype)
    else:
        print(f.name, f.stat().st_size)
PY
echo === 05mpp ===
ls /mnt/storage/bzhang/CellField/data/xenium_luad_uni_05mpp/ | head
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
from pathlib import Path
p=Path('/mnt/storage/bzhang/CellField/data/xenium_luad_uni_05mpp')
for f in sorted(p.glob('*.npy')):
    a=np.load(f, allow_pickle=True)
    print(f.name, a.shape, a.dtype)
PY
echo === raw sample count ===
ls -d /mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_* | wc -l
