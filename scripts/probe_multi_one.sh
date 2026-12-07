#!/bin/bash
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
from pathlib import Path
import numpy as np
root=Path('/mnt/storage/bzhang/CellField/data/xenium_multi')
for d in sorted(root.iterdir()):
    if not d.is_dir():
        continue
    files=sorted(p.name for p in d.iterdir())
    print(d.name, files)
    break
d=root/'Xenium_LUAD_No16'
for f in sorted(d.glob('*')):
    if f.suffix=='.npy':
        a=np.load(f, allow_pickle=True)
        print(f.name, a.shape, a.dtype)
    else:
        print(f.name, 'lines', len(f.read_text().splitlines()) if f.stat().st_size<2_000_000 else f.stat().st_size)
PY
nvidia-smi --query-gpu=index,memory.free,utilization.gpu --format=csv,noheader
