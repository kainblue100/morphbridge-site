#!/bin/bash
echo === GHIST tree ===
ls /home/bzhang/GHIST 2>/dev/null
ls /home/bzhang/GHIST/takano 2>/dev/null | head
find /home/bzhang/GHIST -maxdepth 4 \( -iname '*pred*' -o -iname '*xenium*' -o -iname '*luad*' -o -iname '*express*' \) 2>/dev/null | head -60
echo === morphgate ghist ===
find /mnt/storage/bzhang/morphgate/results -maxdepth 3 \( -iname '*ghist*' -o -iname '*official*' \) 2>/dev/null | head -40
echo === improve_annot head ===
sed -n '1,220p' /mnt/storage/bzhang/CellField/cellfield/improve_annot.py
echo === HE path ===
ls -la /home/bzhang/GHIST/takano/data_processing_HEX/he_aligned.ome.tif 2>/dev/null
ls /mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_LUAD_No16 2>/dev/null | head
# comparison arrays shapes
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
from pathlib import Path
p=Path('/mnt/storage/bzhang/CellField/data/comparison')
for f in sorted(p.glob('*.npy')):
    a=np.load(f, allow_pickle=True)
    print(f.name, a.shape, a.dtype, a.flat[0] if a.dtype==object else '')
PY
