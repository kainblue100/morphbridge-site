#!/bin/bash
echo === xenium samples ===
ls /mnt/storage/bzhang/data/lung_cancer_model/takano_kero/ 2>/dev/null | head -40
echo === cells.csv header ===
python3 - <<'PY'
import gzip
from pathlib import Path
p=Path("/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw/Xenium_LUAD_No16/cells.csv.gz")
with gzip.open(p,"rt") as f:
    print(f.readline().strip())
PY
echo === cellfield packs ===
ls /mnt/storage/bzhang/CellField/data/
echo === ghist avgexp ===
find /home/bzhang/GHIST -name '*avgexp*' -o -name '*cell_type*' 2>/dev/null | head -20
ls /mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_Raw 2>/dev/null | head
