#!/bin/bash
set -euo pipefail
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
CF=/mnt/storage/bzhang/CellField
OUT=/mnt/storage/bzhang/morphgate/results/cellfield
mkdir -p "$OUT/logs"

$PY - <<'PY'
from pathlib import Path
src = Path("/mnt/storage/bzhang/CellField/cellfield/train_her2st.py")
dst = Path("/mnt/storage/bzhang/CellField/cellfield/train_her2st_ctrans.py")
txt = src.read_text()
txt = txt.replace(
    '"/mnt/storage/bzhang/CellField/data/her2st"',
    '"/mnt/storage/bzhang/CellField/data/her2st_ctrans"',
)
txt = txt.replace(
    'DEVICE = "cuda" if torch.cuda.is_available() else "cpu"',
    'DEVICE = "cpu"  # forced while GPUs busy',
)
dst.write_text(txt)
print("wrote", dst)
PY

echo "=== HER2ST CTransPath CellField on CPU ==="
$PY $CF/cellfield/train_her2st_ctrans.py | tee "$OUT/logs/her2st_ctrans_cpu.log"
cp "$OUT/logs/her2st_ctrans_cpu.log" "$OUT/her2st_ctrans_latest.log"
echo DONE
