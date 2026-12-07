#!/bin/bash
set -euo pipefail
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
CF=/mnt/storage/bzhang/CellField
OUT=/mnt/storage/bzhang/morphgate/results/cellfield
mkdir -p "$OUT/logs"

# stop slow 400-epoch CPU job if still running
pkill -f train_her2st_ctrans.py 2>/dev/null || true
sleep 2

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
    'DEVICE = "cpu"',
)
# speed: 120 epochs (loss already plateauing ~100 on prior run)
import re
txt2, n = re.subn(r"^EPOCHS\s*=\s*\d+", "EPOCHS = 120", txt, count=1, flags=re.M)
if n == 0:
    # try common patterns
    txt2 = txt.replace("EPOCHS = 400", "EPOCHS = 120").replace("EPOCHS=400", "EPOCHS=120")
dst.write_text(txt2)
print("wrote", dst)
print("EPOCHS line:", [l for l in txt2.splitlines() if "EPOCHS" in l][:3])
PY

echo "=== HER2ST CTransPath FAST (120 ep, CPU) ==="
$PY -u $CF/cellfield/train_her2st_ctrans.py | tee "$OUT/logs/her2st_ctrans_fast.log"
cp "$OUT/logs/her2st_ctrans_fast.log" "$OUT/her2st_ctrans_latest.log"
$PY /mnt/storage/bzhang/morphbridge-site/scripts/write_cf_summary.py
echo DONE_HER2ST_FAST
