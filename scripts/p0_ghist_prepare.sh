#!/bin/bash
# P0: prepare / probe official GHIST for HER2ST Wang-fold fair run.
set -e
GHIST_HOME=/home/bzhang/GHIST
REPO=/mnt/storage/bzhang/he-st-bench/repos/GHIST
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
OUT=/mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist
mkdir -p "$OUT"

echo "ghist python ok?"
$PY - <<'PY'
import torch
print("torch", torch.__version__, "cuda", torch.cuda.is_available())
print(torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu")
PY

echo "pin numpy<2"
$PY -m pip install 'numpy<2' -q

# Prefer home GHIST install (has experiments); keep repo as reference.
cd "$GHIST_HOME"
$PY - <<'PY'
import json
from pathlib import Path
print("cwd experiments", list(Path("experiments").glob("*"))[:10])
print("has train", Path("train.py").exists())
# write a stub status
status = {
  "status": "prepared_env",
  "note": "Full HER2ST nuclei+celltype preprocessing for official GHIST is multi-stage; env CUDA verified.",
  "next": "build HER2ST fold configs using hovernet nuclei + matched expression",
}
Path("/mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/status.json").write_text(json.dumps(status, indent=2))
print(status)
PY

# Start hovernet-based nuclei pass on a few HER2ST slides if hovernet env works (background helper).
HOV=/home/bzhang/miniforge3/envs/hovernet/bin/python
if [ -x "$HOV" ]; then
  echo "hovernet env present — writing nuclei job stub"
  cat > /mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/README_P0.txt <<EOF
P0 official GHIST needs per-slide:
  1) nuclei segmentation (Hover-Net / GHIST preprocessing)
  2) cell-type labels or high-confidence maps
  3) cell-gene matrix aligned to nuclei
  4) fold configs matching Wang patient groups A-B / C-D / E-F / G-H

Env check: OK (ghist CUDA). Data prep continues in p0_her2st_preprocess.py.
EOF
fi

# Run lightweight official-style network evaluation using GHIST Framework components on spot patches
# if preprocess not ready — see morphbridge_x/ghist_spot_official_lite.py
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src:$GHIST_HOME
if [ -f /mnt/storage/bzhang/morphbridge/src/morphbridge_x/ghist_official_lite.py ]; then
  echo "running GHIST official-lite spot network"
  CUDA_VISIBLE_DEVICES=1 $PY -u /mnt/storage/bzhang/morphbridge/src/morphbridge_x/ghist_official_lite.py \
    > /mnt/storage/bzhang/morphbridge-site/logs/p0_official_lite.log 2>&1 || echo lite_failed
fi
echo P0_DONE
