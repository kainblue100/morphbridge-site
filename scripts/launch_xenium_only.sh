#!/bin/bash
set -euo pipefail
OUT=/mnt/storage/bzhang/morphgate/results/cellfield
LOGDIR=$OUT/logs
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
CF=/mnt/storage/bzhang/CellField
mkdir -p "$LOGDIR"

wait_gpu() {
  local need_mib=${1:-10000}
  while true; do
    free=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits \
      | awk -F', ' -v n="$need_mib" '$2+0>=n {print $1; exit}')
    if [[ -n "${free:-}" ]]; then
      echo "$free"
      return 0
    fi
    echo "[$(date +%H:%M:%S)] waiting for >=${need_mib}MiB free..."
    sleep 90
  done
}

GPU=$(wait_gpu 10000)
TS=$(date +%Y%m%d_%H%M%S)
LOG=$LOGDIR/xenium_uni_${TS}.log
echo "=== train xenium UNI on GPU $GPU -> $LOG ==="
CUDA_VISIBLE_DEVICES=$GPU $PY $CF/cellfield/train_xenium.py $CF/data/xenium_luad_uni | tee "$LOG"
cp "$LOG" "$OUT/xenium_uni_latest.log"

$PY - <<'PY'
import json, re
from pathlib import Path
out = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
summary = {
    "published_ghist": {"pcc_mean": 0.16, "svg_pcc": 0.27, "hvg_pcc": 0.20},
    "cellfield_her2st_v4_densenet": {"pcc_mean": 0.2096, "svg_pcc": 0.2732, "hvg_pcc": 0.1998},
}
xen = (out / "xenium_uni_latest.log").read_text()
m = re.search(r"per-gene pcc mean: ([0-9.]+).*median: ([0-9.]+)", xen)
if m:
    summary["xenium_uni"] = {
        "pcc_mean": float(m.group(1)),
        "pcc_median": float(m.group(2)),
        "note": "true single-cell 15% hold-out; UNI 1024-d",
    }
hc = out / "her2st_ctrans_latest.log"
if hc.exists():
    t = hc.read_text()
    r = {}
    for k, p in [
        ("pcc_mean", r"pcc_mean:\s*([0-9.+-]+)"),
        ("svg_pcc", r"svg_pcc:\s*([0-9.+-]+)"),
        ("hvg_pcc", r"hvg_pcc:\s*([0-9.+-]+)"),
    ]:
        mm = re.search(p, t)
        if mm:
            r[k] = float(mm.group(1))
    if r:
        r["note"] = "Wang 4-fold; CTransPath 768-d; spot-as-node"
        summary["her2st_ctrans"] = r
(out / "CELLFIELD_SUMMARY.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
PY
echo "=== XENIUM DONE ==="
