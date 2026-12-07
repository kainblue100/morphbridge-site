#!/bin/bash
# Wait for free GPU, then run CellField Xenium-UNI + HER2ST-CTransPath.
set -euo pipefail
CF=/mnt/storage/bzhang/CellField
OUT=/mnt/storage/bzhang/morphgate/results/cellfield
LOGDIR=$OUT/logs
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
SITE=/mnt/storage/bzhang/morphbridge-site
mkdir -p "$OUT" "$LOGDIR"

wait_gpu() {
  local need_mib=${1:-8000}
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

echo "=== prepare her2st_ctrans ==="
$PY "$SITE/scripts/prepare_her2st_ctrans.py"

# Wrapper that points train_her2st at ctrans pack
$PY - <<'PY'
from pathlib import Path
src = Path("/mnt/storage/bzhang/CellField/cellfield/train_her2st.py")
dst = Path("/mnt/storage/bzhang/CellField/cellfield/train_her2st_ctrans.py")
txt = src.read_text()
dst.write_text(txt.replace(
    '"/mnt/storage/bzhang/CellField/data/her2st"',
    '"/mnt/storage/bzhang/CellField/data/her2st_ctrans"',
))
print("wrote", dst)
PY

GPU=$(wait_gpu 10000)
echo "=== Xenium UNI train on GPU $GPU ==="
TS=$(date +%Y%m%d_%H%M%S)
XEN_LOG=$LOGDIR/xenium_uni_${TS}.log
CUDA_VISIBLE_DEVICES=$GPU nohup $PY $CF/cellfield/train_xenium.py \
  $CF/data/xenium_luad_uni > "$XEN_LOG" 2>&1 &
XEN_PID=$!
echo $XEN_PID > "$LOGDIR/xenium_uni.pid"
echo "xenium_uni pid $XEN_PID log $XEN_LOG"

# Wait this job to finish before starting HER2ST (same GPU budget safer)
wait $XEN_PID
echo "xenium_uni finished; tail:"
tail -n 30 "$XEN_LOG"
cp "$XEN_LOG" "$OUT/xenium_uni_latest.log"

GPU=$(wait_gpu 6000)
echo "=== HER2ST CTransPath CellField on GPU $GPU ==="
TS=$(date +%Y%m%d_%H%M%S)
H_LOG=$LOGDIR/her2st_ctrans_${TS}.log
CUDA_VISIBLE_DEVICES=$GPU nohup $PY $CF/cellfield/train_her2st_ctrans.py > "$H_LOG" 2>&1 &
H_PID=$!
echo $H_PID > "$LOGDIR/her2st_ctrans.pid"
wait $H_PID
echo "her2st_ctrans finished; tail:"
tail -n 40 "$H_LOG"
cp "$H_LOG" "$OUT/her2st_ctrans_latest.log"

# Parse finals into JSON summary
$PY - <<'PY'
import json, re
from pathlib import Path
out = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
summary = {"source": "CellField redesign", "benchmarks": {}}
xen = (out / "xenium_uni_latest.log").read_text() if (out / "xenium_uni_latest.log").exists() else ""
m = re.search(r"per-gene pcc mean: ([0-9.]+).*median: ([0-9.]+)", xen)
if m:
    summary["benchmarks"]["xenium_uni"] = {
        "pcc_mean": float(m.group(1)),
        "pcc_median": float(m.group(2)),
        "note": "true single-cell hold-out 15%; UNI 1024-d cell embeds",
    }
h = (out / "her2st_ctrans_latest.log").read_text() if (out / "her2st_ctrans_latest.log").exists() else ""
for key, pat in [
    ("pcc_mean", r"pcc_mean:\s*([0-9.+-]+)"),
    ("svg_pcc", r"svg_pcc:\s*([0-9.+-]+)"),
    ("hvg_pcc", r"hvg_pcc:\s*([0-9.+-]+)"),
]:
    m = re.search(pat, h)
    if m:
        summary.setdefault("benchmarks", {}).setdefault("her2st_ctrans_spot_as_node", {})[key] = float(m.group(1))
summary["benchmarks"].setdefault("her2st_ctrans_spot_as_node", {})["note"] = (
    "Wang 4-fold; CTransPath embeds; spot-as-node (not true single-cell)"
)
summary["published_ghist"] = {"pcc_mean": 0.16, "svg_pcc": 0.27, "hvg_pcc": 0.20}
summary["cellfield_her2st_v4_densenet"] = {"pcc_mean": 0.2096, "svg_pcc": 0.2732, "hvg_pcc": 0.1998}
(out / "CELLFIELD_SUMMARY.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
PY

echo "=== ALL CELLFIELD JOBS DONE ==="
