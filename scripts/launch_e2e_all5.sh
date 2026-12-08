#!/bin/bash
# After HEX-SIFT rebuild: annotate with all 5 CELLxGENE h5ads, then e2e-train each.
set -e
LOG=/mnt/storage/bzhang/morphgate/results/hexsift/pipeline.log
BASE=/mnt/storage/bzhang/morphgate/results/cellfield
E2ELOG=$BASE/e2e_all5.log
mkdir -p "$BASE"
export CUDA_VISIBLE_DEVICES=0
export DATA_ROOT=/mnt/storage/bzhang/CellField/data/xenium_hexsift
export HOLDOUT=Xenium_LUAD_No17,Xenium_TSU-41
export SKIP_UNI=1
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
SCRIPTS=/mnt/storage/bzhang/morphbridge-site/scripts

echo "waiting for rebuild DONE_REBUILD_HEXSIFT..." | tee "$E2ELOG"
while ! grep -q DONE_REBUILD_HEXSIFT "$LOG" 2>/dev/null; do
  sleep 30
done
echo "rebuild done $(date)" | tee -a "$E2ELOG"
pkill -f "run_cellmatch_cxg.py" 2>/dev/null || true
pkill -f "finetune_uni_e2e.py" 2>/dev/null || true
sleep 2

echo "=== annotate all 5 CXG refs ===" | tee -a "$E2ELOG"
$PY -u "$SCRIPTS/annotate_all_cxg_refs.py" >> "$E2ELOG" 2>&1

TAGS="luad hlca_core hlca_full luca_core luca_ext"
BEST_PCC=-1
BEST_TAG=""
for TAG in $TAGS; do
  echo "=== E2E train label_tag=$TAG ===" | tee -a "$E2ELOG"
  export LABEL_TAG=$TAG
  export OUT_ROOT=$BASE/e2e_hexsift_$TAG
  mkdir -p "$OUT_ROOT"
  $PY -u "$SCRIPTS/train_e2e_hexsift.py" >> "$E2ELOG" 2>&1 || {
    echo "FAILED $TAG" | tee -a "$E2ELOG"
    continue
  }
  PCC=$($PY -c "import json; print(json.load(open('$OUT_ROOT/summary.json'))['pcc_mean'])")
  ACC=$($PY -c "import json; print(json.load(open('$OUT_ROOT/summary.json'))['celltype_accuracy'])")
  echo "RESULT $TAG pcc_mean=$PCC ct_acc=$ACC" | tee -a "$E2ELOG"
  awk -v p="$PCC" -v b="$BEST_PCC" 'BEGIN{exit !(p+0>b+0)}' && BEST_PCC=$PCC && BEST_TAG=$TAG
done

echo "BEST_TAG=$BEST_TAG BEST_PCC=$BEST_PCC" | tee -a "$E2ELOG"
$PY - <<PY | tee -a "$E2ELOG"
import json
from pathlib import Path
base = Path("$BASE")
rows = []
for tag in "luad hlca_core hlca_full luca_core luca_ext".split():
    p = base / f"e2e_hexsift_{tag}" / "summary.json"
    if p.exists():
        d = json.loads(p.read_text())
        rows.append({
            "tag": tag,
            "pcc_mean": d.get("pcc_mean"),
            "svg50_pcc": d.get("svg50_pcc"),
            "within_type_pcc": d.get("within_type_pcc"),
            "celltype_accuracy": d.get("celltype_accuracy"),
            "celltype_macro_f1": d.get("celltype_macro_f1"),
            "neighbor_delta_corr": d.get("neighbor_delta_corr"),
        })
out = {
    "protocol": "E2E UNI last-6 vs 5 CELLxGENE refs on HEX-SIFT packs",
    "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66, "top_svg_pcc": 0.70},
    "best_tag": "$BEST_TAG",
    "results": rows,
}
(base / "e2e_all5_summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
print("DONE_E2E_ALL5")
PY
