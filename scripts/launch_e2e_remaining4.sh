#!/bin/bash
# Retrain the 4 refs that failed due to meta.json label_path bug.
set -e
BASE=/mnt/storage/bzhang/morphgate/results/cellfield
E2ELOG=$BASE/e2e_remaining4.log
mkdir -p "$BASE"
export CUDA_VISIBLE_DEVICES=0
export DATA_ROOT=/mnt/storage/bzhang/CellField/data/xenium_hexsift
export HOLDOUT=Xenium_LUAD_No17,Xenium_TSU-41
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
SCRIPTS=/mnt/storage/bzhang/morphbridge-site/scripts

echo "start remaining4 $(date)" | tee "$E2ELOG"
TAGS="hlca_core hlca_full luca_core luca_ext"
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
done

$PY - <<'PY' | tee -a "$E2ELOG"
import json
from pathlib import Path
base = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
rows = []
best_tag, best_pcc = None, -1.0
for tag in "luad hlca_core hlca_full luca_core luca_ext".split():
    p = base / f"e2e_hexsift_{tag}" / "summary.json"
    if not p.exists():
        continue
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
    if d.get("pcc_mean", -1) > best_pcc:
        best_pcc = d["pcc_mean"]
        best_tag = tag
out = {
    "protocol": "E2E UNI last-6 vs 5 CELLxGENE refs on HEX-SIFT packs",
    "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66, "top_svg_pcc": 0.70},
    "best_tag": best_tag,
    "best_pcc": best_pcc,
    "results": rows,
}
(base / "e2e_all5_summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
print("DONE_E2E_ALL5")
PY
