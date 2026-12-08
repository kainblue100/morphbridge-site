#!/bin/bash
echo "==== procs ===="
ps -ef | grep -E 'train_e2e|beat_ghist|remaining4' | grep -v grep || true
echo "==== remaining4 ===="
grep -E 'ep |RESULT|FAILED|DONE|E2E train|BEST' /mnt/storage/bzhang/morphgate/results/cellfield/e2e_remaining4.log 2>/dev/null | tail -40
echo "==== beat log ===="
tail -n 30 /mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist.log 2>/dev/null || true
echo "==== per-tag summaries ===="
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import json
from pathlib import Path
base = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
for tag in "luad hlca_core hlca_full luca_core luca_ext".split():
    p = base / f"e2e_hexsift_{tag}" / "summary.json"
    if not p.exists():
        print(tag, "MISSING")
        continue
    d = json.loads(p.read_text())
    print(f"{tag}\tpcc={d['pcc_mean']:.4f}\tsvg50={d.get('svg50_pcc', float('nan')):.4f}\tct={d['celltype_accuracy']:.4f}\tf1={d.get('celltype_macro_f1', float('nan')):.4f}")
all5 = base / "e2e_all5_summary.json"
if all5.exists():
    print("--- all5 ---")
    print(all5.read_text()[:2000])
beat = base / "e2e_beat_ghist" / "summary.json"
if beat.exists():
    print("--- beat ---")
    print(beat.read_text())
PY
echo "==== gpu ===="
nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv
