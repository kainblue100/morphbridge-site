#!/bin/bash
echo === procs ===
ps -u bzhang -o pid,etime,cmd | grep -E 'train_|CellField|xenium|hover|ghist|morphbridge' | grep -v grep | head -25 || true
echo === gpu ===
nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader
echo === cellfield results ===
ls -lt /mnt/storage/bzhang/morphgate/results/cellfield/*.json /mnt/storage/bzhang/morphgate/results/cellfield/*.log 2>/dev/null | head
echo === multi packs ===
ls -d /mnt/storage/bzhang/CellField/data/xenium_multi/*/ 2>/dev/null | wc -l
echo === newer logs ===
ls -lt /mnt/storage/bzhang/CellField/*.log /mnt/storage/bzhang/morphgate/results/cellfield/logs/*.log 2>/dev/null | head -15
echo === summary ===
python3 - <<'PY'
import json
from pathlib import Path
for p in [
 Path('/mnt/storage/bzhang/morphgate/results/cellfield/CELLFIELD_SUMMARY.json'),
 Path('/mnt/storage/bzhang/morphgate/results/cellfield/comparison/triple_summary.json'),
]:
    print('---', p.name)
    if p.exists():
        print(p.read_text()[:800])
PY
