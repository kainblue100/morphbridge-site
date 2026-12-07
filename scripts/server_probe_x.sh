#!/bin/bash
set -e
echo "=== GPU ==="
nvidia-smi -L 2>/dev/null | head || echo "no nvidia-smi"
echo "=== GHIST configs ==="
ls /mnt/storage/bzhang/he-st-bench/repos/GHIST/configs | head -40
echo "=== embeds ==="
ls /mnt/storage/bzhang/morphgate/results/embed | wc -l
ls /mnt/storage/bzhang/morphgate/results/embed_densenet121 | wc -l
ls /mnt/storage/bzhang/morphgate/results/embed_densenet121 | head
echo "=== torch ==="
/home/bzhang/annotile-env/bin/python - <<'PY'
import torch
print("torch", torch.__version__, "cuda", torch.cuda.is_available())
if torch.cuda.is_available():
    print("device", torch.cuda.get_device_name(0))
PY
echo "=== envs ==="
ls /home/bzhang | head -40
ls /mnt/storage/bzhang/he-st-bench/fair_compare
echo "=== GHIST data demos ==="
ls /mnt/storage/bzhang/he-st-bench/repos/GHIST/data_demo 2>/dev/null | head
find /mnt/storage/bzhang/he-st-bench/repos/GHIST -name 'config*.json' | head -20
