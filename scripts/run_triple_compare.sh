#!/bin/bash
set -euo pipefail
OUT=/mnt/storage/bzhang/morphgate/results/cellfield/comparison
LOGDIR=/mnt/storage/bzhang/morphgate/results/cellfield/logs
mkdir -p "$OUT" "$LOGDIR"
# pick GPU with most free memory
GPU=$(nvidia-smi --query-gpu=index,memory.free --format=csv,noheader,nounits | awk -F', ' '{print $2,$1}' | sort -nr | head -1 | awk '{print $2}')
echo "using GPU $GPU"
export CUDA_VISIBLE_DEVICES=$GPU
export PYTHONUNBUFFERED=1
/home/bzhang/miniforge3/envs/ghist/bin/python -u /mnt/storage/bzhang/morphbridge-site/scripts/make_triple_compare_xenium.py \
  2>&1 | tee "$LOGDIR/triple_compare.log"
echo DONE_TRIPLE
