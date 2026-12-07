#!/bin/bash
set -euo pipefail
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES=0
mkdir -p /mnt/storage/bzhang/morphgate/results/cellfield/logs
/home/bzhang/miniforge3/envs/ghist/bin/python -u /mnt/storage/bzhang/morphbridge-site/scripts/run_xenium_holdout.py \
  2>&1 | tee /mnt/storage/bzhang/morphgate/results/cellfield/logs/xenium_holdout.log
echo DONE_HOLDOUT
