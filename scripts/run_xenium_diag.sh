#!/bin/bash
set -euo pipefail
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES=0
/home/bzhang/miniforge3/envs/ghist/bin/python -u /mnt/storage/bzhang/morphbridge-site/scripts/run_xenium_diag.py \
  2>&1 | tee /mnt/storage/bzhang/morphgate/results/cellfield/logs/xenium_diag.log
echo DONE_DIAG_LAUNCH
