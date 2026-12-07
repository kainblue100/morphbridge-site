#!/bin/bash
set -e
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src
LOG=/mnt/storage/bzhang/morphbridge-site/logs
# Use GPU0 once lite frees it; otherwise GPU1 if free
CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0} \
  /home/bzhang/miniforge3/envs/hovernet/bin/python -u \
  /mnt/storage/bzhang/morphbridge/src/morphbridge_x/run_hovernet_her2st.py \
  --slides A1 A2 A3 --gpu 0 \
  > $LOG/p0_hovernet.log 2>&1
echo hovernet_done
