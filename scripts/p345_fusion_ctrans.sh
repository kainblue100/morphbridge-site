#!/bin/bash
set -e
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x

# Wait until GPU1 free (no hovernet)
while pgrep -f run_infer.py >/dev/null; do sleep 60; done

CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/train_fusion.py --use-avgexp --epochs 100 --gpu 0 \
  --embed-dir /mnt/storage/bzhang/morphgate/results/embed_ctranspath \
  > $LOG/p345_fusion_ctrans.log 2>&1
echo fusion_ctrans_done
