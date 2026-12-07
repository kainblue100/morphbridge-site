#!/bin/bash
set -e
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src
PY=/home/bzhang/annotile-env/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
OUT=/mnt/storage/bzhang/morphgate/results/morphbridge_x

$PY -u /mnt/storage/bzhang/morphbridge/src/morphbridge_x/spot_composition.py \
  --out $OUT/composition > $LOG/p2_composition_v2.log 2>&1
echo composition_v2_done

$PY -u /mnt/storage/bzhang/morphbridge/src/morphbridge_x/eval_compose.py \
  > $LOG/p12_compose_eval_v2.log 2>&1
echo compose_eval_v2_done

# rerun fusion after clean composition (GPU1 to avoid conflict with P0 on GPU0 via CUDA_VISIBLE)
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
CUDA_VISIBLE_DEVICES=1 $GPY -u /mnt/storage/bzhang/morphbridge/src/morphbridge_x/train_fusion.py \
  --use-avgexp --epochs 50 --gpu 0 \
  > $LOG/p345_fusion_v2.log 2>&1
echo fusion_v2_done
