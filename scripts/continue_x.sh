#!/bin/bash
set -e
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
PY=/home/bzhang/annotile-env/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x

# Fusion with ResNet embeds (stronger baseline) on GPU1
CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/train_fusion.py --use-avgexp --epochs 80 --gpu 0 \
  --embed-dir /mnt/storage/bzhang/morphgate/results/embed \
  > $LOG/p345_fusion_resnet.log 2>&1
echo fusion_resnet_done

# Official-lite longer train on GPU1 after fusion
CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/ghist_official_lite.py --epochs 20 --gpu 0 \
  > $LOG/p0_official_lite_e20.log 2>&1
echo official_lite_e20_done

$PY -u $MB/summarize_x.py > $LOG/summarize_x.log 2>&1
echo summarize_done
