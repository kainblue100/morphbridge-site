#!/bin/bash
set -e
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
PY=/home/bzhang/annotile-env/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x

# Residual fusion (ridge + MorphBridge-X head) on densenet embeds
CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/train_fusion.py --use-avgexp --epochs 100 --gpu 0 \
  --embed-dir /mnt/storage/bzhang/morphgate/results/embed_densenet121 \
  > $LOG/p345_fusion_resid.log 2>&1
echo fusion_resid_done

# Hover-Net on A1–A3 (P0 nuclei)
CUDA_VISIBLE_DEVICES=1 /home/bzhang/miniforge3/envs/hovernet/bin/python -u \
  $MB/run_hovernet_her2st.py --slides A1 A2 A3 --gpu 0 \
  > $LOG/p0_hovernet.log 2>&1 || echo hovernet_failed
echo hovernet_done

$PY -u $MB/summarize_x.py > $LOG/summarize_x.log 2>&1
echo ALL_DONE
