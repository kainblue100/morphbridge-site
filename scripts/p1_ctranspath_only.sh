#!/bin/bash
set -e
ulimit -n 65535 || true
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/pydeps_ctrans:/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src:/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
APY=/home/bzhang/annotile-env/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x

CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/embed_ctranspath.py --gpu 0 \
  > $LOG/p1_ctranspath_embed.log 2>&1
echo embed_ok
CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/eval_embeds.py \
  --embed-dir /mnt/storage/bzhang/morphgate/results/embed_ctranspath \
  --out /mnt/storage/bzhang/morphgate/results/morphbridge_x \
  --tag ctranspath \
  > $LOG/p1_ctranspath_eval.log 2>&1
echo eval_ok
$APY -u $MB/summarize_x.py >> $LOG/summarize_x.log 2>&1
echo DONE
# resume hovernet for remaining slides
bash /mnt/storage/bzhang/morphbridge-site/scripts/p0_hovernet_all.sh
