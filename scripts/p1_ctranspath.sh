#!/bin/bash
set -e
ulimit -n 65535 || true
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src:/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x

# Wait for hovernet to free GPU1
while pgrep -f run_infer.py >/dev/null || pgrep -f run_hovernet_her2st.py >/dev/null; do
  sleep 60
done
echo hover_free

CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/embed_ctranspath.py --gpu 0 \
  > $LOG/p1_ctranspath_embed.log 2>&1
echo embed_done

CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/eval_embeds.py \
  --embed-dir /mnt/storage/bzhang/morphgate/results/embed_ctranspath \
  --out /mnt/storage/bzhang/morphgate/results/morphbridge_x \
  --tag ctranspath \
  > $LOG/p1_ctranspath_eval.log 2>&1
echo eval_done

/home/bzhang/annotile-env/bin/python -u $MB/summarize_x.py >> $LOG/summarize_x.log 2>&1
echo ALL_DONE
