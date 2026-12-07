#!/bin/bash
set -e
ulimit -n 65535 || true
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x
PY=/home/bzhang/miniforge3/envs/hovernet/bin/python
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
APY=/home/bzhang/annotile-env/bin/python
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src:/mnt/storage/bzhang/morphgate/src:/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath

# Wait for current hovernet job to finish
while pgrep -f run_infer.py >/dev/null || pgrep -f 'run_hovernet_her2st.py' >/dev/null; do
  sleep 30
done
echo hover_batch_free

# Prefer foundation embeds next (higher leverage than waiting 3h for all nuclei)
if [ ! -f /mnt/storage/bzhang/morphgate/results/embed_ctranspath/A1.npy ]; then
  echo start_ctranspath
  CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/embed_ctranspath.py --gpu 0 \
    > $LOG/p1_ctranspath_embed.log 2>&1 || echo ctranspath_embed_failed
  if [ -f /mnt/storage/bzhang/morphgate/results/embed_ctranspath/A1.npy ]; then
    CUDA_VISIBLE_DEVICES=1 $GPY -u $MB/eval_embeds.py \
      --embed-dir /mnt/storage/bzhang/morphgate/results/embed_ctranspath \
      --out /mnt/storage/bzhang/morphgate/results/morphbridge_x \
      --tag ctranspath \
      > $LOG/p1_ctranspath_eval.log 2>&1 || echo ctranspath_eval_failed
    $APY -u $MB/summarize_x.py >> $LOG/summarize_x.log 2>&1 || true
    echo ctranspath_done
  fi
fi

SLIDES=$(ls /mnt/storage/bzhang/morphgate/data/her2st/unpacked/images/HE/*.jpg | xargs -n1 basename | sed 's/.jpg//' | sort)
for s in $SLIDES; do
  if [ -f /mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/hovernet/pred_${s}/mat/${s}.mat ]; then
    echo skip $s
    continue
  fi
  echo RUN $s
  CUDA_VISIBLE_DEVICES=1 $PY -u $MB/run_hovernet_her2st.py --slides $s --gpu 0 \
    >> $LOG/p0_hovernet_all.log 2>&1 || echo fail_$s
  $APY -u $MB/spot_nuclei_from_hover.py >> $LOG/p2_nuclei_comp.log 2>&1 || true
done

echo ALL_HOVER_DONE
$APY -u $MB/summarize_x.py >> $LOG/summarize_x.log 2>&1
