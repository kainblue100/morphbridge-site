#!/bin/bash
set -e
MG=/mnt/storage/bzhang/morphgate
MB=/mnt/storage/bzhang/morphbridge
SITE=/mnt/storage/bzhang/morphbridge-site
OUT=$MG/results/morphbridge_x
LOG=$SITE/logs
mkdir -p "$OUT/composition" "$OUT/official_ghist" "$LOG"
export PYTHONPATH=$MB/src:$MG/src
PY=/home/bzhang/annotile-env/bin/python
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python

# P2 first (needed by later jobs)
nohup $PY -u $MB/src/morphbridge_x/spot_composition.py \
  --out $OUT/composition > $LOG/p2_composition.log 2>&1 &
echo P2=$!

# P1 densenet embeds eval (independent)
nohup $PY -u $MB/src/morphbridge_x/eval_embeds.py \
  --embed-dir $MG/results/embed_densenet121 --out $OUT --tag densenet121 \
  > $LOG/p1_densenet.log 2>&1 &
echo P1=$!

# P0 env + official lite on GPU1 (long)
$GPY -m pip install 'numpy<2' -q || true
nohup env CUDA_VISIBLE_DEVICES=1 PYTHONPATH=$MB/src:$MG/src:/home/bzhang/GHIST \
  $GPY -u $MB/src/morphbridge_x/ghist_official_lite.py --epochs 8 --gpu 0 \
  > $LOG/p0_official_lite.log 2>&1 &
echo P0=$!

# watcher: when composition ready, run P1+P2 compose eval then fusion
nohup bash -c '
  OUT=/mnt/storage/bzhang/morphgate/results/morphbridge_x
  LOG=/mnt/storage/bzhang/morphbridge-site/logs
  PY=/home/bzhang/annotile-env/bin/python
  GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
  MB=/mnt/storage/bzhang/morphbridge
  MG=/mnt/storage/bzhang/morphgate
  export PYTHONPATH=$MB/src:$MG/src
  echo waiting_for_composition
  while [ $(ls $OUT/composition/*.npy 2>/dev/null | wc -l) -lt 30 ]; do sleep 15; done
  echo composition_ready $(ls $OUT/composition/*.npy | wc -l)
  $PY -u $MB/src/morphbridge_x/eval_compose.py > $LOG/p12_compose_eval.log 2>&1
  echo compose_eval_done
  CUDA_VISIBLE_DEVICES=0 $GPY -u $MB/src/morphbridge_x/train_fusion.py --use-avgexp --epochs 50 --gpu 0 \
    > $LOG/p345_fusion.log 2>&1
  echo fusion_done
' > $LOG/watcher_p2p5.log 2>&1 &
echo WATCH=$!

echo ALL_STARTED
ps -o pid,cmd -p $(jobs -p) 2>/dev/null || true
