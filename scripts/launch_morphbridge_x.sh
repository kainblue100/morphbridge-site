#!/bin/bash
set -e
ROOT=/mnt/storage/bzhang
MB=$ROOT/morphbridge
MG=$ROOT/morphgate
SITE=$ROOT/morphbridge-site
OUT=$MG/results/morphbridge_x
LOG=$SITE/logs
mkdir -p "$OUT" "$LOG" "$MB/src"

# ensure code present
export PYTHONPATH=$MB/src:$MG/src
PY=/home/bzhang/annotile-env/bin/python
GHIST_PY=/home/bzhang/miniforge3/envs/ghist/bin/python

echo "=== fix ghist numpy if needed ==="
$GHIST_PY -m pip install 'numpy<2' -q || true

echo "=== P2 composition features ==="
nohup $PY -u $MB/src/morphbridge_x/spot_composition.py \
  --her2-root $MG/data/her2st/unpacked \
  --cache $MG/results/cache \
  --out $OUT/composition \
  > $LOG/p2_composition.log 2>&1 &
echo P2_PID=$!

echo "=== P1 densenet-only MorphBridge (can run parallel; no comp needed) ==="
nohup $PY -u $MB/src/morphbridge_x/eval_embeds.py \
  --embed-dir $MG/results/embed_densenet121 \
  --out $OUT \
  --tag densenet121 \
  > $LOG/p1_densenet.log 2>&1 &
echo P1_PID=$!

echo "=== wait P2 then classical compose eval ==="
wait $! 2>/dev/null || true
# wait for composition specifically
while ! ls $OUT/composition/A1.npy >/dev/null 2>&1; do sleep 5; done
# wait until enough sections
while [ $(ls $OUT/composition/*.npy 2>/dev/null | wc -l) -lt 30 ]; do sleep 10; echo waiting_comp $(ls $OUT/composition/*.npy | wc -l); done

nohup $PY -u $MB/src/morphbridge_x/eval_compose.py \
  > $LOG/p12_compose_eval.log 2>&1 &
echo P12_PID=$!

echo "=== P3-P5 fusion on GPU0 after compose ready ==="
nohup $GHIST_PY -u $MB/src/morphbridge_x/train_fusion.py \
  --use-avgexp --epochs 50 --gpu 0 \
  > $LOG/p345_fusion.log 2>&1 &
echo P345_PID=$!

echo "=== P0: prepare official GHIST env check ==="
nohup bash $SITE/scripts/p0_ghist_prepare.sh > $LOG/p0_ghist.log 2>&1 &
echo P0_PID=$!

echo LAUNCHED
