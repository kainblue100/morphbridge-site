#!/bin/bash
# Wait for remaining4 e2e to free GPU0, then run CellField-style beat-GHIST trainer.
set -e
LOG=/mnt/storage/bzhang/morphgate/results/cellfield/e2e_remaining4.log
OUTLOG=/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist.log
mkdir -p /mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist
export CUDA_VISIBLE_DEVICES=0
export DATA_ROOT=/mnt/storage/bzhang/CellField/data/xenium_hexsift
export OUT_ROOT=/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist
export HOLDOUT=Xenium_LUAD_No17,Xenium_TSU-41
export LABEL_TAG=luca_core
export EPOCHS=12
export TRAIN_PER=5000
export BATCH=8
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
SCRIPTS=/mnt/storage/bzhang/morphbridge-site/scripts

echo "waiting for remaining4 DONE or idle..." | tee "$OUTLOG"
while ps -ef | grep -v grep | grep -q 'train_e2e_hexsift.py\|launch_e2e_remaining4'; do
  sleep 60
done
# also wait if remaining still writing
if [ -f "$LOG" ]; then
  grep -q DONE_E2E_ALL5 "$LOG" 2>/dev/null || sleep 5
fi
echo "start beat-ghist $(date)" | tee -a "$OUTLOG"
$PY -u "$SCRIPTS/train_e2e_beat_ghist.py" >> "$OUTLOG" 2>&1
echo "finished $(date)" | tee -a "$OUTLOG"
