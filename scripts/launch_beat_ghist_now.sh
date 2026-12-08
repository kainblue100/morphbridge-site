#!/bin/bash
# Stop weak last-6 remaining4 sweep; start CellField-style full-UNI beat-GHIST now.
set -e
OUTLOG=/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist.log
mkdir -p /mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
SCRIPTS=/mnt/storage/bzhang/morphbridge-site/scripts

# stop waiter + remaining4 trainer (last-6 will not beat GHIST; free GPU0)
pkill -f 'launch_beat_ghist_after_remaining' 2>/dev/null || true
pkill -f 'launch_e2e_remaining4' 2>/dev/null || true
pkill -f 'train_e2e_hexsift.py' 2>/dev/null || true
sleep 3

export CUDA_VISIBLE_DEVICES=0
export DATA_ROOT=/mnt/storage/bzhang/CellField/data/xenium_hexsift
export OUT_ROOT=/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist
export HOLDOUT=Xenium_LUAD_No17,Xenium_TSU-41
export LABEL_TAG=${LABEL_TAG:-luad}
export EPOCHS=${EPOCHS:-8}
export TRAIN_PER=${TRAIN_PER:-5000}
export BATCH=${BATCH:-16}
export BACKBONE_LR=${BACKBONE_LR:-5e-4}
export HEAD_LR=${HEAD_LR:-5e-4}

echo "start beat-ghist NOW $(date) label=$LABEL_TAG lr=$BACKBONE_LR batch=$BATCH" | tee "$OUTLOG"
$PY -u "$SCRIPTS/train_e2e_beat_ghist.py" >> "$OUTLOG" 2>&1
echo "finished $(date)" | tee -a "$OUTLOG"
# refresh live JSON
bash "$SCRIPTS/sync_docs_live.sh" || true
