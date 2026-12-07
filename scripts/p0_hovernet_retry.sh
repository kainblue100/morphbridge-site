#!/bin/bash
set -e
ulimit -n 65535 || true
export PYTHONPATH=/mnt/storage/bzhang/morphbridge/src
LOG=/mnt/storage/bzhang/morphbridge-site/logs
MB=/mnt/storage/bzhang/morphbridge/src/morphbridge_x
PY=/home/bzhang/miniforge3/envs/hovernet/bin/python
APY=/home/bzhang/annotile-env/bin/python

# Remaining slides after OOM stop
SLIDES="D6 E1 E2 E3 F1 F2 F3 G1 G2 G3 H1 H2 H3"
for s in $SLIDES; do
  if [ -f /mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/hovernet/pred_${s}/mat/${s}.mat ]; then
    echo skip $s
    continue
  fi
  echo RUN $s
  CUDA_VISIBLE_DEVICES=1 $PY -u $MB/run_hovernet_her2st.py --slides $s --gpu 0 \
    >> $LOG/p0_hovernet_retry2.log 2>&1 || echo fail_$s
  $APY -u $MB/spot_nuclei_from_hover.py >> $LOG/p2_nuclei_comp.log 2>&1 || true
done
echo RETRY_DONE
$APY -u $MB/summarize_x.py >> $LOG/summarize_x.log 2>&1 || true
