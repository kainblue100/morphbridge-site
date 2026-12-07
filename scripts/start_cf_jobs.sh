#!/bin/bash
set -euo pipefail
LOGDIR=/mnt/storage/bzhang/morphgate/results/cellfield/logs
mkdir -p "$LOGDIR"
# stop prior waiters if any
pkill -f launch_cellfield_jobs.sh 2>/dev/null || true
pkill -f launch_xenium_only.sh 2>/dev/null || true
sleep 1
nohup bash /mnt/storage/bzhang/morphbridge-site/scripts/run_her2st_ctrans_cpu.sh \
  > "$LOGDIR/her2st_ctrans_launcher.log" 2>&1 &
echo HER2ST_PID=$!
nohup bash /mnt/storage/bzhang/morphbridge-site/scripts/launch_xenium_only.sh \
  > "$LOGDIR/xenium_waiter.log" 2>&1 &
echo XENIUM_WAITER=$!
sleep 2
ps -u bzhang -o pid,etime,cmd | grep -E 'her2st_ctrans|xenium|launch_xenium|run_her2st' | grep -v grep || true
tail -n 8 "$LOGDIR/her2st_ctrans_launcher.log" || true
tail -n 8 "$LOGDIR/xenium_waiter.log" || true
