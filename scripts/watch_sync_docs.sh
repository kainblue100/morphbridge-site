#!/bin/bash
# Periodically sync MorphBridge docs assets from latest server results.
LOG=/mnt/storage/bzhang/morphgate/results/cellfield/watch_sync_docs.log
S=/mnt/storage/bzhang/morphbridge-site/scripts/sync_docs_live.sh
echo "watch_sync start $(date)" | tee "$LOG"
while true; do
  bash "$S" >> "$LOG" 2>&1 || echo "sync fail $(date)" >> "$LOG"
  sleep 60
done
