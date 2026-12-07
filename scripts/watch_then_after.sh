#!/bin/bash
set -e
LOG=/mnt/storage/bzhang/morphbridge-site/logs
while pgrep -f ghist_official_lite.py >/dev/null; do
  sleep 30
done
echo lite_finished
bash /mnt/storage/bzhang/morphbridge-site/scripts/after_lite.sh
echo watch_all_done
