#!/bin/bash
echo === her2st log ===
wc -l /mnt/storage/bzhang/morphgate/results/cellfield/logs/her2st_ctrans_cpu.log
tail -n 20 /mnt/storage/bzhang/morphgate/results/cellfield/logs/her2st_ctrans_cpu.log
echo === xenium waiter ===
ps -u bzhang -o pid,etime,cmd | grep -E 'launch_xenium|train_xenium|train_her2st' | grep -v grep
ls -la /mnt/storage/bzhang/morphgate/results/cellfield/logs/
tail -n 20 /mnt/storage/bzhang/morphgate/results/cellfield/logs/xenium_waiter.log
echo === gpu ===
nvidia-smi --query-gpu=index,memory.free,utilization.gpu --format=csv
# strace-ish: what is waiter doing
pid=$(pgrep -f launch_xenium_only.sh | head -1)
echo waiter_pid=$pid
tr '\0' ' ' < /proc/$pid/cmdline; echo
