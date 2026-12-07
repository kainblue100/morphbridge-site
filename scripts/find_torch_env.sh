#!/bin/bash
head -n 8 /mnt/storage/bzhang/CellField/her2st_run_v4.log
echo === scripts ===
ls /mnt/storage/bzhang/CellField/*.sh 2>/dev/null
echo === probe envs ===
for p in \
  /home/bzhang/miniforge3/envs/ghist/bin/python \
  /home/bzhang/miniforge3/envs/morphgen/bin/python \
  /home/bzhang/miniforge3/envs/hovernet/bin/python \
  /home/bzhang/annotile-env/bin/python \
  /home/bzhang/miniforge3/envs/*/bin/python
do
  [ -x "$p" ] || continue
  if "$p" -c 'import torch,sklearn' 2>/dev/null; then
    ver=$("$p" -c 'import torch; print(torch.__version__, "cuda", torch.cuda.is_available())')
    echo "OK $p  $ver"
  fi
done
