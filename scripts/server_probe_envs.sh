#!/bin/bash
echo "=== find torch envs ==="
for py in \
  /home/bzhang/anaconda3/bin/python \
  /home/bzhang/miniconda3/bin/python \
  /home/bzhang/annotile-env/bin/python \
  /home/bzhang/ghist/bin/python \
  /opt/conda/bin/python
do
  if [ -x "$py" ]; then
    echo -n "$py : "
    "$py" - <<'PY' 2>/dev/null || echo FAIL
import sys
print(sys.version.split()[0], end=" ")
try:
 import torch
 print("torch", torch.__version__, "cuda", torch.cuda.is_available())
except Exception as e:
 print("no-torch", type(e).__name__)
PY
  fi
done
ls /home/bzhang -d */ 2>/dev/null | head -40
ls /home/bzhang/anaconda3/envs 2>/dev/null
ls /home/bzhang/miniconda3/envs 2>/dev/null
# morphgate pydeps torch?
ls /mnt/storage/bzhang/morphgate/pydeps | head -20
PYTHONPATH=/mnt/storage/bzhang/morphgate/pydeps /usr/bin/python3 - <<'PY' 2>/dev/null || true
import torch
print("pydeps torch", torch.__version__, torch.cuda.is_available())
PY
echo "=== GHIST config demo ==="
head -80 /mnt/storage/bzhang/he-st-bench/repos/GHIST/configs/config_demo.json
echo "=== densenet missing sections ==="
comm -23 <(ls /mnt/storage/bzhang/morphgate/results/embed | sed 's/.npy//' | sort) <(ls /mnt/storage/bzhang/morphgate/results/embed_densenet121 | sed 's/.npy//' | sort) | head
