#!/bin/bash
set +e
echo "=== miniforge envs ==="
ls /home/bzhang/miniforge3/envs 2>/dev/null
for d in /home/bzhang/miniforge3/envs/*/bin/python /home/bzhang/GHIST/*/bin/python /home/bzhang/GHIST/bin/python /home/bzhang/Kludt/*/bin/python /home/bzhang/hover_net/*/bin/python /home/bzhang/mpm/*/bin/python; do
  [ -x "$d" ] || continue
  echo -n "$d : "
  "$d" - <<'PY'
import sys
print(sys.version.split()[0], end=' ')
try:
 import torch
 print('torch', torch.__version__, 'cuda', torch.cuda.is_available(), end='')
 if torch.cuda.is_available():
  print(' ', torch.cuda.get_device_name(0))
 else:
  print()
except Exception as e:
 print('no-torch', e.__class__.__name__)
PY
done
echo "=== GHIST home ==="
ls /home/bzhang/GHIST | head -30
echo "=== Kludt ==="
ls /home/bzhang/Kludt | head -20
find /home/bzhang/Kludt -name python -type f 2>/dev/null | head
echo "=== pip list candidate ==="
ls /home/bzhang/miniforge3/bin/python 2>/dev/null
/home/bzhang/miniforge3/bin/python - <<'PY' 2>/dev/null || true
import torch
print('mamba torch', torch.__version__, torch.cuda.is_available())
PY
