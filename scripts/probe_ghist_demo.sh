#!/bin/bash
ls -la /home/bzhang/GHIST/experiments/demo/predict_output/ | head
head -n 3 /home/bzhang/GHIST/experiments/demo/predict_output/epoch_demo_predict_expr.csv
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
a=np.load('/home/bzhang/GHIST/experiments/demo/standardisation_hist_demo_predict.npy')
print('demo predict', a.shape, a.dtype)
PY
ls /home/bzhang/GHIST/experiments/demo/models/ | head
head -n 100 /home/bzhang/GHIST/inference.py
# HER2ST packs for three-way spot compare
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import numpy as np
from pathlib import Path
for p in [
 '/mnt/storage/bzhang/morphgate/results/comparison/HER2ST_ghist_spot.npz',
 '/mnt/storage/bzhang/morphbridge-site/data/HER2ST_morphbridge_open_spots.npz',
]:
    z=np.load(p, allow_pickle=True)
    print(p, z.files)
    for k in z.files:
        a=z[k]
        print(' ', k, getattr(a,'shape',None))
PY
# CellField her2st preds? none saved - only metrics. Check fusion preds
ls /mnt/storage/bzhang/morphgate/results/morphbridge_x/*.npz 2>/dev/null
