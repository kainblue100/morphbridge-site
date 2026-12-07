#!/bin/bash
set -e
DEP=/mnt/storage/bzhang/morphbridge/pydeps_ctrans
GPY=/home/bzhang/miniforge3/envs/ghist/bin/python
rm -rf $DEP
mkdir -p $DEP
# Only timm — do NOT vendor torch (would shadow CUDA torch)
$GPY -m pip install 'timm==0.5.4' -t $DEP --no-deps -q
# remove anything that is not timm
find $DEP -mindepth 1 -maxdepth 1 ! -name 'timm' ! -name 'timm-*' -exec rm -rf {} +
echo installed
ls $DEP
PYTHONPATH=$DEP:$PYTHONPATH $GPY -c 'import torch; print("torch cuda", torch.cuda.is_available()); import timm; print(timm.__version__); from timm.models.layers.helpers import to_2tuple; print("ok")'
