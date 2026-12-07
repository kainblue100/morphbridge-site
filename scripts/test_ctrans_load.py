#!/usr/bin/env python3
import sys
sys.path.insert(0, "/mnt/storage/bzhang/morphbridge/pydeps_ctrans")
sys.path.insert(0, "/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath")
import torch
import torch.nn as nn
from ctran import ctranspath

print("cuda", torch.cuda.is_available())
model = ctranspath()
model.head = nn.Identity()
td = torch.load("/mnt/storage/bzhang/he-st-bench/weights/path2space/ctranspath.pth", map_location="cpu")
state = td["model"] if isinstance(td, dict) and "model" in td else td
missing, unexpected = model.load_state_dict(state, strict=False)
print("missing", len(missing), missing[:5])
print("unexpected", len(unexpected), unexpected[:5])
x = torch.randn(2, 3, 224, 224)
with torch.no_grad():
    y = model(x)
print("out", tuple(y.shape))
