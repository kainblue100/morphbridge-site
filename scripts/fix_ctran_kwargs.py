#!/usr/bin/env python3
from pathlib import Path

p = Path("/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath/ctran.py")
text = p.read_text(encoding="utf-8")
old = "def __init__(self, img_size=224, patch_size=4, in_chans=3, embed_dim=768, norm_layer=None, flatten=True):"
new = "def __init__(self, img_size=224, patch_size=4, in_chans=3, embed_dim=768, norm_layer=None, flatten=True, **kwargs):"
if old in text:
    p.write_text(text.replace(old, new), encoding="utf-8")
    print("patched kwargs")
else:
    print("pattern missing")
