#!/usr/bin/env python3
"""Patch TransPath ctran.py for modern timm import path."""
from pathlib import Path

p = Path("/mnt/storage/bzhang/he-st-bench/repos/TransPath_CTransPath/ctran.py")
text = p.read_text(encoding="utf-8")
old = "from timm.models.layers.helpers import to_2tuple"
new = "try:\n    from timm.layers import to_2tuple\nexcept ImportError:\n    from timm.models.layers.helpers import to_2tuple"
if old in text and "from timm.layers import to_2tuple" not in text:
    p.write_text(text.replace(old, new), encoding="utf-8")
    print("patched", p)
else:
    print("already ok or unexpected", p)
print(p.read_text(encoding="utf-8")[:300])
