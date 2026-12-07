#!/bin/bash
echo === CellField comparison assets ===
ls -la /mnt/storage/bzhang/CellField/cellfield/docs/ 2>/dev/null | head -40
find /mnt/storage/bzhang/CellField -iname '*umap*' 2>/dev/null | head -40
find /mnt/storage/bzhang/CellField -iname '*compar*' 2>/dev/null | head -40
find /mnt/storage/bzhang/CellField -iname '*annot*' 2>/dev/null | head -40
ls /mnt/storage/bzhang/CellField/data/xenium_luad_he/ 2>/dev/null
ls /mnt/storage/bzhang/CellField/data/xenium_luad_uni/ 2>/dev/null
# preds
ls -la /mnt/storage/bzhang/morphgate/results/cellfield/ 2>/dev/null
# GHIST preds on xenium?
find /home/bzhang/GHIST /mnt/storage/bzhang -maxdepth 4 -iname '*xenium*pred*' 2>/dev/null | head -20
find /mnt/storage/bzhang/morphgate/results -iname '*pred*' 2>/dev/null | head -40
echo === make_figures / umap scripts in CellField ===
ls /mnt/storage/bzhang/CellField/cellfield/*.py
head -n 60 /mnt/storage/bzhang/CellField/cellfield/umap_annotate.py 2>/dev/null
head -n 60 /mnt/storage/bzhang/CellField/cellfield/make_figures.py 2>/dev/null
