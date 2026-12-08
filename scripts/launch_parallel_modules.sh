#!/bin/bash
# CPU-side parallel: CellField comparison fix + HLCA~50 labels + fulltx + CNV + subtypes
set -e
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
S=/mnt/storage/bzhang/morphbridge-site/scripts
LOG=/mnt/storage/bzhang/morphgate/results/cellfield/parallel_modules.log
mkdir -p /mnt/storage/bzhang/morphgate/results/cellfield
export DATA_ROOT=/mnt/storage/bzhang/CellField/data/xenium_hexsift
echo "start parallel modules $(date)" | tee "$LOG"

# 1) ~50-class HLCA cell_type labels (needed by corrected compare)
echo "=== hlca celltype50 ===" | tee -a "$LOG"
$PY -u "$S/annotate_hlca_celltype50.py" >> "$LOG" 2>&1

# 2) corrected multi-sample HEX-SIFT overlays
echo "=== fix cellfield comparison ===" | tee -a "$LOG"
$PY -u "$S/fix_cellfield_comparison.py" >> "$LOG" 2>&1

# 3) full transcriptome ridge
echo "=== fulltx ridge ===" | tee -a "$LOG"
$PY -u "$S/module_fulltx_ridge.py" >> "$LOG" 2>&1

# 4) CNV proxy
echo "=== cnv ===" | tee -a "$LOG"
$PY -u "$S/module_cnv_infer.py" >> "$LOG" 2>&1

# 5) spatial subtypes
echo "=== spatial subtype ===" | tee -a "$LOG"
$PY -u "$S/module_spatial_subtype.py" >> "$LOG" 2>&1

# 6) proteomics stub
echo "=== proteomics stub ===" | tee -a "$LOG"
$PY -u "$S/module_proteomics_stub.py" >> "$LOG" 2>&1

# 7) cross-cancer agreement
echo "=== cross cancer ===" | tee -a "$LOG"
$PY -u "$S/module_cross_cancer_eval.py" >> "$LOG" 2>&1

echo "DONE_PARALLEL_MODULES $(date)" | tee -a "$LOG"
