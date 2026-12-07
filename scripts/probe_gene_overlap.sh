#!/bin/bash
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
from pathlib import Path
root=Path('/mnt/storage/bzhang/CellField/data/xenium_multi')
sets=[]
for p in sorted(root.iterdir()):
    if (p/'genes.txt').exists():
        g=set((p/'genes.txt').read_text().splitlines())
        sets.append((p.name,g))
        print(p.name, len(g))
inter=set.intersection(*[g for _,g in sets])
print('intersection', len(inter))
keys=['SFTPC','SFTPB','NAPSA','NKX2-1','EPCAM','KRT7','KRT8','SCGB1A1','SCGB3A1','MUC5B','FOXJ1','CD3E','CD3D','CD8A','CD4','TRAC','CD19','MS4A1','CD79A','CD79B','CD68','CD14','LYZ','ITGAM','CSF1R','TPSAB1','TPSB2','KIT','CPA3','COL1A1','COL1A2','DCN','PDGFRB','LUM','COL3A1','PECAM1','VWF','CDH5','CLDN5','NKG7','GNLY','KLRD1','NCAM1','PTPRC','CD163','MARCO','C1QA','MS4A2','FCER1G','ACTA2','TAGLN','PDGFRA','CLDN5','CD34']
print('present', [g for g in keys if g in inter])
print('absent', [g for g in keys if g not in inter])
# show a few immune-like genes in intersection
imm=[g for g in sorted(inter) if g.startswith('CD') or g.startswith('SFT') or 'COL' in g]
print('cd/sft/col', imm[:80])
PY
