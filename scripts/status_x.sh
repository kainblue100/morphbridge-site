#!/bin/bash
echo ===MATS===
ls /mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/hovernet/pred_*/mat/*.mat 2>/dev/null | wc -l
ls /mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/hovernet/pred_*/mat/*.mat 2>/dev/null | xargs -n1 basename 2>/dev/null
echo ===NUC===
ls /mnt/storage/bzhang/morphgate/results/morphbridge_x/composition_nuclei/*.npy 2>/dev/null | wc -l
echo ===JOBS===
pgrep -af 'run_infer|train_fusion|embed_ctrans|p0_hovernet|p345_fusion' | grep -v pgrep | head -20 || true
echo ===SUMMARY===
cat /mnt/storage/bzhang/morphbridge-site/data/MORPHBRIDGE_X_SUMMARY.json 2>/dev/null
echo
echo ===CTRANS===
/home/bzhang/annotile-env/bin/python - <<'PY'
import json
from pathlib import Path
p=Path('/mnt/storage/bzhang/morphgate/results/morphbridge_x/HER2ST_ctranspath_vs_ghist.json')
d=json.loads(p.read_text())
m=d['datasets']['HER2ST']['methods']['morphbridge_open']
print('open', round(m['pcc_mean'],4), round(m['svg_pcc'],4))
PY
echo ===FUSION===
/home/bzhang/annotile-env/bin/python - <<'PY'
import json
from pathlib import Path
p=Path('/mnt/storage/bzhang/morphgate/results/morphbridge_x/HER2ST_fusion_avgexp.json')
d=json.loads(p.read_text())
folds=d.get('folds',[])
macro=sum(f['test_pcc'] for f in folds)/len(folds) if folds else None
print('pooled', round(d.get('pcc_mean',0),4), 'fold_macro', None if macro is None else round(macro,4), 'svg', round(d.get('svg_pcc',0),4))
PY
echo ===LITE===
/home/bzhang/annotile-env/bin/python - <<'PY'
import json
from pathlib import Path
p=Path('/mnt/storage/bzhang/morphgate/results/morphbridge_x/official_ghist/HER2ST_official_lite.json')
d=json.loads(p.read_text())
folds=d.get('folds',[])
macro=sum(f['test_pcc'] for f in folds)/len(folds) if folds else None
print('pooled', round(d.get('pcc_mean',0),4), 'fold_macro', None if macro is None else round(macro,4), 'svg', round(d.get('svg_pcc',0),4))
PY
echo ===LOGS===
tail -n 8 /mnt/storage/bzhang/morphbridge-site/logs/p0_hovernet_all_watch.log 2>/dev/null
echo ---
tail -n 8 /mnt/storage/bzhang/morphbridge-site/logs/p345_fusion_ctrans_watch.log 2>/dev/null
echo ---
tail -n 8 /mnt/storage/bzhang/morphbridge-site/logs/p345_fusion_ctrans.log 2>/dev/null
echo ===EMBED===
ls /mnt/storage/bzhang/morphgate/results/embed_ctranspath/*.npy 2>/dev/null | wc -l
ls /mnt/storage/bzhang/morphgate/results/embed_densenet121/*.npy 2>/dev/null | wc -l
