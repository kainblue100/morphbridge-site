#!/bin/bash
set -e
SITE=/mnt/storage/bzhang/morphbridge-site
cp /tmp/mb_home.html "$SITE/docs/index.html"
cp /tmp/mb_results.html "$SITE/docs/results/index.html"
cp /tmp/mb_compare.html "$SITE/docs/compare/index.html"
cp /tmp/mb_modules.html "$SITE/docs/modules/index.html"
cp /tmp/live.js "$SITE/docs/assets/live.js"
cp /tmp/sync_docs_live.sh /tmp/watch_sync_docs.sh /tmp/publish_morphbridge_compare.py "$SITE/scripts/"
chmod +x "$SITE/scripts/sync_docs_live.sh" "$SITE/scripts/watch_sync_docs.sh"
pkill -f watch_sync_docs.sh 2>/dev/null || true
bash "$SITE/scripts/sync_docs_live.sh"
nohup bash "$SITE/scripts/watch_sync_docs.sh" >/dev/null 2>&1 &
echo WATCH_PID $!
sleep 1
ls "$SITE/docs/assets/"*summary.json "$SITE/docs/assets/live_status.json" 2>/dev/null | head -30
/home/bzhang/miniforge3/envs/ghist/bin/python - <<'PY'
import json
from pathlib import Path
p=Path('/mnt/storage/bzhang/morphbridge-site/docs/assets/e2e_all5_summary.json')
d=json.loads(p.read_text())
print('updated', d.get('updated_at'), 'best', d.get('best_tag'), 'n', len(d.get('results') or []))
for r in d.get('results') or []:
    print(r['tag'], round(r['pcc_mean'],4), round(r['celltype_accuracy'],4))
print('live', Path('/mnt/storage/bzhang/morphbridge-site/docs/assets/live_status.json').exists())
PY
