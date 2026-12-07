#!/bin/bash
set -euo pipefail
eval "$(python3 - <<'PY'
from pathlib import Path
import shlex
p = Path.home() / '.git-credentials'
for line in p.read_text().splitlines():
    if 'github.com' in line and '://' in line and '@' in line:
        mid = line.split('://',1)[1]
        userpass,_=mid.split('@',1)
        user,token=userpass.split(':',1)
        print(f'GH_TOKEN={shlex.quote(token)}')
        break
PY
)"
echo === pages config ===
curl -sS -H "Authorization: Bearer $GH_TOKEN" -H "Accept: application/vnd.github+json" \
  https://api.github.com/repos/kainblue100/morphbridge-site/pages | python3 -m json.tool
echo === builds ===
curl -sS -H "Authorization: Bearer $GH_TOKEN" -H "Accept: application/vnd.github+json" \
  https://api.github.com/repos/kainblue100/morphbridge-site/pages/builds | python3 -m json.tool | head -60
echo === tree docs ===
curl -sS -H "Authorization: Bearer $GH_TOKEN" -H "Accept: application/vnd.github+json" \
  "https://api.github.com/repos/kainblue100/morphbridge-site/contents/docs?ref=main" | python3 -c 'import sys,json; print([x["name"] for x in json.load(sys.stdin)])'
unset GH_TOKEN
