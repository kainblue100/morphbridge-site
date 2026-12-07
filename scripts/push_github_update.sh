#!/bin/bash
set -euo pipefail
BUNDLE=/tmp/morphbridge-site.bundle
WORKDIR=/tmp/morphbridge-site-push
eval "$(python3 - <<'PY'
from pathlib import Path
import shlex
p = Path.home() / '.git-credentials'
for line in p.read_text().splitlines():
    if 'github.com' in line and '://' in line and '@' in line:
        mid = line.split('://',1)[1]
        userpass,_=mid.split('@',1)
        user,token=userpass.split(':',1)
        print(f'GH_USER={shlex.quote(user)}')
        print(f'GH_TOKEN={shlex.quote(token)}')
        break
PY
)"
rm -rf "$WORKDIR"
git clone "$BUNDLE" "$WORKDIR"
cd "$WORKDIR"
git checkout main
git remote remove origin 2>/dev/null || true
git remote add origin "https://${GH_USER}:${GH_TOKEN}@github.com/kainblue100/morphbridge-site.git"
git push -u origin main
git remote set-url origin "https://github.com/kainblue100/morphbridge-site.git"
echo PUSHED
unset GH_TOKEN GH_USER
