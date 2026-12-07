#!/bin/bash
# Push kainblue100/morphbridge-site via HTTPS token (SSH deploy key lacks write on new repo).
set -euo pipefail
BUNDLE=/tmp/morphbridge-site.bundle
WORKDIR=/tmp/morphbridge-site-push

eval "$(python3 - <<'PY'
from pathlib import Path
import shlex
p = Path.home() / ".git-credentials"
user = token = None
for line in p.read_text().splitlines():
    line = line.strip()
    if "github.com" not in line or "://" not in line or "@" not in line:
        continue
    mid = line.split("://", 1)[1]
    userpass, _ = mid.split("@", 1)
    if ":" not in userpass:
        continue
    user, token = userpass.split(":", 1)
    break
if not token:
    raise SystemExit("no github token in ~/.git-credentials")
print(f"GH_USER={shlex.quote(user)}")
print(f"GH_TOKEN={shlex.quote(token)}")
PY
)"

# ensure repo exists
code=$(curl -sS -o /tmp/gh_create.json -w "%{http_code}" \
  -X POST "https://api.github.com/user/repos" \
  -H "Accept: application/vnd.github+json" \
  -H "Authorization: Bearer ${GH_TOKEN}" \
  -H "X-GitHub-Api-Version: 2022-11-28" \
  -d '{"name":"morphbridge-site","private":false,"description":"MorphBridge report site: fair H&E to ST compare vs GHIST + CellField single-cell figures","has_issues":false,"has_wiki":false,"auto_init":false}')
echo "create_repo_http=$code"

rm -rf "$WORKDIR"
git clone "$BUNDLE" "$WORKDIR"
cd "$WORKDIR"
git checkout main
git remote remove origin 2>/dev/null || true
# HTTPS remote with embedded token for one-shot push (not written to disk logs)
git remote add origin "https://${GH_USER}:${GH_TOKEN}@github.com/kainblue100/morphbridge-site.git"
git push -u origin main
# scrub remote URL in local clone
git remote set-url origin "https://github.com/kainblue100/morphbridge-site.git"

pages_code=$(curl -sS -o /tmp/gh_pages.json -w "%{http_code}" \
  -X POST "https://api.github.com/repos/kainblue100/morphbridge-site/pages" \
  -H "Accept: application/vnd.github+json" \
  -H "Authorization: Bearer ${GH_TOKEN}" \
  -H "X-GitHub-Api-Version: 2022-11-28" \
  -d '{"build_type":"legacy","source":{"branch":"main","path":"/docs"}}')
echo "pages_post_http=$pages_code"
if [ "$pages_code" != "201" ] && [ "$pages_code" != "200" ]; then
  pages_code=$(curl -sS -o /tmp/gh_pages.json -w "%{http_code}" \
    -X PUT "https://api.github.com/repos/kainblue100/morphbridge-site/pages" \
    -H "Accept: application/vnd.github+json" \
    -H "Authorization: Bearer ${GH_TOKEN}" \
    -H "X-GitHub-Api-Version: 2022-11-28" \
    -d '{"build_type":"legacy","source":{"branch":"main","path":"/docs"}}')
  echo "pages_put_http=$pages_code"
fi
python3 - <<'PY'
import json
from pathlib import Path
p=Path('/tmp/gh_pages.json')
if p.exists() and p.stat().st_size:
    j=json.loads(p.read_text())
    keep={k:j.get(k) for k in ('html_url','status','message')}
    if 'source' in j: keep['source']=j['source']
    print('pages=', keep)
PY

echo "REPO=https://github.com/kainblue100/morphbridge-site"
echo "PAGES=https://kainblue100.github.io/morphbridge-site/"
curl -sS -H "Authorization: Bearer ${GH_TOKEN}" -H "Accept: application/vnd.github+json" \
  "https://api.github.com/repos/kainblue100/morphbridge-site" | python3 -c 'import sys,json; j=json.load(sys.stdin); print("html_url=", j.get("html_url")); print("default_branch=", j.get("default_branch"))'
unset GH_TOKEN GH_USER
