#!/bin/bash
# Create/push kainblue100/morphbridge-site using stored git credentials (never echo token).
set -euo pipefail
export PATH="/tmp/gh_2.62.0_linux_amd64/bin:$PATH"
SITE=/mnt/storage/bzhang/morphbridge-site
cd "$SITE"

# auth gh from credential store without printing secrets
if ! gh auth status -h github.com >/dev/null 2>&1; then
  python3 - <<'PY' | gh auth login --hostname github.com --with-token
from pathlib import Path
p = Path.home() / ".git-credentials"
for line in p.read_text().splitlines():
    line = line.strip()
    if "github.com" not in line:
        continue
    # https://user:token@github.com
    if "://" in line and "@" in line:
        mid = line.split("://", 1)[1]
        userpass, _ = mid.split("@", 1)
        if ":" in userpass:
            print(userpass.split(":", 1)[1])
            break
PY
fi
gh auth status -h github.com

# ensure repo exists (public for GitHub Pages)
if ! git ls-remote git@github.com:kainblue100/morphbridge-site.git HEAD >/dev/null 2>&1; then
  gh repo create kainblue100/morphbridge-site --public --description "MorphBridge report site: fair H&E→ST compare vs GHIST + CellField single-cell figures" --disable-wiki --disable-issues || true
fi

# git setup
if [ ! -d .git ]; then
  git init -b main
fi
git config user.name kainblue100
git config user.email kainblue100@users.noreply.github.com

git remote remove origin 2>/dev/null || true
git remote add origin git@github.com:kainblue100/morphbridge-site.git

git add -A
git status --short | head -80
if ! git diff --cached --quiet || ! git diff --quiet || [ -n "$(git ls-files --others --exclude-standard)" ]; then
  git commit -m "$(cat <<'EOF'
Publish MorphBridge site with CellField results and triple Xenium compares.

EOF
)" || git commit -m "Publish MorphBridge site with CellField results and triple Xenium compares." || true
fi

# if history exists from local sync, just push
git branch -M main
git push -u origin main

# enable Pages from /docs
gh api -X PUT "repos/kainblue100/morphbridge-site/pages" \
  -f build_type=legacy \
  -f source='{"branch":"main","path":"/docs"}' \
  || gh api -X POST "repos/kainblue100/morphbridge-site/pages" \
       -f build_type=legacy \
       -F source[branch]=main -F source[path]=/docs \
  || true

echo "REPO=https://github.com/kainblue100/morphbridge-site"
echo "PAGES=https://kainblue100.github.io/morphbridge-site/"
gh api "repos/kainblue100/morphbridge-site/pages" --jq '{html_url:.html_url,status:.status,source:.source}' 2>/dev/null || true
