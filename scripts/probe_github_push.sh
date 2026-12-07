#!/bin/bash
set -e
echo === tokens ===
[ -n "${GITHUB_TOKEN:-}" ] && echo HAS_GITHUB_TOKEN || echo NO_GITHUB_TOKEN
[ -n "${GH_TOKEN:-}" ] && echo HAS_GH_TOKEN || echo NO_GH_TOKEN
ls ~/.config/gh 2>/dev/null || true
echo === remotes ===
git ls-remote git@github.com:kainblue100/CellField.git HEAD 2>&1 | head -3
git ls-remote git@github.com:kainblue100/morphbridge-site.git HEAD 2>&1 | head -5
echo === site git ===
cd /mnt/storage/bzhang/morphbridge-site
git remote -v || true
git status -sb | head -20
echo === pub keys hint ===
head -c 80 ~/.ssh/id_ed25519.pub; echo
