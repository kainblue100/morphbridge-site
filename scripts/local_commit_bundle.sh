#!/bin/bash
set -euo pipefail
cd /e/ongoing-ppt/morphbridge-site
export GIT_AUTHOR_NAME=kainblue100 GIT_AUTHOR_EMAIL=kainblue100@users.noreply.github.com
export GIT_COMMITTER_NAME=kainblue100 GIT_COMMITTER_EMAIL=kainblue100@users.noreply.github.com
git add -A
git commit -m "Add Xenium sample-holdout CT+residual results and update Results page." || true
git log -1 --oneline
git bundle create /e/ongoing-ppt/morphbridge-site.bundle --all
ls -lh /e/ongoing-ppt/morphbridge-site.bundle
