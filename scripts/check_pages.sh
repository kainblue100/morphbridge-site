#!/bin/bash
curl -sS -H "Accept: application/vnd.github+json" https://api.github.com/repos/kainblue100/morphbridge-site/pages | python3 -m json.tool | head -40
echo === site ===
curl -sS -I --connect-timeout 15 https://kainblue100.github.io/morphbridge-site/ | head -12
echo === results ===
curl -sS -I --connect-timeout 15 https://kainblue100.github.io/morphbridge-site/results/ | head -12
echo === compare ===
curl -sS -I --connect-timeout 15 https://kainblue100.github.io/morphbridge-site/compare/ | head -12
