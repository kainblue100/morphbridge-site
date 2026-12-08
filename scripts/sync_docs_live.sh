#!/bin/bash
# Sync latest MorphBridge result JSONs (+ optional figs) into docs/assets for the site.
set -e
BASE=/mnt/storage/bzhang/morphgate/results/cellfield
SITE=/mnt/storage/bzhang/morphbridge-site
ASSETS=$SITE/docs/assets
PY=/home/bzhang/miniforge3/envs/ghist/bin/python
mkdir -p "$ASSETS" "$ASSETS/figures/hexsift_annot"

# rebuild e2e_all5_summary from whatever tag summaries exist
$PY - <<'PY'
import json
from pathlib import Path
from datetime import datetime, timezone
base = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
rows = []
best_tag, best_pcc = None, -1.0
for tag in "luad hlca_core hlca_full luca_core luca_ext".split():
    p = base / f"e2e_hexsift_{tag}" / "summary.json"
    if not p.exists():
        continue
    d = json.loads(p.read_text())
    row = {
        "tag": tag,
        "run_id": d.get("run_id") or f"e2e_hexsift_{tag}",
        "pcc_mean": d.get("pcc_mean"),
        "svg50_pcc": d.get("svg50_pcc"),
        "within_type_pcc": d.get("within_type_pcc"),
        "celltype_accuracy": d.get("celltype_accuracy"),
        "celltype_macro_f1": d.get("celltype_macro_f1"),
        "neighbor_delta_corr": d.get("neighbor_delta_corr"),
        "n_train_patches": d.get("n_train_patches"),
        "n_test_patches": d.get("n_test_patches"),
        "holdout_samples": d.get("holdout_samples"),
    }
    if d.get("svg50_meta"):
        row["svg50_n_genes"] = len((d.get("svg50_meta") or {}).get("svg50_gene_ids") or [])
    rows.append(row)
    if d.get("pcc_mean", -1) is not None and d["pcc_mean"] > best_pcc:
        best_pcc = d["pcc_mean"]
        best_tag = tag
# live training status — scan tag header before ep lines (ep is newer in log)
log = base / "e2e_remaining4.log"
running = None
running_ep = None
if log.exists():
    txt = log.read_text(errors="ignore").splitlines()
    # latest tag header in whole tail
    for line in reversed(txt[-200:]):
        if "E2E train label_tag=" in line:
            # === E2E train label_tag=hlca_full ===
            part = line.split("label_tag=", 1)[-1]
            running = part.split()[0].strip().rstrip("=").strip()
            break
    # latest ep after that tag (or overall)
    for line in reversed(txt[-80:]):
        if line.startswith("ep "):
            running_ep = line.strip()
            break
    # if last event after tag is DONE_E2E / RESULT, clear running
    if running:
        after = False
        finished = False
        for line in txt[-200:]:
            if f"label_tag={running}" in line:
                after = True
                finished = False
                continue
            if not after:
                continue
            if line.startswith("DONE_E2E") or line.startswith("RESULT "):
                finished = True
            if "E2E train label_tag=" in line and f"label_tag={running}" not in line:
                break
        if finished:
            running = None
beat = base / "e2e_beat_ghist" / "summary.json"
beat_log = base / "e2e_beat_ghist.log"
beat_status = "pending"
if beat.exists():
    beat_status = "done"
elif beat_log.exists() and "start beat-ghist" in beat_log.read_text(errors="ignore"):
    beat_status = "running"
elif beat_log.exists():
    beat_status = "waiting"

stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
svg_meta = None
svg_path = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/svg50_gene_ids.json")
if svg_path.exists():
    svg_meta = json.loads(svg_path.read_text())
elif rows:
    # fall back to first enriched tag summary
    for tag in "luad hlca_core hlca_full luca_core luca_ext".split():
        p = base / f"e2e_hexsift_{tag}" / "summary.json"
        if p.exists():
            dd = json.loads(p.read_text())
            if dd.get("svg50_meta"):
                svg_meta = dd["svg50_meta"]
                break
beat_blob = None
if beat.exists():
    bd = json.loads(beat.read_text())
    beat_blob = {
        "run_id": bd.get("run_id") or "e2e_beat_ghist",
        "pcc_mean": bd.get("pcc_mean"),
        "svg50_pcc": bd.get("svg50_pcc"),
        "celltype_accuracy": bd.get("celltype_accuracy"),
        "celltype_macro_f1": bd.get("celltype_macro_f1"),
        "status": "done",
    }
out = {
    "updated_at": stamp,
    "run_id": f"e2e_all5_snapshot_{stamp}",
    "protocol": "E2E UNI last-6 vs CELLxGENE refs on HEX-SIFT packs; whole-sample holdout No17+TSU-41",
    "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66, "top_svg_pcc": 0.70},
    "best_tag": best_tag,
    "best_pcc": best_pcc if best_tag else None,
    # kept for backward compat only — UI must NOT use this as cross-task win/lose
    "beats_ghist_spot_pcc": False,
    "beats_ghist_note": "Do not compare lung Xenium SC PCC to Fu GHIST breast HER2ST spot 0.16",
    "running_tag": running,
    "running_last_ep": running_ep,
    "beat_ghist_status": beat_status,
    "beat_ghist": beat_blob,
    "svg50_meta": svg_meta,
    "results": rows,
}
(base / "e2e_all5_summary.json").write_text(json.dumps(out, indent=2))
Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/e2e_all5_summary.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2)[:1200])
PY

# copy module summaries
cp -f "$BASE/e2e_all5_summary.json" "$ASSETS/e2e_all5_summary.json"
for name in fulltx_ridge cnv_infer spatial_subtype proteomics_stub cross_cancer cxg_hlca_celltype50; do
  if [ -f "$BASE/$name/summary.json" ]; then
    cp -f "$BASE/$name/summary.json" "$ASSETS/${name}_summary.json"
  fi
done
# hex sift compare
if [ -f "$BASE/../.." ]; then true; fi
if [ -f /mnt/storage/bzhang/CellField/data/comparison_fixed/summary.json ]; then
  $PY /mnt/storage/bzhang/morphbridge-site/scripts/publish_morphbridge_compare.py || true
fi
# live status blob
$PY - <<'PY'
import json, os, subprocess
from datetime import datetime, timezone
from pathlib import Path
assets = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets")
status = {
  "updated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
  "gpu": [],
  "jobs": [],
}
try:
  out = subprocess.check_output(
    ["nvidia-smi", "--query-gpu=index,memory.used,utilization.gpu", "--format=csv,noheader"],
    text=True,
  )
  for line in out.strip().splitlines():
    parts = [p.strip() for p in line.split(",")]
    if len(parts) >= 3:
      status["gpu"].append({"index": parts[0], "memory": parts[1], "util": parts[2]})
except Exception as e:
  status["gpu_error"] = str(e)
# processes
try:
  ps = subprocess.check_output(["ps", "-ef"], text=True)
  keys = ["train_e2e_hexsift", "train_e2e_beat_ghist", "launch_e2e_remaining", "launch_beat_ghist", "parallel_modules"]
  for line in ps.splitlines():
    if any(k in line for k in keys) and "grep" not in line:
      status["jobs"].append(" ".join(line.split()[7:])[:160])
except Exception:
  pass
# module presence
mods = {}
for name in ["e2e_all5_summary","hexsift_multi_compare_summary","fulltx_ridge_summary","cnv_infer_summary","spatial_subtype_summary","proteomics_stub_summary","cross_cancer_summary","cxg_hlca_celltype50_summary"]:
  mods[name] = (assets / f"{name}.json").exists()
status["assets"] = mods
(assets / "live_status.json").write_text(json.dumps(status, indent=2))
print("live_status", status["updated_at"], "jobs", len(status["jobs"]))
PY

echo "SYNC_DOCS_OK $(date -u +%Y-%m-%dT%H:%M:%SZ)"
