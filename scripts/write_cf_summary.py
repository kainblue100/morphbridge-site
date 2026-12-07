#!/usr/bin/env python3
import json
import re
from pathlib import Path

out = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
site = Path("/mnt/storage/bzhang/morphbridge-site/data")
summary = {
    "updated": "2026-12-04",
    "published_ghist": {"pcc_mean": 0.16, "svg_pcc": 0.27, "hvg_pcc": 0.20},
    "morphbridge_x_ctranspath_open": {"pcc_mean": 0.0944, "svg_pcc": 0.2473},
    "cellfield_her2st_v4_densenet_spot_as_node": {
        "pcc_mean": 0.2096,
        "svg_pcc": 0.2732,
        "hvg_pcc": 0.1998,
        "per_fold_pcc": [0.4660, 0.1356, -0.0252, 0.2621],
        "caveat": "spot-as-node; high fold variance",
    },
    "status": {
        "her2st_ctrans_cpu": "running",
        "xenium_uni_full_gpu": "waiting_for_gpu",
        "xenium_cpu_smoke": "done",
    },
}

smoke = out / "logs" / "xenium_cpu_smoke.log"
if smoke.exists():
    t = smoke.read_text()
    m = re.search(r"per-gene pcc mean: ([0-9.]+).*median: ([0-9.]+)", t)
    if m:
        summary["xenium_uni_cpu_smoke"] = {
            "pcc_mean": float(m.group(1)),
            "pcc_median": float(m.group(2)),
            "note": "12k-cell subset, 80 epochs, d_hidden=128, CPU; early signal only",
        }

for name in ["her2st_ctrans_fast.log", "her2st_ctrans_cpu.log", "her2st_ctrans_latest.log"]:
    hc = out / "logs" / name if name.endswith(".log") and "latest" not in name else out / name
    if name == "her2st_ctrans_latest.log":
        hc = out / "her2st_ctrans_latest.log"
    elif name.endswith(".log"):
        hc = out / "logs" / name
    if not hc.exists():
        continue
    t = hc.read_text()
    r = {}
    for k, p in [
        ("pcc_mean", r"pcc_mean:\s*([0-9.+-]+)"),
        ("svg_pcc", r"svg_pcc:\s*([0-9.+-]+)"),
        ("hvg_pcc", r"hvg_pcc:\s*([0-9.+-]+)"),
    ]:
        mm = re.search(p, t)
        if mm:
            r[k] = float(mm.group(1))
    if r:
        r["note"] = f"Wang 4-fold; CTransPath 768-d; spot-as-node; source={name}"
        summary["her2st_ctrans"] = r
        summary["status"]["her2st_ctrans_cpu"] = "done"
        break

out.mkdir(parents=True, exist_ok=True)
(out / "CELLFIELD_SUMMARY.json").write_text(json.dumps(summary, indent=2))
site.mkdir(parents=True, exist_ok=True)
(site / "CELLFIELD_SUMMARY.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
