#!/usr/bin/env python3
"""Publish MorphBridge (not CellField) multi-sample HEX-SIFT compare assets into docs/."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

SRC = Path("/mnt/storage/bzhang/CellField/data/comparison_fixed")  # figures already generated
SITE = Path("/mnt/storage/bzhang/morphbridge-site")
# also write local workspace mirror if present
LOCAL = Path("/mnt/storage/bzhang/morphbridge-site")
FIG = SITE / "docs" / "assets" / "figures" / "hexsift_annot"
ASSETS = SITE / "docs" / "assets"
OUT_JSON = ASSETS / "hexsift_multi_compare_summary.json"

SAMPLES_ORDER = [
    "Xenium_LUAD_No14",
    "Xenium_LUAD_No16",
    "Xenium_LUAD_No17",
    "Xenium_LUAD_No3",
    "Xenium_TSU-25",
    "Xenium_TSU-41",
]


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    raw = json.loads((SRC / "summary.json").read_text())
    # strip CellField-centric wording; MorphBridge owns this QA
    samples = []
    for s in raw.get("samples", []):
        src_png = Path(s["figure"])
        name = f"annot_he_{s['folder']}.png"
        dst = FIG / name
        if src_png.exists():
            shutil.copy2(src_png, dst)
        samples.append({
            "folder": s["folder"],
            "n_types": s["n_types"],
            "label_file": s["label_file"],
            "n_cells_in": s["n_cells_in"],
            "frac_out_of_he": s["frac_out_of_he"],
            "he_shape": s["he_shape"],
            "figure": f"assets/figures/hexsift_annot/{name}",
            "types": s.get("types", []),
        })
    out = {
        "protocol": "MorphBridge HEX-SIFT multi-sample H&E overlays with HLCA cell_type fine labels (~40)",
        "corrections_vs_prior_single_slide_page": [
            "Same-sample HEX-SIFT he_aligned + coords (no wrong-slide / no bbox affine)",
            "CXG HLCA cell_type fine labels (~38–42 classes), not 9–10 marker/GT classes",
            "Multiple samples (No14/16/17/No3/TSU-25/TSU-41), not only No16",
        ],
        "old_audit_reference_only": raw.get("old_audit"),
        "n_samples": len(samples),
        "samples": samples,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    # local data copy
    (SITE / "data" / "hexsift_multi_compare_summary.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT_JSON, "figs", len(list(FIG.glob('*.png'))), flush=True)
    print("DONE_PUBLISH_MORPHBRIDGE_COMPARE", flush=True)


if __name__ == "__main__":
    main()
