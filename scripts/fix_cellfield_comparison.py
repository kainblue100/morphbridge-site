#!/usr/bin/env python3
"""MorphBridge multi-sample HEX-SIFT H&E label QA (does NOT edit CellField pages).

Fixes MorphBridge's own prior mistakes:
1) H&E overlay must use HEX-SIFT he_aligned + coords (same sample) — no bbox hack, no wrong slide.
2) Cell types from CXG h5ad fine labels (HLCA cell_type ~40–50), not 10 GT / 9 markers.
3) Multiple samples (not only No16).

Figures → CellField/data/comparison_fixed (shared cache) then publish_morphbridge_compare.py
copies into morphbridge-site/docs/. Never patches CellField comparison.html.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile

HEX = Path("/mnt/storage/bzhang/morphgate/results/hexsift")
PACK = Path("/mnt/storage/bzhang/CellField/data/xenium_hexsift")
OUT = Path("/mnt/storage/bzhang/CellField/data/comparison_fixed")
SITE_DOCS = Path("/mnt/storage/bzhang/morphbridge-site/docs")
# multi-sample set (train-like + holdout exemplars)
SAMPLES = [
    "Xenium_LUAD_No14",
    "Xenium_LUAD_No16",
    "Xenium_LUAD_No17",
    "Xenium_LUAD_No3",
    "Xenium_TSU-25",
    "Xenium_TSU-41",
]
# prefer ~50-class HLCA cell_type if present; else fine hlca (~23–25)
LABEL_CANDIDATES = [
    "type_fine_hlca_celltype.npy",  # optional 50-class
    "type_fine_hlca_full.npy",
    "type_fine_hlca_core.npy",
    "type_fine_luad.npy",
]


def read_he(folder: str):
    path = HEX / folder / "final" / "he_aligned.ome.tif"
    he = tifffile.imread(path)
    if he.ndim == 3 and he.shape[0] in (1, 3) and he.shape[-1] not in (3, 4):
        he = np.transpose(he, (1, 2, 0))
    if he.ndim == 2:
        he = np.stack([he] * 3, -1)
    if he.shape[-1] > 3:
        he = he[..., :3]
    if he.dtype != np.uint8:
        he = np.clip(he, 0, 255).astype(np.uint8)
    return np.ascontiguousarray(he)


def pick_labels(sample: Path):
    for name in LABEL_CANDIDATES:
        p = sample / name
        if p.exists():
            lab = np.load(p, allow_pickle=True).astype(str)
            return lab, name
    raise FileNotFoundError(sample)


def in_bounds(coords, H, W, margin=2):
    x, y = coords[:, 0], coords[:, 1]
    return (x >= margin) & (y >= margin) & (x < W - margin) & (y < H - margin)


def plot_sample(folder: str, max_points: int = 12000):
    sample = PACK / folder
    he = read_he(folder)
    H, W = he.shape[:2]
    coords = np.load(sample / "coords.npy").astype(np.float32)
    lab, lab_src = pick_labels(sample)
    ok = in_bounds(coords, H, W)
    frac_out = float((~ok).mean())
    coords = coords[ok]
    lab = lab[ok]
    # subsample for plot
    rng = np.random.RandomState(0)
    if len(coords) > max_points:
        idx = rng.choice(len(coords), max_points, replace=False)
        coords, lab = coords[idx], lab[idx]
    types = sorted(set(lab.tolist()))
    # downsample HE
    step = max(1, max(H, W) // 2200)
    he_ds = he[::step, ::step]
    cmap = plt.cm.get_cmap("tab20", max(len(types), 1))
    fig, ax = plt.subplots(1, 1, figsize=(10, 8))
    ax.imshow(he_ds)
    for i, t in enumerate(types):
        m = lab == t
        if not m.any():
            continue
        ax.scatter(
            coords[m, 0] / step,
            coords[m, 1] / step,
            s=1.5,
            c=[cmap(i % 20)],
            label=t if i < 25 else None,
            alpha=0.65,
            rasterized=True,
        )
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlim(0, he_ds.shape[1])
    ax.set_ylim(he_ds.shape[0], 0)
    ax.set_title(f"{folder} | {lab_src} | n_types={len(types)} | out_of_he={frac_out:.3f}")
    if len(types) <= 25:
        ax.legend(markerscale=4, fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    out_png = OUT / f"annot_he_{folder}.png"
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    plt.close(fig)
    # also copy key samples into docs
    return {
        "folder": folder,
        "he_shape": [int(H), int(W)],
        "n_cells_in": int(ok.sum()),
        "n_cells_out": int((~ok).sum()),
        "frac_out_of_he": frac_out,
        "label_file": lab_src,
        "n_types": len(types),
        "types": types,
        "figure": str(out_png),
    }


def audit_old_mismatch():
    """Document why old CellField overlay was wrong."""
    old_he = Path("/home/bzhang/GHIST/takano/data_processing_HEX/he_aligned.ome.tif")
    old_coords = Path("/mnt/storage/bzhang/CellField/data/xenium_luad_uni/coords.npy")
    no16_he = HEX / "Xenium_LUAD_No16" / "final" / "he_aligned.ome.tif"
    no17_he = HEX / "Xenium_LUAD_No17" / "final" / "he_aligned.ome.tif"
    info = {"old_he": str(old_he), "exists": old_he.exists()}
    if old_he.exists():
        he = tifffile.imread(old_he)
        if he.ndim == 3 and he.shape[0] in (1, 3):
            info["old_he_shape_CHW"] = list(he.shape)
            H, W = he.shape[1], he.shape[2]
        else:
            info["old_he_shape"] = list(he.shape)
            H, W = he.shape[0], he.shape[1]
        if old_coords.exists():
            c = np.load(old_coords)
            ok = in_bounds(c, H, W)
            info["old_coords_on_old_he_frac_out"] = float((~ok).mean())
            info["old_coords_bbox"] = {
                "xmin": float(c[:, 0].min()),
                "xmax": float(c[:, 0].max()),
                "ymin": float(c[:, 1].min()),
                "ymax": float(c[:, 1].max()),
            }
            info["note"] = (
                "xenium_luad_uni is prepared from Xenium_LUAD_No16, but GHIST he_aligned.ome.tif "
                "matches No17 pixel size/shape — bbox affine cannot fix wrong-slide registration."
            )
    for tag, p in [("No16_hexsift", no16_he), ("No17_hexsift", no17_he)]:
        if p.exists():
            he = tifffile.imread(p)
            info[tag] = list(he.shape)
    return info


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    old_audit = audit_old_mismatch()
    print("OLD AUDIT", json.dumps(old_audit, indent=2), flush=True)
    samples = []
    for folder in SAMPLES:
        if not (PACK / folder / "coords.npy").exists():
            print("skip missing", folder, flush=True)
            continue
        if not (HEX / folder / "final" / "he_aligned.ome.tif").exists():
            print("skip no HE", folder, flush=True)
            continue
        print("===", folder, flush=True)
        samples.append(plot_sample(folder))
        print(samples[-1], flush=True)
    summary = {
        "protocol": "MorphBridge HEX-SIFT multi-sample overlays; CXG fine labels (does not edit CellField HTML)",
        "old_audit": old_audit,
        "samples": samples,
        "n_samples": len(samples),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    mirror = Path("/mnt/storage/bzhang/morphbridge-site/data/hexsift_multi_compare_summary.json")
    if mirror.parent.exists():
        mirror.write_text(json.dumps(summary, indent=2))
    # publish into MorphBridge docs if helper present
    pub = Path("/mnt/storage/bzhang/morphbridge-site/scripts/publish_morphbridge_compare.py")
    if pub.exists():
        import runpy
        runpy.run_path(str(pub), run_name="__main__")
    print("DONE_MORPHBRIDGE_COMPARE_FIXED", flush=True)


if __name__ == "__main__":
    main()
