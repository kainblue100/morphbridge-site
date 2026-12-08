#!/usr/bin/env python3
"""CUR-01 / M01: trace H&E wedge/stripe artifacts and write per-sample QC packs.

For each sample, save:
  - thumb_raw.png          (input H&E before HEX-SIFT)
  - thumb_aligned.png      (HEX-SIFT he_aligned.ome.tif, CHW→HWC)
  - thumb_aligned_as_is.png (no channel transpose — decode probe)
  - thumb_plot_downsample.png (same stride as annot overlays)
  - thumb_coords.png       (aligned + coords; bbox-in only, not pass)
  - qc.json                (metrics + first-failure stage guess)

Does NOT claim registration pass from frac_out_of_he==0.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

HE_DIR = Path("/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Xenium_HE")
HEX = Path("/mnt/storage/bzhang/morphgate/results/hexsift")
PACK = Path("/mnt/storage/bzhang/CellField/data/xenium_hexsift")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/he_qc")
SITE = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/figures/he_qc")
SAMPLES = [
    "Xenium_LUAD_No14",
    "Xenium_LUAD_No16",
    "Xenium_LUAD_No17",
    "Xenium_LUAD_No3",
    "Xenium_TSU-25",
    "Xenium_TSU-41",
]
RUN_ID = datetime.now(timezone.utc).strftime("heqc_%Y%m%dT%H%MZ")


def he_input(folder: str) -> Path:
    return HE_DIR / ("XeniumHE_" + folder.replace("Xenium_", "") + ".tif")


def sha16(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def to_hwc_uint8(arr: np.ndarray, transpose_chw: bool = True) -> np.ndarray:
    x = arr
    if x.ndim == 2:
        x = np.stack([x] * 3, -1)
    elif x.ndim == 3:
        if transpose_chw and x.shape[0] in (1, 3, 4) and x.shape[-1] not in (3, 4):
            x = np.transpose(x, (1, 2, 0))
        if x.shape[-1] > 3:
            x = x[..., :3]
        if x.shape[-1] == 1:
            x = np.repeat(x, 3, axis=-1)
    if x.dtype != np.uint8:
        x = np.clip(x, 0, 255).astype(np.uint8)
    return np.ascontiguousarray(x)


def thumb(he: np.ndarray, max_side: int = 1600) -> np.ndarray:
    H, W = he.shape[:2]
    step = max(1, max(H, W) // max_side)
    return he[::step, ::step]


def black_frac(he: np.ndarray, thr: int = 8) -> float:
    return float((he.mean(-1) <= thr).mean())


def white_frac(he: np.ndarray, thr: int = 245) -> float:
    return float((he.mean(-1) >= thr).mean())


def wedge_score(he: np.ndarray) -> dict:
    """Heuristic: large contiguous near-black regions + corner black triangles."""
    g = he.mean(-1)
    H, W = g.shape
    step = max(1, max(H, W) // 800)
    g = g[::step, ::step]
    h, w = g.shape
    black = g <= 8
    bf = float(black.mean())
    # corner patches
    c = max(8, min(h, w) // 6)
    corners = {
        "tl": float(black[:c, :c].mean()),
        "tr": float(black[:c, -c:].mean()),
        "bl": float(black[-c:, :c].mean()),
        "br": float(black[-c:, -c:].mean()),
    }
    # horizontal / vertical stripe energy via row/col black fractions variance
    row_b = black.mean(1)
    col_b = black.mean(0)
    stripe = float(max(row_b.std(), col_b.std()))
    # suspect if lots of black OR one corner nearly solid black while image not empty
    suspect = bool(bf > 0.08 or max(corners.values()) > 0.55 or stripe > 0.12)
    return {
        "black_frac": bf,
        "white_frac": float((g >= 245).mean()),
        "corner_black": corners,
        "stripe_std": stripe,
        "artifact_suspect": suspect,
    }


def save_thumb(arr: np.ndarray, path: Path, title: str = ""):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.imshow(arr)
    ax.set_xticks([])
    ax.set_yticks([])
    if title:
        ax.set_title(title, fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=120, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def tissue_in_frac(he: np.ndarray, coords: np.ndarray) -> float:
    """Fraction of points on non-white tissue (mean < 235). Not nucleus-in."""
    H, W = he.shape[:2]
    x = np.clip(np.round(coords[:, 0]).astype(np.int64), 0, W - 1)
    y = np.clip(np.round(coords[:, 1]).astype(np.int64), 0, H - 1)
    vals = he[y, x].mean(-1)
    return float((vals < 235).mean())


def process(folder: str) -> dict:
    out_dir = OUT / folder
    site_dir = SITE / folder
    out_dir.mkdir(parents=True, exist_ok=True)
    site_dir.mkdir(parents=True, exist_ok=True)

    raw_p = he_input(folder)
    aligned_p = HEX / folder / "final" / "he_aligned.ome.tif"
    pack = PACK / folder
    coords_p = pack / "coords.npy"

    rec = {
        "folder": folder,
        "run_id": RUN_ID,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "raw_he_path": str(raw_p),
        "aligned_he_path": str(aligned_p),
        "raw_exists": raw_p.exists(),
        "aligned_exists": aligned_p.exists(),
        "stages": {},
        "first_failure_stage": None,
        "registration_pass": False,
        "registration_pass_note": "Never true from bbox-out alone; requires landmark/nucleus QC.",
        "plate_eligible": False,
    }

    # --- stage A: raw H&E decode ---
    if raw_p.exists():
        raw = tifffile.imread(str(raw_p))
        raw_hwc = to_hwc_uint8(raw, transpose_chw=True)
        rec["raw_shape"] = list(raw.shape)
        rec["raw_dtype"] = str(raw.dtype)
        rec["raw_sha16"] = sha16(raw_p)
        raw_met = wedge_score(raw_hwc)
        rec["stages"]["A_raw_decode"] = raw_met
        t = thumb(raw_hwc)
        save_thumb(t, out_dir / "thumb_raw.png", f"{folder} RAW input")
        save_thumb(t, site_dir / "thumb_raw.png", f"{folder} RAW input")
    else:
        rec["stages"]["A_raw_decode"] = {"error": "missing raw HE"}

    # --- stage B: aligned OME decode (with and without CHW transpose) ---
    if aligned_p.exists():
        al = tifffile.imread(str(aligned_p))
        rec["aligned_shape"] = list(al.shape)
        rec["aligned_dtype"] = str(al.dtype)
        rec["aligned_sha16"] = sha16(aligned_p)
        al_hwc = to_hwc_uint8(al, transpose_chw=True)
        al_asis = to_hwc_uint8(al, transpose_chw=False)
        # if as-is looks like CHW misread (tiny width), flag
        met_b = wedge_score(al_hwc)
        met_b_asis = wedge_score(al_asis) if al_asis.ndim == 3 and al_asis.shape[-1] == 3 else {"error": "as-is not HWC3"}
        rec["stages"]["B_aligned_decode_chw_fix"] = met_b
        rec["stages"]["B_aligned_decode_as_is"] = met_b_asis
        t1 = thumb(al_hwc)
        save_thumb(t1, out_dir / "thumb_aligned.png", f"{folder} ALIGNED (CHW→HWC)")
        save_thumb(t1, site_dir / "thumb_aligned.png", f"{folder} ALIGNED (CHW→HWC)")
        if isinstance(met_b_asis, dict) and "error" not in met_b_asis:
            save_thumb(thumb(al_asis), out_dir / "thumb_aligned_as_is.png", f"{folder} ALIGNED as-is")
            save_thumb(thumb(al_asis), site_dir / "thumb_aligned_as_is.png", f"{folder} ALIGNED as-is")

        # --- stage C: plot downsample (annot style) ---
        H, W = al_hwc.shape[:2]
        step = max(1, max(H, W) // 2200)
        he_ds = al_hwc[::step, ::step]
        met_c = wedge_score(he_ds)
        # upsample score already on ds; also compare black frac delta vs full
        met_c["vs_full_black_delta"] = abs(met_c["black_frac"] - met_b["black_frac"])
        rec["stages"]["C_plot_downsample"] = met_c
        save_thumb(he_ds, out_dir / "thumb_plot_downsample.png", f"{folder} plot stride={step}")
        save_thumb(he_ds, site_dir / "thumb_plot_downsample.png", f"{folder} plot stride={step}")

        # coords overlay (debug only)
        if coords_p.exists():
            coords = np.load(coords_p).astype(np.float32)
            ok = (coords[:, 0] >= 2) & (coords[:, 1] >= 2) & (coords[:, 0] < W - 2) & (coords[:, 1] < H - 2)
            frac_out = float((~ok).mean())
            tissue_in = tissue_in_frac(al_hwc, coords[ok]) if ok.any() else float("nan")
            rec["coords_n"] = int(len(coords))
            rec["frac_bbox_out"] = frac_out
            rec["frac_on_nonwhite_tissue"] = tissue_in
            rec["bbox_out_is_not_registration_pass"] = True
            # subsample scatter
            rng = np.random.RandomState(0)
            c = coords[ok]
            if len(c) > 8000:
                c = c[rng.choice(len(c), 8000, replace=False)]
            fig, ax = plt.subplots(figsize=(5.2, 4.2))
            ax.imshow(he_ds)
            ax.scatter(c[:, 0] / step, c[:, 1] / step, s=0.4, c="cyan", alpha=0.35, rasterized=True)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(
                f"{folder} coords · bbox_out={frac_out:.3f} · tissue_in≈{tissue_in:.3f}\n(NOT a registration pass)",
                fontsize=6.5,
            )
            fig.tight_layout()
            fig.savefig(out_dir / "thumb_coords.png", dpi=120, bbox_inches="tight")
            fig.savefig(site_dir / "thumb_coords.png", dpi=120, bbox_inches="tight")
            plt.close(fig)
    else:
        rec["stages"]["B_aligned_decode_chw_fix"] = {"error": "missing aligned HE"}

    # first failure: first stage where artifact_suspect True while previous False
    order = ["A_raw_decode", "B_aligned_decode_chw_fix", "C_plot_downsample"]
    prev = False
    for k in order:
        st = rec["stages"].get(k) or {}
        sus = bool(st.get("artifact_suspect"))
        if sus and not prev and rec["first_failure_stage"] is None:
            # if raw already bad, first failure is raw; else this stage introduced it
            if k == "A_raw_decode":
                rec["first_failure_stage"] = "A_raw_decode"
            elif not (rec["stages"].get("A_raw_decode") or {}).get("artifact_suspect"):
                rec["first_failure_stage"] = k
            else:
                rec["first_failure_stage"] = "A_raw_decode"
        prev = sus or prev
    if rec["first_failure_stage"] is None:
        # no heuristic trigger — still not plate-eligible without landmark QC
        rec["first_failure_stage"] = "none_detected_by_heuristic"
        rec["visual_status"] = "heuristic_clean_pending_landmark_qc"
    else:
        rec["visual_status"] = "artifact_suspect"

    # plate eligibility: never auto-pass
    rec["plate_eligible"] = False
    rec["qc_pass"] = False

    (out_dir / "qc.json").write_text(json.dumps(rec, indent=2))
    (site_dir / "qc.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({"folder": folder, "first_failure": rec["first_failure_stage"], "visual": rec["visual_status"]}, indent=2), flush=True)
    return rec


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    rows = [process(s) for s in SAMPLES]
    summary = {
        "run_id": RUN_ID,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "protocol": "CUR-01 HE artifact trace: raw vs aligned vs plot-downsample; bbox-out ≠ registration pass",
        "plate_status": "BLOCKED",
        "samples": rows,
        "first_failure_by_sample": {r["folder"]: r["first_failure_stage"] for r in rows},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    site_sum = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/he_qc_summary.json")
    site_sum.write_text(json.dumps(summary, indent=2))
    print("DONE_HE_QC", RUN_ID, flush=True)


if __name__ == "__main__":
    main()
