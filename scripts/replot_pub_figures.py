#!/usr/bin/env python3
"""Regenerate MorphBridge publication figures.

Figure logic follows the spatial-TX plotting index (Alloc-ST / GHIST+ Fig.3 order):
  H&E labels → holdout metrics (PCC / SVG50 / CT / within-type) → HER2ST spot table.

Style contract (nature-figure + scipilot + paper-plot bar_grouped_hatch):
  - Nature single/double column sizes, 7 pt text, editable SVG
  - Okabe–Ito / colorblind palette, y-axis from 0 for bars
  - Panel letters a/b/c outside data; legend outside axes
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets"
FIG = ASSETS / "figures"
OUT = FIG / "pub"
OUT.mkdir(parents=True, exist_ok=True)

# Okabe–Ito (colorblind-safe)
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "gray": "#999999",
}


def apply_pub():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "font.size": 7,
            "axes.titlesize": 8,
            "axes.labelsize": 7,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.5,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.dpi": 300,
            "figure.dpi": 150,
            "axes.unicode_minus": False,
        }
    )


def save_pub(fig, stem: str):
    for ext in ("svg", "pdf", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    # also drop PNG into figures/ for existing HTML refs
    fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", facecolor="white", dpi=300)
    plt.close(fig)
    print("wrote", stem)


def panel_label(ax, letter, x=-0.08, y=1.08):
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=8,
        fontweight="bold",
        va="bottom",
        ha="right",
    )


def load_json(name):
    p = ASSETS / name
    if not p.exists():
        p = ROOT / "data" / name
    return json.loads(p.read_text(encoding="utf-8"))


def fig_holdout_benchmark():
    """GHIST+-style quantitative grid: CXG-ref e2e holdout vs lit. GHIST spots."""
    e2e = load_json("e2e_all5_summary.json")
    rows = e2e.get("results") or []
    g = e2e.get("published_ghist") or {}
    tags = [r["tag"] for r in rows]
    metrics = [
        ("pcc_mean", "Per-gene PCC", g.get("spot_pcc", 0.16), OI["blue"]),
        ("svg50_pcc", "SVG50 PCC", g.get("spot_svg", 0.27), OI["green"]),
        ("celltype_accuracy", "Cell-type accuracy", g.get("celltype_acc", 0.66), OI["vermilion"]),
        ("within_type_pcc", "Within-type PCC", None, OI["purple"]),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.4), constrained_layout=True)
    x = np.arange(len(tags))
    w = 0.62
    for ax, (key, title, href, color), letter in zip(axes, metrics, "abcd"):
        vals = [float(r.get(key) or 0) for r in rows]
        bars = ax.bar(x, vals, width=w, color=color, edgecolor="black", linewidth=0.5)
        # hatch on best bar
        if vals:
            bi = int(np.argmax(vals))
            bars[bi].set_hatch("///")
            bars[bi].set_facecolor("white")
            bars[bi].set_edgecolor(color)
            bars[bi].set_linewidth(1.0)
        if href is not None:
            ax.axhline(href, color=OI["gray"], ls="--", lw=0.9, zorder=0)
            ax.text(
                0.98,
                href,
                f"GHIST lit. {href:g}",
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="bottom",
                fontsize=5.5,
                color=OI["gray"],
            )
        ax.set_xticks(x)
        ax.set_xticklabels(tags, rotation=35, ha="right")
        ax.set_ylabel(title)
        ax.set_ylim(0, max(max(vals + [href or 0]) * 1.25, 0.05))
        for b, v in zip(bars, vals):
            ax.text(
                b.get_x() + b.get_width() / 2,
                v + 0.008,
                f"{v:.3f}",
                ha="center",
                va="bottom",
                fontsize=5.5,
            )
        panel_label(ax, letter)
    fig.suptitle(
        "Xenium HEX-SIFT holdout (No17+TSU-41) · MorphBridge e2e vs GHIST literature refs",
        fontsize=8,
        y=1.05,
    )
    save_pub(fig, "fig_holdout_benchmark")


def fig_protocol_compare():
    """Clarify CellField HER2ST spot win vs MorphBridge single-cell holdout."""
    methods = [
        "Fu GHIST\n(lit. spot)",
        "MB-X\nCTransPath",
        "CF DenseNet\n(spot-node)",
        "CF CTransPath\n(spot-node)",
        "MB e2e luad\n(holdout SC)",
    ]
    pcc = [0.16, 0.094, 0.210, 0.239, 0.108]
    svg = [0.27, 0.247, 0.273, 0.192, 0.300]
    colors = [OI["gray"], OI["sky"], OI["orange"], OI["vermilion"], OI["blue"]]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), constrained_layout=True)
    x = np.arange(len(methods))
    for ax, vals, ylabel, letter in zip(
        axes, [pcc, svg], ["All-gene / spot PCC", "SVG PCC"], "ab"
    ):
        bars = ax.bar(x, vals, color=colors, edgecolor="black", linewidth=0.5)
        bars[-1].set_hatch("///")
        bars[-1].set_facecolor("white")
        bars[-1].set_edgecolor(OI["blue"])
        ax.set_xticks(x)
        ax.set_xticklabels(methods, fontsize=5.8)
        ax.set_ylabel(ylabel)
        ax.set_ylim(0, max(vals) * 1.2)
        for b, v in zip(bars, vals):
            ax.text(
                b.get_x() + b.get_width() / 2,
                v + 0.008,
                f"{v:.3f}",
                ha="center",
                va="bottom",
                fontsize=5.5,
            )
        panel_label(ax, letter)
    fig.suptitle(
        "Protocol note: CellField headline wins are HER2ST spot-as-node; MB e2e is Xenium single-cell holdout",
        fontsize=7.5,
        y=1.04,
    )
    save_pub(fig, "fig_protocol_compare")


def fig_hexsift_plate():
    """Image plate: multi-sample H&E fine-label overlays (doc step 2)."""
    qa = load_json("hexsift_multi_compare_summary.json")
    samples = qa.get("samples") or []
    n = min(6, len(samples))
    if n == 0:
        print("no hexsift samples")
        return
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.8), constrained_layout=True)
    axes = axes.ravel()
    for i, ax in enumerate(axes):
        if i >= n:
            ax.axis("off")
            continue
        s = samples[i]
        rel = (s.get("figure") or "").replace("assets/", "")
        path = ASSETS / rel if rel else None
        if path is None or not path.exists():
            # fallback local hexsift_annot naming
            path = FIG / "hexsift_annot" / f"annot_he_{s['folder']}.png"
        if path.exists():
            img = np.asarray(Image.open(path))
            ax.imshow(img)
        ax.set_title(f"{s['folder']}\n{s.get('n_types','?')} types · out={s.get('frac_out_of_he',0):.3f}", fontsize=6.5)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.4)
        panel_label(ax, chr(ord("a") + i), x=-0.02, y=1.02)
    fig.suptitle(
        "HEX-SIFT same-sample H&E · HLCA cell_type fine labels (~38–42 classes)",
        fontsize=8,
    )
    save_pub(fig, "fig_hexsift_multisample")


def fig_module_status():
    """Product modules presence / headline numbers."""
    specs = [
        ("fulltx_ridge_summary.json", "Full TX", lambda j: f"{len(j.get('samples',{}))} samp"),
        ("cnv_infer_summary.json", "CNV", lambda j: f"{len(j.get('samples',{}))} samp"),
        ("spatial_subtype_summary.json", "Subtype", lambda j: f"{len(j.get('samples',{}))} samp"),
        ("proteomics_stub_summary.json", "Proteomics", lambda j: f"{len(j.get('proteins',[]))} prot"),
        ("cross_cancer_summary.json", "Cross-atlas", lambda j: f"{len(j.get('macro',{}))} pairs"),
        ("cxg_hlca_celltype50_summary.json", "HLCA~50", lambda j: f"{j.get('n_types','?')} types"),
    ]
    labels, vals, texts = [], [], []
    for file, title, fn in specs:
        p = ASSETS / file
        labels.append(title)
        if p.exists():
            j = json.loads(p.read_text(encoding="utf-8"))
            vals.append(1.0)
            texts.append(fn(j))
        else:
            vals.append(0.0)
            texts.append("pending")
    fig, ax = plt.subplots(figsize=(3.5, 2.4), constrained_layout=True)
    y = np.arange(len(labels))
    colors = [OI["green"] if v else OI["gray"] for v in vals]
    ax.barh(y, vals, color=colors, edgecolor="black", linewidth=0.4, height=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0, 1.35)
    ax.set_xlabel("Module summary available")
    for yi, t in zip(y, texts):
        ax.text(1.05, yi, t, va="center", ha="left", fontsize=6)
    panel_label(ax, "a", x=-0.15)
    ax.set_title("Parallel product modules (live JSON)", fontsize=8)
    save_pub(fig, "fig_modules_status")


def fig_pipeline_schematic():
    """Lightweight workflow schematic (scientific-svg spirit via matplotlib)."""
    fig, ax = plt.subplots(figsize=(7.2, 1.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 2)
    ax.axis("off")
    steps = [
        (0.4, "HEX-SIFT\nalign"),
        (2.2, "CXG / LuCA\nlabels"),
        (4.0, "UNI e2e\n0.5 mpp"),
        (5.8, "Holdout\nNo17+TSU-41"),
        (7.6, "Live docs\nJSON sync"),
    ]
    for i, (x, lab) in enumerate(steps):
        box = FancyBboxPatch(
            (x, 0.55),
            1.5,
            0.95,
            boxstyle="round,pad=0.02,rounding_size=0.08",
            facecolor="#F7F7F7",
            edgecolor=OI["blue"],
            linewidth=0.9,
        )
        ax.add_patch(box)
        ax.text(x + 0.75, 1.02, lab, ha="center", va="center", fontsize=6.5)
        if i < len(steps) - 1:
            ax.annotate(
                "",
                xy=(steps[i + 1][0] - 0.05, 1.0),
                xytext=(x + 1.55, 1.0),
                arrowprops=dict(arrowstyle="->", color=OI["black"], lw=0.8),
            )
    ax.text(0.2, 1.75, "MorphBridge single-cell path (not UNet3+/GHIST clone)", fontsize=7, fontweight="bold")
    save_pub(fig, "fig_pipeline_schematic")


def main():
    apply_pub()
    fig_holdout_benchmark()
    fig_protocol_compare()
    fig_hexsift_plate()
    fig_module_status()
    fig_pipeline_schematic()
    # point classic fig2 at new benchmark for results page compatibility
    src = FIG / "fig_holdout_benchmark.png"
    if src.exists():
        Image.open(src).save(FIG / "fig2_results.png")
        print("updated fig2_results.png from holdout benchmark")


if __name__ == "__main__":
    main()
