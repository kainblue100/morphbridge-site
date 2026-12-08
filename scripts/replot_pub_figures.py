#!/usr/bin/env python3
"""MorphBridge publication figures — audit-compliant (P0/P1).

Hard rules from figure audit M01–M10:
  - Never put lung Xenium SC metrics on the same axis as breast HER2ST spot GHIST lit.
  - Never imply registration QC passed from bbox-in-image (out=0).
  - Modules: evidence level, not green “exists” bars.
  - Pipeline: separate train / H&E inference / eval swimlanes.
  - Historical figures are not rewritten as current beat-GHIST.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets"
FIG = ASSETS / "figures"
OUT = FIG / "pub"
OUT.mkdir(parents=True, exist_ok=True)

OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "gray": "#999999",
}
SNAP = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ")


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
            "legend.fontsize": 6,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "savefig.dpi": 300,
            "axes.unicode_minus": False,
        }
    )


def save_pub(fig, stem: str):
    for ext in ("svg", "pdf", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    fig.savefig(FIG / f"{stem}.png", bbox_inches="tight", facecolor="white", dpi=300)
    plt.close(fig)
    print("wrote", stem)


def panel_label(ax, letter, x=-0.08, y=1.08):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="right")


def load_json(name):
    p = ASSETS / name
    if not p.exists():
        p = ROOT / "data" / name
    return json.loads(p.read_text(encoding="utf-8"))


def fig_xenium_holdout_only():
    """M02 P0: Xenium holdout metrics only — no GHIST breast-spot reference lines."""
    e2e = load_json("e2e_all5_summary.json")
    rows = e2e.get("results") or []
    if not rows:
        print("no e2e rows")
        return
    tags = [r["tag"] for r in rows]
    # two panels: expression (PCC, SVG50, within-type) and cell-type (acc + macro-F1)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), constrained_layout=True)
    x = np.arange(len(tags))
    w = 0.25

    # expression metrics
    ax = axes[0]
    for i, (key, lab, color) in enumerate(
        [
            ("pcc_mean", "per-gene PCC", OI["blue"]),
            ("svg50_pcc", "SVG50 PCC", OI["green"]),
            ("within_type_pcc", "within-type PCC", OI["purple"]),
        ]
    ):
        vals = [float(r.get(key) or 0) for r in rows]
        ax.bar(x + (i - 1) * w, vals, width=w, label=lab, color=color, edgecolor="black", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(tags, rotation=25, ha="right")
    ax.set_ylabel("Pearson r")
    ax.set_ylim(0, max(0.35, ax.get_ylim()[1]))
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0))
    ax.set_title("Expression (Xenium SC holdout)")
    panel_label(ax, "a")

    # cell-type: always show acc + macro-F1
    ax = axes[1]
    acc = [float(r.get("celltype_accuracy") or 0) for r in rows]
    f1 = [float(r.get("celltype_macro_f1") or 0) for r in rows]
    ax.bar(x - w / 2, acc, width=w, label="accuracy", color=OI["vermilion"], edgecolor="black", linewidth=0.4)
    ax.bar(x + w / 2, f1, width=w, label="macro-F1", color=OI["orange"], edgecolor="black", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(tags, rotation=25, ha="right")
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.0)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0))
    ax.set_title("Cell-type vs CXG ref labels (not pathology GT)")
    panel_label(ax, "b")

    fig.suptitle(
        f"Lung Xenium HEX-SIFT · whole-sample holdout No17+TSU-41 · last-6 UNI e2e · snapshot {SNAP}\n"
        "Not comparable to Fu GHIST breast HER2ST spot (0.16/0.27) or breast CT (0.66).",
        fontsize=7.5,
        y=1.08,
    )
    save_pub(fig, "fig_holdout_benchmark")


def fig_literature_separate():
    """M02/M03: literature & archived spot numbers as a table figure — not same-axis ranking."""
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    ax.axis("off")
    cols = ["Task", "Tissue / platform", "Method", "Metric", "Value", "Status"]
    cells = [
        ["Spot expr", "Breast HER2ST", "Fu GHIST (lit.)", "PCC / SVG", "~0.16 / ~0.27", "literature only"],
        ["Spot expr", "Breast HER2ST", "MB-X CTransPath open", "PCC / SVG", "0.094 / 0.247", "Wang fold archive"],
        ["Spot-as-node", "Breast HER2ST", "CellField DenseNet", "PCC / SVG", "0.210 / 0.273", "fold-macro; ≠ SC"],
        ["SC type", "BreastCancer2", "Fu GHIST (lit.)", "8-class acc", "~0.66–0.75", "literature only"],
        ["SC expr", "Lung Xenium", "MB last-6 UNI holdout", "PCC / SVG50", "0.108 / 0.300", "dev holdout"],
        ["SC type", "Lung Xenium", "MB last-6 UNI holdout", "acc / macro-F1", "0.282 / 0.172", "CXG ref labels"],
    ]
    table = ax.table(cellText=cells, colLabels=cols, loc="center", cellLoc="left")
    table.auto_set_font_size(False)
    table.set_fontsize(6)
    table.scale(1.0, 1.35)
    for (r, c), cell in table.get_celld().items():
        if r == 0:
            cell.set_facecolor("#EEEEEE")
            cell.set_text_props(fontweight="bold")
        cell.set_edgecolor("#CCCCCC")
    ax.set_title(
        f"Separate tasks — do not rank across rows · snapshot {SNAP}",
        fontsize=8,
        pad=12,
    )
    save_pub(fig, "fig_literature_tasks")


def fig_modules_honest():
    """M09: existence ≠ validated; label evidence level."""
    specs = [
        ("fulltx_ridge_summary.json", "Full TX ridge", "reference extrapolation", "exploratory"),
        ("cnv_infer_summary.json", "Expr-window CNV score", "KMeans proxy clones", "exploratory"),
        ("spatial_subtype_summary.json", "Spatial domains", "8 preset clusters", "exploratory"),
        ("proteomics_stub_summary.json", "RNA protein proxy", "not molecular protein", "stub"),
        ("cross_cancer_summary.json", "Cross-atlas label agree", "not independent cancer val.", "consistency"),
        ("cxg_hlca_celltype50_summary.json", "HLCA cell_type~50", "RNA reference labels", "annotation"),
        ("hexsift_multi_compare_summary.json", "HEX-SIFT overlays", "registration QC blocked", "QA blocked"),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    ax.axis("off")
    rows = []
    for file, name, meaning, level in specs:
        exists = (ASSETS / file).exists()
        rows.append(
            [
                name,
                "yes" if exists else "missing",
                meaning,
                level,
                file,
            ]
        )
    table = ax.table(
        cellText=rows,
        colLabels=["Module", "JSON present", "What it actually is", "Evidence level", "File"],
        loc="center",
        cellLoc="left",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(5.8)
    table.scale(1.0, 1.35)
    for (r, c), cell in table.get_celld().items():
        if r == 0:
            cell.set_facecolor("#EEEEEE")
            cell.set_text_props(fontweight="bold")
        elif c == 3 and r > 0:
            lvl = rows[r - 1][3]
            if lvl == "QA blocked":
                cell.set_facecolor("#F8D7DA")
            elif lvl == "stub":
                cell.set_facecolor("#FFF3CD")
            elif lvl == "exploratory":
                cell.set_facecolor("#E2E3E5")
        cell.set_edgecolor("#CCCCCC")
    ax.set_title(f"Product modules — summary presence ≠ validation · {SNAP}", fontsize=8, pad=12)
    save_pub(fig, "fig_modules_status")


def fig_pipeline_swimlanes():
    """M08: train / H&E inference / eval as separate lanes."""
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.2)
    ax.axis("off")
    lanes = [
        (2.3, "#E8F4FC", "Train (uses measured expr / CXG labels)", "HEX-SIFT packs → UNI + heads · CT CE + expr MSE · type-mean cond."),
        (1.3, "#EAF7EA", "H&E inference (deploy)", "H&E patch only → predicted type + expression · no measured RNA / GT type input"),
        (0.3, "#F7F0E8", "Eval matching", "pair to measured cells · PCC / SVG / CT vs ref · coverage & match rate"),
    ]
    for y, color, title, body in lanes:
        ax.add_patch(
            FancyBboxPatch(
                (0.3, y),
                9.4,
                0.85,
                boxstyle="round,pad=0.02,rounding_size=0.06",
                facecolor=color,
                edgecolor=OI["black"],
                linewidth=0.7,
            )
        )
        ax.text(0.5, y + 0.55, title, fontsize=7, fontweight="bold", va="center")
        ax.text(0.5, y + 0.22, body, fontsize=6, va="center")
    ax.text(
        0.3,
        3.0,
        "MorphBridge candidate is independent of GHIST/GHIST+ weights · GHIST only as separate baseline when runnable",
        fontsize=6.5,
    )
    save_pub(fig, "fig_pipeline_schematic")


def fig_registration_blocked_notice():
    """M01: do not ship artifact plate as publication-ready."""
    fig, ax = plt.subplots(figsize=(7.2, 1.6))
    ax.axis("off")
    ax.add_patch(
        FancyBboxPatch(
            (0.05, 0.15),
            0.9,
            0.7,
            transform=ax.transAxes,
            boxstyle="round,pad=0.02,rounding_size=0.02",
            facecolor="#F8D7DA",
            edgecolor="#842029",
            linewidth=1.2,
        )
    )
    ax.text(
        0.5,
        0.55,
        "HEX-SIFT multi-sample H&E overlays — REGISTRATION QA BLOCKED",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=9,
        fontweight="bold",
        color="#842029",
    )
    ax.text(
        0.5,
        0.32,
        "Wedge/stripe artifacts on No14/No16/No17/No3/TSU-25 · out=0 only means in-image bbox, not nucleus match.\n"
        "Do not treat as publication plate until bare HE / aligned HE / plot thumbnail + landmark QC pass.",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=6.5,
        color="#842029",
    )
    save_pub(fig, "fig_hexsift_qa_blocked")


def restore_her2st_fig2():
    """M03: paper Fig.2 must be HER2ST ladder archive, not Xenium holdout PNG."""
    src = FIG / "fig2_results_her2st_archive.png"
    dst = FIG / "fig2_results.png"
    if src.exists():
        dst.write_bytes(src.read_bytes())
        print("restored fig2_results.png from HER2ST archive")
    else:
        print("WARN: HER2ST archive missing; paper fig2 still wrong until restored")


def main():
    apply_pub()
    fig_xenium_holdout_only()
    fig_literature_separate()
    fig_modules_honest()
    fig_pipeline_swimlanes()
    fig_registration_blocked_notice()
    restore_her2st_fig2()
    # deprecate same-axis protocol compare
    bad = FIG / "fig_protocol_compare.png"
    if bad.exists():
        bad.rename(FIG / "fig_protocol_compare_DEPRECATED_same_axis.png")
        print("deprecated fig_protocol_compare.png")


if __name__ == "__main__":
    main()
