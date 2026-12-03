"""CellGemma-like clean multi-panel figures for MorphBridge report."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "assets" / "figures"
DATA = ROOT / "data" / "morphbridge_vs_ghist.json"
OUT.mkdir(parents=True, exist_ok=True)

# DeepMind/CellGemma-adjacent palette: cool slate + restrained accent
C = {
    "ink": "#1a1f36",
    "muted": "#5c6578",
    "line": "#d7dbe3",
    "bg": "#ffffff",
    "panel": "#f6f7fa",
    "accent": "#0f6e56",
    "accent2": "#1f4e79",
    "warn": "#9a3412",
    "soft": "#e8f0ee",
    "soft2": "#e7eef6",
    "bar1": "#2a6f6a",
    "bar2": "#3d5a80",
    "bar3": "#8b7355",
    "bar4": "#6b7280",
    "bar5": "#b45309",
}


def style_ax(ax, title=None):
    ax.set_facecolor(C["bg"])
    for spine in ax.spines.values():
        spine.set_color(C["line"])
        spine.set_linewidth(0.8)
    ax.tick_params(colors=C["muted"], labelsize=8)
    if title:
        ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=C["ink"], pad=8)


def fig1_overview():
    fig = plt.figure(figsize=(11.2, 4.8), facecolor=C["bg"])
    ax = fig.add_axes([0.02, 0.08, 0.96, 0.84])
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 5)
    ax.axis("off")
    ax.text(0.1, 4.7, "Figure 1 | MorphBridge overview", fontsize=11, fontweight="700", color=C["ink"])

    boxes = [
        (0.3, 2.2, 2.0, 1.8, "H&E spot\n+ neighbors", C["soft2"], "(a) Input"),
        (2.8, 2.2, 2.2, 1.8, "Image encoder\n(ResNet / FM)\n+ multi-scale\ncontext", C["soft"], "(b) Features"),
        (5.5, 2.2, 2.4, 1.8, "Light heads\nridge / knn /\nproto / blend\n(+ GHIST residual)", C["soft2"], "(c) Predictor"),
        (8.4, 2.2, 2.4, 1.8, "MorphGate\ngene gate\nτ = 0.10\n+ trivial baseline", C["soft"], "(d) Discipline"),
    ]
    for x, y, w, h, text, fc, label in boxes:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.03,rounding_size=0.08",
                                    linewidth=1.0, edgecolor=C["ink"], facecolor=fc))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=8, color=C["ink"])
        ax.text(x, y + h + 0.15, label, fontsize=8, color=C["accent2"], fontweight="600")
    for x0 in (2.3, 5.0, 7.9):
        ax.annotate("", xy=(x0 + 0.45, 3.1), xytext=(x0, 3.1),
                    arrowprops=dict(arrowstyle="->", color=C["ink"], lw=1.2))

    ax.add_patch(FancyBboxPatch((0.3, 0.35), 10.5, 1.4, boxstyle="round,pad=0.03,rounding_size=0.08",
                                linewidth=1.0, edgecolor=C["accent"], facecolor="#f3faf7"))
    ax.text(0.5, 1.35, "(e) Evaluation under Wang et al. Nat Commun 2025 protocol", fontsize=8,
            color=C["accent"], fontweight="600")
    ax.text(0.5, 0.7, "Four-fold patient-aware CV · same gene panels · report gated / open / trivial / GHIST-spot separately\n"
            "Published Fu et al. GHIST network numbers are literature values, not same-run columns.",
            fontsize=8, color=C["ink"], va="center")
    fig.savefig(OUT / "fig1_overview.png", dpi=200, bbox_inches="tight", facecolor=C["bg"])
    fig.savefig(OUT / "fig1_overview.svg", bbox_inches="tight", facecolor=C["bg"])
    plt.close(fig)


def fig2_results():
    data = json.loads(DATA.read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2), facecolor=C["bg"])
    fig.suptitle("Figure 2 | Protocol-matched comparison under Wang 4-fold CV", fontsize=11,
                 fontweight="700", color=C["ink"], x=0.02, ha="left")

    order = ["trivial_mean", "morphgate", "ghist_spot", "morphbridge", "morphgate_open", "morphbridge_open"]
    labels = ["Trivial", "MorphGate\ngated", "GHIST-spot", "MorphBridge\ngated", "MorphGate\nopen", "MorphBridge\nopen"]
    colors = [C["bar4"], C["bar3"], C["bar2"], C["bar1"], "#7a8f7c", C["accent"]]

    for ax, ds, letter in zip(axes, ("HER2ST", "cSCC"), ("(a)", "(b)")):
        methods = data["datasets"][ds]["methods"]
        vals = [methods[k]["pcc_mean"] for k in order]
        svg = [methods[k]["svg_pcc"] for k in order]
        x = np.arange(len(order))
        w = 0.38
        ax.bar(x - w / 2, vals, w, color=colors, edgecolor="white", linewidth=0.5, label="All-gene PCC")
        ax.bar(x + w / 2, svg, w, color=[c + "99" for c in colors], edgecolor="white", linewidth=0.5, label="SVG PCC")
        if ds == "HER2ST":
            ax.axhline(0.16, color=C["warn"], ls="--", lw=1.0, label="Published GHIST PCC")
            ax.axhline(0.27, color=C["warn"], ls=":", lw=1.0, label="Published GHIST SVG")
        style_ax(ax, f"{letter}  {ds}")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_ylabel("Pearson correlation", fontsize=8, color=C["muted"])
        ax.set_ylim(0, 0.32 if ds == "HER2ST" else 0.22)
        ax.legend(fontsize=6, frameon=False, loc="upper left")

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(OUT / "fig2_results.png", dpi=200, bbox_inches="tight", facecolor=C["bg"])
    fig.savefig(OUT / "fig2_results.svg", bbox_inches="tight", facecolor=C["bg"])
    plt.close(fig)


def fig3_principles():
    fig = plt.figure(figsize=(11.2, 4.6), facecolor=C["bg"])
    ax = fig.add_axes([0.03, 0.08, 0.94, 0.82])
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 5)
    ax.axis("off")
    ax.text(0.1, 4.7, "Figure 3 | Design principles absorbed from the field", fontsize=11, fontweight="700", color=C["ink"])

    cards = [
        (0.2, 2.4, 3.6, 1.9, "MorphGate", "Predict only morphology-linked genes.\nGate on held-out training patient\n(Pearson ≥ 0.10). Constants score 0."),
        (4.2, 2.4, 3.6, 1.9, "HistoBridge", "Specimen-level splits, trivial baseline\nin every table, separate tracks,\ncross-resolution transfer protocol."),
        (8.2, 2.4, 3.6, 1.9, "Path2Space / HEiST", "Foundation-style image features +\nlight head; report robust genes;\ndownstream SpatioType / biomarkers."),
        (0.2, 0.3, 3.6, 1.7, "Exploration 2026", "Multi-scale context, retrieval,\nprogram residuals, honest metrics;\ndata quality often > architecture."),
        (4.2, 0.3, 3.6, 1.7, "R_max framing", "Ceiling is biology of H&E→RNA,\nnot model size. Prefer high Moran /\nhigh expression genes for discovery."),
        (8.2, 0.3, 3.6, 1.7, "GHIST comparison", "Same Wang folds for local arms.\nPublished network numbers kept as\nliterature, never merged silently."),
    ]
    for x, y, w, h, title, body in cards:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.03,rounding_size=0.08",
                                    linewidth=1.0, edgecolor=C["line"], facecolor=C["panel"]))
        ax.text(x + 0.15, y + h - 0.35, title, fontsize=9, fontweight="700", color=C["accent2"])
        ax.text(x + 0.15, y + 0.25, body, fontsize=7.5, color=C["ink"], va="bottom")
    fig.savefig(OUT / "fig3_principles.png", dpi=200, bbox_inches="tight", facecolor=C["bg"])
    fig.savefig(OUT / "fig3_principles.svg", bbox_inches="tight", facecolor=C["bg"])
    plt.close(fig)


def fig4_gate_effect():
    # conceptual: open vs gated PCC
    fig, ax = plt.subplots(figsize=(6.4, 3.8), facecolor=C["bg"])
    cats = ["HER2ST\nall-gene", "HER2ST\nSVG", "cSCC\nall-gene", "cSCC\nSVG"]
    open_v = [0.0788, 0.2236, 0.1398, 0.1854]
    gate_v = [0.0298, 0.1451, 0.0549, 0.0543]
    x = np.arange(len(cats))
    ax.bar(x - 0.18, open_v, 0.36, color=C["accent"], label="MorphBridge open")
    ax.bar(x + 0.18, gate_v, 0.36, color=C["bar2"], label="MorphBridge gated")
    style_ax(ax, "Figure 4 | Gating trades all-gene mean for honesty")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8)
    ax.set_ylabel("Pearson correlation", fontsize=8, color=C["muted"])
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig4_gate.png", dpi=200, bbox_inches="tight", facecolor=C["bg"])
    fig.savefig(OUT / "fig4_gate.svg", bbox_inches="tight", facecolor=C["bg"])
    plt.close(fig)


if __name__ == "__main__":
    fig1_overview()
    fig2_results()
    fig3_principles()
    fig4_gate_effect()
    print("wrote figures to", OUT)
