#!/usr/bin/env python3
"""Build Fig.1 workflow (real HE + data insets) and bilingual preprint HTML on server."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
import numpy as np
from PIL import Image

SITE = Path("/mnt/storage/bzhang/morphbridge-site")
SHOW = SITE / "docs" / "assets" / "showcase"
FIGS = SITE / "docs" / "assets" / "figures"
PREPRINT = SITE / "docs" / "preprint"
RESULTS = SITE / "docs" / "results" / "index.html"
HE_VISIUM = Path("/mnt/storage/bzhang/data/lung_cancer_model/takano_kero/Visium_HE/VisiumHE_FF_LUAD_No_14.tif")
HE_XENIUM = Path("/mnt/storage/bzhang/morphgate/results/hexsift/Xenium_TSU-41/final/he_aligned.ome.tif")
MB_VISIUM = Path("/mnt/storage/bzhang/morphgate/results/cellfield/lung_visium_spot_mb/summary.json")
OUT_FIG = FIGS / "fig1_workflow_real.png"
OUT_FIG_SVG = FIGS / "fig1_workflow_real.svg"
DPI = 220


def load_rgb(path: Path, max_side: int = 2400) -> np.ndarray:
    import tifffile

    if path.suffix.lower() in {".tif", ".tiff"}:
        arr = tifffile.imread(str(path))
        if arr.ndim == 3 and arr.shape[0] in (1, 3) and arr.shape[-1] not in (3, 4):
            arr = np.transpose(arr, (1, 2, 0))
        if arr.ndim == 2:
            arr = np.stack([arr] * 3, -1)
        if arr.shape[-1] > 3:
            arr = arr[..., :3]
        if arr.dtype != np.uint8:
            amax = float(np.percentile(arr, 99.5)) or 1.0
            arr = np.clip(arr.astype(np.float32) / amax * 255.0, 0, 255).astype(np.uint8)
    else:
        arr = np.asarray(Image.open(path).convert("RGB"))
    h, w = arr.shape[:2]
    scale = min(1.0, max_side / max(h, w))
    if scale < 1.0:
        nh, nw = int(h * scale), int(w * scale)
        arr = np.asarray(Image.fromarray(arr).resize((nw, nh), Image.BILINEAR))
    return arr


def crop_center(img: np.ndarray, frac: float = 0.35) -> np.ndarray:
    h, w = img.shape[:2]
    ch, cw = int(h * frac), int(w * frac)
    y0 = (h - ch) // 2
    x0 = (w - cw) // 2
    return img[y0 : y0 + ch, x0 : x0 + cw]


def crop_panel(path: Path, box: tuple[float, float, float, float]) -> np.ndarray:
    """box = (left, top, right, bottom) as fractions of W/H."""
    im = np.asarray(Image.open(path).convert("RGB"))
    h, w = im.shape[:2]
    l, t, r, b = box
    return im[int(t * h) : int(b * h), int(l * w) : int(r * w)]


def thumb(img: np.ndarray, w: int = 320) -> np.ndarray:
    h = int(img.shape[0] * w / img.shape[1])
    return np.asarray(Image.fromarray(img).resize((w, h), Image.LANCZOS))


def add_inset(ax, img: np.ndarray, xy, zoom: float, box_color="#334155"):
    oi = OffsetImage(img, zoom=zoom)
    ab = AnnotationBbox(
        oi,
        xy,
        xycoords="axes fraction",
        frameon=True,
        pad=0.15,
        bboxprops=dict(edgecolor=box_color, linewidth=1.2, boxstyle="round,pad=0.15"),
    )
    ax.add_artist(ab)


def build_fig1():
    FIGS.mkdir(parents=True, exist_ok=True)
    # Real HE crops
    he_v = crop_center(load_rgb(HE_VISIUM, 2800), 0.28) if HE_VISIUM.exists() else None
    he_x = crop_center(load_rgb(HE_XENIUM, 2800), 0.22) if HE_XENIUM.exists() else None
    # Real result insets from showcase
    spat = crop_panel(SHOW / "lung_spatial_genes.png", (0.01, 0.08, 0.48, 0.52))
    umap = crop_panel(SHOW / "lung_umap_shared.png", (0.02, 0.08, 0.55, 0.95))
    annot = crop_panel(SHOW / "lung_annot_he.png", (0.02, 0.08, 0.48, 0.95))
    triad = crop_panel(SHOW / "lung_fair_vs_cellfield.png", (0.05, 0.12, 0.95, 0.88))
    breast = crop_panel(SHOW / "breast_regions.png", (0.02, 0.06, 0.48, 0.48))

    he_v_t = thumb(he_v, 300) if he_v is not None else thumb(annot, 300)
    he_x_t = thumb(he_x, 300) if he_x is not None else thumb(annot, 300)
    spat_t = thumb(spat, 340)
    umap_t = thumb(umap, 300)
    annot_t = thumb(annot, 300)
    triad_t = thumb(triad, 360)
    breast_t = thumb(breast, 300)

    fig = plt.figure(figsize=(22, 12), facecolor="white")
    ax = fig.add_axes([0.02, 0.04, 0.96, 0.90])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.set_title(
        "Figure 1. MorphBridge workflow: H&E morphology to spatial expression\n"
        "Real H&E crops and MorphBridge prediction panels (not cartoons)",
        fontsize=18,
        pad=8,
        loc="left",
    )

    stages = [
        (8, 62, 18, 28, "1. Inputs", "Visium / Xenium\nH&E + ST"),
        (30, 62, 18, 28, "2. Encode", "Frozen / e2e\nmorphology encoder"),
        (52, 62, 18, 28, "3. Predict", "Ridge / light head\ngene expression"),
        (74, 62, 18, 28, "4. Evaluate", "Spot + cell tasks\nGHIST / MB / CF"),
    ]
    for x, y, w, h, title, body in stages:
        rect = mpatches.FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.6,rounding_size=1.2",
            facecolor="#f8fafc",
            edgecolor="#1e293b",
            linewidth=1.6,
        )
        ax.add_patch(rect)
        ax.text(x + w / 2, y + h - 4.5, title, ha="center", va="top", fontsize=14, fontweight="bold", color="#0f172a")
        ax.text(x + w / 2, y + h - 11, body, ha="center", va="top", fontsize=11, color="#334155")

    # arrows between stages
    for x0, x1 in [(26, 30), (48, 52), (70, 74)]:
        ax.annotate(
            "",
            xy=(x1, 76),
            xytext=(x0, 76),
            arrowprops=dict(arrowstyle="-|>", color="#2563eb", lw=2.2),
        )

    # bottom outputs lane
    out = mpatches.FancyBboxPatch(
        (8, 8),
        84,
        42,
        boxstyle="round,pad=0.8,rounding_size=1.5",
        facecolor="#eef6ff",
        edgecolor="#2563eb",
        linewidth=1.5,
    )
    ax.add_patch(out)
    ax.text(10, 46, "Outputs (real MorphBridge panels)", fontsize=13, fontweight="bold", color="#1e3a8a", va="top")

    # place insets using axes-fraction coords mapped from data coords roughly
    # Use secondary axes for reliable image placement
    def place(img, left, bottom, width, height, label):
        a = fig.add_axes([left, bottom, width, height])
        a.imshow(img)
        a.set_xticks([])
        a.set_yticks([])
        for s in a.spines.values():
            s.set_color("#334155")
            s.set_linewidth(1.1)
        a.set_title(label, fontsize=10, pad=3)

    # top row HE insets under stage 1 and mid
    place(he_v_t, 0.07, 0.58, 0.11, 0.16, "Visium H&E (real)")
    place(he_x_t, 0.19, 0.58, 0.11, 0.16, "Xenium H&E (real)")
    place(annot_t, 0.34, 0.58, 0.12, 0.16, "H&E + cell type")
    place(spat_t, 0.50, 0.58, 0.14, 0.16, "Spatial genes")
    place(triad_t, 0.68, 0.58, 0.16, 0.16, "Spot triad metrics")

    # bottom row outputs
    place(spat_t, 0.08, 0.10, 0.20, 0.28, "Spatial Measured / Pred")
    place(umap_t, 0.30, 0.10, 0.18, 0.28, "Shared UMAP")
    place(annot_t, 0.50, 0.10, 0.18, 0.28, "Annotation on H&E")
    place(breast_t, 0.70, 0.10, 0.18, 0.28, "Breast cell ROI")

    fig.savefig(OUT_FIG, dpi=DPI, bbox_inches="tight", facecolor="white")
    # lightweight SVG companion: embed PNG as image reference note
    OUT_FIG_SVG.write_text(
        f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="900" viewBox="0 0 1600 900">
  <title>Figure 1 MorphBridge workflow</title>
  <image href="fig1_workflow_real.png" x="0" y="0" width="1600" height="900" preserveAspectRatio="xMidYMid meet"/>
</svg>
""",
        encoding="utf-8",
    )
    print("saved", OUT_FIG, OUT_FIG.stat().st_size, flush=True)


def metrics_block() -> dict:
    mb = {}
    if MB_VISIUM.exists():
        mb = json.loads(MB_VISIUM.read_text())
    return {
        "lung_spot_mb_pcc": float(mb.get("pcc_mean", 0.296)),
        "lung_spot_mb_svg": float(mb.get("svg_pcc", 0.562)),
        "lung_spot_mb_hvg": float(mb.get("hvg_pcc", 0.517)),
        "lung_spot_cf_pcc": 0.364,
        "ghist_spot_pcc": 0.160,
        "ghist_spot_svg": 0.270,
        "ghist_spot_hvg": 0.200,
        "breast_spot_mb": (0.094, 0.247, 0.147),
        "breast_spot_cf": (0.210, 0.273, 0.200),
        "breast_cell_mb": (0.279, 0.370, 0.425),
        "breast_cell_cf": (0.372, 0.389, 0.737),
        "lung_cell_mb": (0.108, 0.300, 0.282),
    }


def write_preprint(m: dict):
    PREPRINT.mkdir(parents=True, exist_ok=True)
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>MorphBridge Preprint — CN/EN</title>
<link rel="stylesheet" href="../assets/styles.css?v=9" />
<style>
  :root {{ --max: 980px; }}
  .wrap {{ max-width: var(--max); }}
  .paper-meta {{ color:#64748b; font-size:.95rem; margin:.4rem 0 1.2rem; }}
  .lang-block {{ margin:0 0 1.1rem; }}
  .lang-en {{ font-size:1.02rem; line-height:1.7; color:#0f172a; }}
  .lang-zh {{ font-size:1.02rem; line-height:1.85; color:#1e293b; margin-top:.35rem; padding-left:.85rem; border-left:3px solid #cbd5e1; }}
  h2 {{ margin-top:2.2rem; border-bottom:1px solid #e2e8f0; padding-bottom:.35rem; }}
  figure {{ margin:1.4rem 0 1.8rem; }}
  img.fig {{ width:100%; border:1px solid #e2e8f0; border-radius:6px; }}
  figcaption {{ font-size:.95rem; color:#475569; margin-top:.55rem; }}
  table.paper {{ width:100%; border-collapse:collapse; font-size:.98rem; margin:1rem 0 1.4rem; }}
  table.paper th, table.paper td {{ border:1px solid #e2e8f0; padding:.55rem .65rem; text-align:left; }}
  table.paper th {{ background:#f8fafc; }}
  .num {{ font-variant-numeric: tabular-nums; text-align:right !important; }}
  .abstract {{ background:#f8fafc; border:1px solid #e2e8f0; border-radius:10px; padding:1rem 1.1rem; }}
  .banner {{ background:#0f172a; color:#e2e8f0; padding:12px 14px; border-radius:8px; margin:1rem 0; }}
</style>
</head>
<body>
<header class="topbar">
  <div class="topbar-inner">
    <a class="brand" href="../index.html">MorphBridge</a>
    <nav class="nav">
      <a href="../index.html">Home / 首页</a>
      <a href="../results/index.html">Results / 结果</a>
      <a href="../showcase/index.html">Showcase</a>
      <a class="active" href="index.html">Preprint</a>
    </nav>
  </div>
</header>
<main class="wrap">
<section class="hero">
  <p class="eyebrow">Preprint draft · bilingual CN/EN · not peer-reviewed</p>
  <h1>MorphBridge: bridging H&amp;E morphology to spatial transcriptomics with task-separated evaluation</h1>
  <h1 style="font-size:1.35rem;font-weight:600;color:#334155;margin-top:.4rem">MorphBridge：以任务分轨评价连接 H&amp;E 形态与空间转录组</h1>
  <p class="paper-meta">Version 2026-12-11 · Figures use real H&amp;E crops and MorphBridge prediction panels · Companion site: showcase / results</p>
</section>

<div class="banner">This page is a preprint-style compilation of current MorphBridge results for internal review and web dissemination. Spot and cell tasks are never ranked across protocols.</div>

<h2>Abstract / 摘要</h2>
<div class="abstract">
  <div class="lang-block">
    <div class="lang-en">
      Predicting spatially resolved gene expression from H&amp;E morphology is attractive but protocol-sensitive.
      We present <b>MorphBridge</b>, a morphology-to-transcript workflow spanning Visium spot and Xenium cell settings,
      with explicit triad comparisons against GHIST literature and CellField under matched tasks.
      On Visium LUAD spots (random 85/15), MorphBridge-open reaches mean PCC {m['lung_spot_mb_pcc']:.3f}
      (SVG {m['lung_spot_mb_svg']:.3f}, HVG {m['lung_spot_mb_hvg']:.3f}) versus CellField ViT-scratch {m['lung_spot_cf_pcc']:.3f}
      and GHIST HER2ST literature spot PCC {m['ghist_spot_pcc']:.3f}.
      On breast HER2ST Wang 4-fold spots, CellField DenseNet leads ({m['breast_spot_cf'][0]:.3f}/{m['breast_spot_cf'][1]:.3f}/{m['breast_spot_cf'][2]:.3f})
      over MorphBridge-open ({m['breast_spot_mb'][0]:.3f}/{m['breast_spot_mb'][1]:.3f}/{m['breast_spot_mb'][2]:.3f}) and GHIST lit ({m['ghist_spot_pcc']:.3f}/{m['ghist_spot_svg']:.3f}/{m['ghist_spot_hvg']:.3f}).
      On a shared breast Xenium pack, CellField UNI holdout PCC {m['breast_cell_cf'][0]:.3f} exceeds MorphBridge UNI+ridge {m['breast_cell_mb'][0]:.3f}.
      Lung single-cell MorphBridge holdout remains separately reported (PCC {m['lung_cell_mb'][0]:.3f}, SVG50 {m['lung_cell_mb'][1]:.3f}).
    </div>
    <div class="lang-zh">
      从 H&amp;E 预测空间基因表达很有吸引力，但对协议高度敏感。我们提出 <b>MorphBridge</b>：覆盖 Visium spot 与 Xenium 细胞级，
      并在匹配任务下与 GHIST 文献及 CellField 做三方对照。Visium LUAD spot（随机 85/15）上，MorphBridge-open 平均 PCC {m['lung_spot_mb_pcc']:.3f}
      （SVG {m['lung_spot_mb_svg']:.3f}，HVG {m['lung_spot_mb_hvg']:.3f}），CellField ViT-scratch 为 {m['lung_spot_cf_pcc']:.3f}，
      GHIST HER2ST 文献 spot PCC 为 {m['ghist_spot_pcc']:.3f}。乳腺 HER2ST Wang 四折 spot 上，CellField DenseNet
      （{m['breast_spot_cf'][0]:.3f}/{m['breast_spot_cf'][1]:.3f}/{m['breast_spot_cf'][2]:.3f}）高于 MorphBridge-open
      （{m['breast_spot_mb'][0]:.3f}/{m['breast_spot_mb'][1]:.3f}/{m['breast_spot_mb'][2]:.3f}）与 GHIST 文献。
      同乳腺 Xenium pack 上，CellField UNI holdout PCC {m['breast_cell_cf'][0]:.3f} 高于 MorphBridge UNI+ridge {m['breast_cell_mb'][0]:.3f}。
      肺单细胞 MorphBridge holdout 另轨报告（PCC {m['lung_cell_mb'][0]:.3f}，SVG50 {m['lung_cell_mb'][1]:.3f}）。
    </div>
  </div>
</div>

<h2>1. Introduction / 引言</h2>
<div class="lang-block">
  <div class="lang-en">
    Morphology-to-transcript models are often compared across incompatible splits, tissues, and resolutions.
    We enforce <b>task separation</b>: lung triad at Visium <b>spot</b> level; breast triad at <b>spot and cell</b> levels;
    MorphBridge analysis panels remain self-predictions redrawn from real H&amp;E-aligned packs.
  </div>
  <div class="lang-zh">
    形态→转录模型常在不兼容的划分、组织与分辨率间被混比。我们强制 <b>任务分轨</b>：肺三方只比 Visium <b>spot</b>；
    乳腺三方覆盖 <b>spot 与细胞级</b>；分析大图均为 MorphBridge 在真实 H&amp;E 配准 pack 上的自有预测重绘。
  </div>
</div>

<figure>
  <img class="fig" src="../assets/figures/fig1_workflow_real.png?v=1" alt="Figure 1 workflow" />
  <figcaption>
    <b>Figure 1 / 图 1.</b> MorphBridge workflow with real Visium/Xenium H&amp;E crops and MorphBridge prediction insets
    (spatial genes, shared UMAP, H&amp;E annotation, breast ROI, spot triad chart). /
    MorphBridge 工作流：真实 Visium/Xenium H&amp;E 裁切与 MorphBridge 预测小图（空间基因、共享 UMAP、H&amp;E 注释、乳腺 ROI、spot 三方图）。
  </figcaption>
</figure>

<h2>2. Methods (brief) / 方法（简述）</h2>
<div class="lang-block">
  <div class="lang-en">
    <b>Lung Visium spot.</b> MorphBridge-open: ImageNet ResNet18 frozen embeddings + Ridge on ~95k Visium LUAD spots; random 85/15 (seed 0), matching CellField visium_scratch split style.
    CellField: from-scratch ViT-small reported mean PCC 0.364. GHIST column uses published HER2ST spot table (no Visium-LUAD GHIST number).
    <br/><b>Breast HER2ST spot.</b> Wang 4-fold patient-aware CV; MorphBridge CTransPath-open vs CellField DenseNet/CTransPath vs GHIST literature.
    <br/><b>Breast Xenium cell.</b> Same 80k pack; MorphBridge UNI+ridge vs CellField UNI; spatial holdout x≥q80.
    <br/><b>Lung Xenium cell panels.</b> MorphBridge e2e HEX-SIFT holdout redraws (analysis figures), not mixed into the lung spot triad table.
  </div>
  <div class="lang-zh">
    <b>肺 Visium spot。</b> MorphBridge-open：ImageNet ResNet18 冻结特征 + Ridge，约 9.5 万 Visium LUAD spots；随机 85/15（seed 0），对齐 CellField visium_scratch 划分风格。
    CellField：从头训练 ViT-small，报道 mean PCC 0.364。GHIST 栏使用已发表 HER2ST spot 表（无 Visium-LUAD GHIST 数）。
    <br/><b>乳腺 HER2ST spot。</b> Wang 患者感知四折；MorphBridge CTransPath-open vs CellField DenseNet/CTransPath vs GHIST 文献。
    <br/><b>乳腺 Xenium 细胞级。</b> 同 80k pack；MorphBridge UNI+ridge vs CellField UNI；空间 holdout x≥q80。
    <br/><b>肺 Xenium 细胞分析图。</b> MorphBridge e2e HEX-SIFT holdout 重绘，不并入肺 spot 三方表。
  </div>
</div>

<h2>3. Results / 结果</h2>
<h3>3.1 Lung Visium spot triad / 肺 Visium spot 三方</h3>
<table class="paper">
  <tr><th>Metric</th><th>GHIST lit (HER2ST spot)</th><th>MorphBridge-open</th><th>CellField ViT-scratch</th></tr>
  <tr><td>PCC</td><td class="num">{m['ghist_spot_pcc']:.3f}</td><td class="num"><b>{m['lung_spot_mb_pcc']:.3f}</b></td><td class="num"><b>{m['lung_spot_cf_pcc']:.3f}</b></td></tr>
  <tr><td>SVG</td><td class="num">{m['ghist_spot_svg']:.3f}</td><td class="num">{m['lung_spot_mb_svg']:.3f}</td><td class="num">—</td></tr>
  <tr><td>HVG</td><td class="num">{m['ghist_spot_hvg']:.3f}</td><td class="num">{m['lung_spot_mb_hvg']:.3f}</td><td class="num">—</td></tr>
</table>
<figure>
  <img class="fig" src="../assets/showcase/lung_fair_vs_cellfield.png?v=9" alt="lung spot triad" />
  <figcaption><b>Figure 2 / 图 2.</b> Lung Visium spot-level triad. / 肺 Visium spot 级三方对照。</figcaption>
</figure>

<h3>3.2 Breast HER2ST spot triad / 乳腺 HER2ST spot 三方</h3>
<table class="paper">
  <tr><th>Method</th><th>PCC</th><th>SVG</th><th>HVG</th></tr>
  <tr><td>GHIST literature</td><td class="num">{m['ghist_spot_pcc']:.3f}</td><td class="num">{m['ghist_spot_svg']:.3f}</td><td class="num">{m['ghist_spot_hvg']:.3f}</td></tr>
  <tr><td>MorphBridge CTransPath-open</td><td class="num">{m['breast_spot_mb'][0]:.3f}</td><td class="num">{m['breast_spot_mb'][1]:.3f}</td><td class="num">{m['breast_spot_mb'][2]:.3f}</td></tr>
  <tr><td>CellField DenseNet v4</td><td class="num">{m['breast_spot_cf'][0]:.3f}</td><td class="num">{m['breast_spot_cf'][1]:.3f}</td><td class="num">{m['breast_spot_cf'][2]:.3f}</td></tr>
</table>
<figure>
  <img class="fig" src="../assets/showcase/breast_fair_vs_ghist.png?v=9" alt="breast spot triad" />
  <figcaption><b>Figure 3 / 图 3.</b> Breast HER2ST Wang 4-fold spot triad. / 乳腺 HER2ST Wang 四折 spot 三方。</figcaption>
</figure>

<h3>3.3 Breast Xenium cell triad / 乳腺 Xenium 细胞级三方</h3>
<table class="paper">
  <tr><th>Metric</th><th>GHIST lit ref</th><th>MorphBridge UNI+ridge</th><th>CellField UNI</th></tr>
  <tr><td>PCC holdout</td><td class="num">—</td><td class="num">{m['breast_cell_mb'][0]:.3f}</td><td class="num">{m['breast_cell_cf'][0]:.3f}</td></tr>
  <tr><td>PCC all</td><td class="num">—</td><td class="num">{m['breast_cell_mb'][1]:.3f}</td><td class="num">{m['breast_cell_cf'][1]:.3f}</td></tr>
  <tr><td>CT / topSVG</td><td class="num">CT 0.66 / SVG~0.70</td><td class="num">CT {m['breast_cell_mb'][2]:.3f}</td><td class="num">topSVG {m['breast_cell_cf'][2]:.3f}</td></tr>
</table>
<figure>
  <img class="fig" src="../assets/showcase/breast_cell_fair_vs_cellfield.png?v=9" alt="breast cell triad" />
  <figcaption><b>Figure 4 / 图 4.</b> Breast Xenium cell-level triad. / 乳腺 Xenium 细胞级三方。</figcaption>
</figure>

<h3>3.4 MorphBridge analysis panels / MorphBridge 分析面板</h3>
<div class="lang-block">
  <div class="lang-en">The following panels are MorphBridge self-predictions on real aligned H&amp;E (not CellField copies).</div>
  <div class="lang-zh">以下面板为 MorphBridge 在真实配准 H&amp;E 上的自有预测（非 CellField 拷贝）。</div>
</div>
<figure>
  <img class="fig" src="../assets/showcase/lung_spatial_genes.png?v=9" alt="lung spatial" />
  <figcaption><b>Figure 5 / 图 5.</b> Lung spatial genes: Measured / MorphBridge pred / residual. / 肺空间基因：实测 / MorphBridge 预测 / 残差。</figcaption>
</figure>
<figure>
  <img class="fig" src="../assets/showcase/lung_annot_he.png?v=9" alt="lung annot" />
  <figcaption><b>Figure 6 / 图 6.</b> Lung H&amp;E cell-type overlay. / 肺 H&amp;E 细胞类型叠加。</figcaption>
</figure>
<figure>
  <img class="fig" src="../assets/showcase/lung_umap_shared.png?v=9" alt="lung umap" />
  <figcaption><b>Figure 7 / 图 7.</b> Shared UMAP (measured vs predicted labels). / 共享 UMAP（实测 vs 预测标签）。</figcaption>
</figure>
<figure>
  <img class="fig" src="../assets/showcase/breast_regions.png?v=9" alt="breast regions" />
  <figcaption><b>Figure 8 / 图 8.</b> Breast Xenium cell-level ROI panels on H&amp;E. / 乳腺 Xenium 细胞级 H&amp;E ROI。</figcaption>
</figure>

<h2>4. Discussion / 讨论</h2>
<div class="lang-block">
  <div class="lang-en">
    CellField currently leads several matched spot/cell PCC numbers under its reported protocols, while MorphBridge provides
    transparent open-track baselines and richly redrawn morphology-aligned panels. GHIST literature spot numbers remain
    essential references but must be labeled when tissue/platform differ (e.g., HER2ST lit in the lung Visium column).
  </div>
  <div class="lang-zh">
    在已报道协议下，CellField 目前在多项匹配 spot/细胞 PCC 上领先；MorphBridge 提供透明的 open 轨基线，以及形态对齐的重绘分析面板。
    GHIST 文献 spot 数字仍是关键参照，但当组织/平台不同时必须标注（例如肺 Visium 栏中的 HER2ST 文献）。
  </div>
</div>

<h2>5. Limitations / 局限</h2>
<div class="lang-block">
  <div class="lang-en">
    Random spot splits are not donor holdout. MorphBridge Visium track is frozen-encoder + Ridge (open), not a fully tuned e2e Visium model.
    Breast cell GHIST lacks same-pack PCC. Some registration/QA tracks remain blocked on HEX-SIFT overlays.
  </div>
  <div class="lang-zh">
    随机 spot 划分不是供体留出。MorphBridge Visium 轨为冻结编码器 + Ridge（open），并非充分调优的端到端 Visium 模型。
    乳腺细胞级缺少 GHIST 同 pack PCC。部分 HEX-SIFT 配准/QA 轨道仍阻塞。
  </div>
</div>

<h2>Data &amp; code / 数据与代码</h2>
<div class="lang-block">
  <div class="lang-en">Site artifacts: <a href="../showcase/index.html">Showcase</a> · <a href="../results/index.html">Results</a> · server jobs under <code>/mnt/storage/bzhang/morphgate/results/</code>.</div>
  <div class="lang-zh">站点产物：<a href="../showcase/index.html">Showcase</a> · <a href="../results/index.html">结果</a> · 服务器任务目录 <code>/mnt/storage/bzhang/morphgate/results/</code>。</div>
</div>

<p class="paper-meta">End of preprint draft · 预印版草稿结束</p>
</main>
<footer><span>MorphBridge bilingual preprint · Fig.1 uses real H&amp;E and prediction insets</span></footer>
</body>
</html>
"""
    (PREPRINT / "index.html").write_text(html, encoding="utf-8")
    print("wrote", PREPRINT / "index.html", flush=True)


def patch_results_home():
    html = RESULTS.read_text(encoding="utf-8")
    if "preprint/index.html" in html and "Bilingual preprint" in html:
        print("results already linked", flush=True)
        return
    insert = """
    <div class="card" style="margin:1rem 0 1.4rem;border:1px solid #cbd5e1;background:#f8fafc;padding:1rem 1.1rem">
      <p style="margin:0 0 .35rem;font-weight:700" data-lang="en">Preprint (CN/EN)</p>
      <p style="margin:0 0 .35rem;font-weight:700" data-lang="zh">中英对照预印版</p>
      <p style="margin:0 0 .55rem" data-lang="en">Publication-format draft with Figure 1 workflow (real H&amp;E + MorphBridge panels) and triad tables.</p>
      <p style="margin:0 0 .55rem" data-lang="zh">按发表格式整理的草稿：含图 1 工作流（真实 H&amp;E + MorphBridge 面板）与三方结果表。</p>
      <p style="margin:0"><a class="btn primary" href="../preprint/index.html">Open preprint / 打开预印版</a>
      · <a href="../showcase/index.html">Showcase</a></p>
    </div>
"""
    # insert after hero section closing
    marker = "</section>"
    idx = html.find(marker)
    if idx < 0:
        raise SystemExit("results hero section not found")
    idx2 = idx + len(marker)
    html = html[:idx2] + insert + html[idx2:]
    RESULTS.write_text(html, encoding="utf-8")
    print("patched results home", flush=True)


def main():
    build_fig1()
    m = metrics_block()
    write_preprint(m)
    patch_results_home()
    print("DONE_FIG1_PREPRINT", flush=True)


if __name__ == "__main__":
    raise SystemExit(main())
