#!/usr/bin/env python3
"""Build MorphBridge showcase: best lung results + breast fair-vs-GHIST panel."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SITE = Path("/mnt/storage/bzhang/morphbridge-site")
DOCS = SITE / "docs"
OUT = DOCS / "assets" / "showcase"
CF_DOCS = Path("/mnt/storage/bzhang/CellField/cellfield/docs")
CF_BREAST = Path("/mnt/storage/bzhang/CellField/data/breast_figures")
SUMMARY_OUT = SITE / "data" / "SHOWCASE_SUMMARY.json"

LUAD = json.loads(
    Path("/mnt/storage/bzhang/morphgate/results/cellfield/e2e_hexsift_luad/summary.json").read_text()
)
BEAT = json.loads(
    Path("/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist/summary.json").read_text()
)
CF_SUM = json.loads(
    Path("/mnt/storage/bzhang/morphgate/results/cellfield/CELLFIELD_SUMMARY.json").read_text()
)
ABL = json.loads((SITE / "data" / "cur02_min_ablation.json").read_text())

HER2ST_FOLDS = [
    {"fold": 0, "pcc_mean": 0.46597886586190734, "svg_pcc": 0.3380722359641565, "hvg_pcc": 0.3363391674775471},
    {"fold": 1, "pcc_mean": 0.13555372064246618, "svg_pcc": 0.2562513606882466, "hvg_pcc": 0.13912669651707302},
    {"fold": 2, "pcc_mean": -0.025206410005692178, "svg_pcc": 0.16735053652277967, "hvg_pcc": 0.082045498410368},
    {"fold": 3, "pcc_mean": 0.2620753360408157, "svg_pcc": 0.3310310778287886, "hvg_pcc": 0.2418554704613016},
]


def copy_figs():
    OUT.mkdir(parents=True, exist_ok=True)
    mapping = {
        # lung analysis
        "lung_spatial_genes.png": CF_DOCS / "fig_spatial_genes.png",
        "lung_gene_pcc.png": CF_DOCS / "fig_gene_v2.png",
        "lung_annot_he.png": CF_DOCS / "fig_annot_he_luca.png",
        "lung_umap_shared.png": CF_DOCS / "fig_umap_shared_luca_coarse.png",
        "lung_umap_marker.png": CF_DOCS / "fig_umap_shared_marker.png",
        "lung_regions.png": CF_DOCS / "fig_annot_he_regions.png",
        "lung_composition.png": CF_DOCS / "fig_celltype_composition.png",
        "lung_tsne_umap.png": CF_DOCS / "fig_tsne_umap_celltype.png",
        "lung_volcano.png": CF_DOCS / "fig_volcano.png",
        "lung_cna.png": CF_DOCS / "fig_cna_heatmap.png",
        "qa_no17_A.png": DOCS / "assets/cur_lit_grandqc01/overlays/Xenium_LUAD_No17/A_raw_fold_blur.png",
        "qa_no17_B.png": DOCS / "assets/cur_lit_grandqc01/overlays/Xenium_LUAD_No17/B_aligned_black_wedge.png",
        "qa_tsu41_A.png": DOCS / "assets/cur_lit_grandqc01/overlays/Xenium_TSU-41/A_raw_fold_blur.png",
        "qa_tsu41_C.png": DOCS / "assets/cur_lit_grandqc01/overlays/Xenium_TSU-41/C_residual_scatter.png",
        # breast
        "breast_spatial.png": CF_BREAST / "fig_spatial_genes_breast.png",
        "breast_annot.png": CF_BREAST / "fig_annot_he_breast.png",
        "breast_umap.png": CF_BREAST / "fig_umap_breast.png",
        "breast_regions.png": CF_BREAST / "fig_regions_breast.png",
        "breast_tsne_umap.png": CF_BREAST / "fig_tsne_umap_breast.png",
    }
    copied = {}
    for dest, src in mapping.items():
        if src.exists():
            shutil.copy2(src, OUT / dest)
            copied[dest] = str(src)
        else:
            print("MISSING", src)
    return copied


def plot_breast_fair():
    ghist = CF_SUM["published_ghist"]
    cf = CF_SUM["cellfield_her2st_v4_densenet"]
    ctrans = CF_SUM["her2st_ctrans"]
    labels = ["PCC mean", "SVG PCC", "HVG PCC"]
    gvals = [ghist["pcc_mean"], ghist["svg_pcc"], ghist["hvg_pcc"]]
    cvals = [cf["pcc_mean"], cf["svg_pcc"], cf["hvg_pcc"]]
    tvals = [ctrans["pcc_mean"], ctrans["svg_pcc"], ctrans["hvg_pcc"]]
    x = np.arange(len(labels))
    w = 0.25
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    ax.bar(x - w, gvals, w, label="GHIST literature (HER2ST)", color="#94a3b8")
    ax.bar(x, cvals, w, label="CellField DenseNet Wang-4fold", color="#2563eb")
    ax.bar(x + w, tvals, w, label="CellField CTransPath Wang-4fold", color="#059669")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 0.35)
    ax.set_ylabel("Score")
    ax.set_title("Breast HER2ST fair task · Wang 4-fold vs published GHIST")
    ax.legend(fontsize=8, loc="upper left")
    ax.axhline(0.16, color="#64748b", ls="--", lw=0.8, alpha=0.5)
    for i, (g, c, t) in enumerate(zip(gvals, cvals, tvals)):
        ax.text(i - w, g + 0.008, f"{g:.3f}", ha="center", fontsize=7)
        ax.text(i, c + 0.008, f"{c:.3f}", ha="center", fontsize=7)
        ax.text(i + w, t + 0.008, f"{t:.3f}", ha="center", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "breast_fair_vs_ghist.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # per-fold honesty
    fig, ax = plt.subplots(figsize=(8.2, 3.8))
    folds = [d["fold"] for d in HER2ST_FOLDS]
    pccs = [d["pcc_mean"] for d in HER2ST_FOLDS]
    svgs = [d["svg_pcc"] for d in HER2ST_FOLDS]
    ax.plot(folds, pccs, "o-", label="CellField PCC", color="#2563eb")
    ax.plot(folds, svgs, "s-", label="CellField SVG", color="#7c3aed")
    ax.axhline(0.16, color="#64748b", ls="--", label="GHIST PCC lit 0.16")
    ax.axhline(0.27, color="#94a3b8", ls=":", label="GHIST SVG lit 0.27")
    ax.axhline(0.0, color="#cbd5e1", lw=0.8)
    ax.set_xticks(folds)
    ax.set_xlabel("Wang fold")
    ax.set_ylabel("Score")
    ax.set_title("HER2ST per-fold (macro mean hides fold-2 collapse)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "breast_her2st_per_fold.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_lung_best():
    fig, ax = plt.subplots(figsize=(8.2, 4.0))
    metrics = ["PCC mean", "SVG50", "Within-type", "CT acc"]
    last6 = [LUAD["pcc_mean"], LUAD["svg50_pcc"], LUAD["within_type_pcc"], LUAD["celltype_accuracy"]]
    beat = [BEAT["pcc_mean"], BEAT["svg50_pcc"], BEAT["within_type_pcc"], BEAT["celltype_accuracy"]]
    x = np.arange(len(metrics))
    w = 0.35
    ax.bar(x - w / 2, last6, w, label="Best lung e2e (UNI last-6)", color="#2563eb")
    ax.bar(x + w / 2, beat, w, label="Beat/full-UNI e2e", color="#f59e0b")
    ax.set_xticks(x)
    ax.set_xticklabels(metrics)
    ax.set_title("Lung Xenium holdout (No17+TSU-41) · oracle coords")
    ax.legend(fontsize=8)
    for i, (a, b) in enumerate(zip(last6, beat)):
        ax.text(i - w / 2, a + 0.01, f"{a:.3f}", ha="center", fontsize=7)
        ax.text(i + w / 2, b + 0.01, f"{b:.3f}", ha="center", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "lung_best_metrics.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # donor split from ablation arm B (same last-6 family, has per_donor)
    b = ABL["arms"]["B_expr_last6"]["per_donor"]
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    donors = list(b.keys())
    vals = [b[d]["pcc_mean"] for d in donors]
    ax.bar(donors, vals, color=["#ef4444", "#22c55e"])
    ax.set_ylabel("PCC mean")
    ax.set_title("Lung holdout is donor-skewed (ablation B last-6 family)")
    for i, v in enumerate(vals):
        ax.text(i, v + 0.005, f"{v:.3f}", ha="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "lung_donor_skew.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def write_html(copied: dict):
    html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>MorphBridge Showcase — 肺最佳结果 · 乳腺公平对 GHIST</title>
<link rel="stylesheet" href="../assets/styles.css?v=5" />
<style>
  .banner{{background:#1e293b;color:#e2e8f0;padding:14px 16px;border-radius:10px;margin:16px 0;line-height:1.6}}
  .grid2{{display:grid;grid-template-columns:1fr 1fr;gap:14px}}
  @media(max-width:900px){{.grid2{{grid-template-columns:1fr}}}}
  .metric{{font-size:1.6rem;font-weight:700;color:#2563eb}}
  .muted{{color:#64748b;font-size:.9rem}}
  table.compact td,table.compact th{{padding:8px 10px}}
  img.fig{{width:100%;border:1px solid #e2e8f0;border-radius:8px}}
</style>
</head>
<body>
<header class="topbar">
  <div class="topbar-inner">
    <a class="brand" href="../index.html">MorphBridge</a>
    <nav class="nav">
      <a href="../index.html">首页</a>
      <a class="active" href="index.html">Showcase</a>
      <a href="../results/index.html">结果</a>
      <a href="../compare/index.html">QA</a>
      <a href="../gap/index.html">差距</a>
    </nav>
  </div>
</header>
<main class="wrap">
<section class="hero">
  <p class="eyebrow">分轨展示 · 2026-12-10</p>
  <h1>肺上展示最好结果；乳腺上公平对 GHIST</h1>
  <p class="lead">肺不拿 HER2ST 的 0.16/0.27 当靶心。乳腺用 Wang 4-fold HER2ST 与文献 GHIST 同任务比较，并公开 fold 方差。</p>
</section>

<div class="banner">
  <b>口径硬规则：</b>
  肺 = Xenium 单细胞 holdout（No17+TSU-41），oracle 坐标，不是 H&amp;E 核检测端到端。
  乳腺 = HER2ST spot / Wang 4-fold，对比的是 <b>GHIST 原文乳腺 spot 数字</b>（PCC 0.16 / SVG 0.27），不是肺。
</div>

<h2>① 肺 · 目前最好的 holdout 结果</h2>
<div class="card">
  <p>主结果：<b>UNI last-6 e2e</b>（<code>e2e_hexsift_luad</code>）优于 full-UNI beat 跑。</p>
  <table class="compact">
    <tr><th>指标</th><th>Best lung (last-6)</th><th>Beat full-UNI</th><th>备注</th></tr>
    <tr><td>PCC mean</td><td class="metric" style="font-size:1.1rem">{LUAD['pcc_mean']:.3f}</td><td>{BEAT['pcc_mean']:.3f}</td><td>302 real genes · holdout pooled</td></tr>
    <tr><td>SVG50</td><td><b>{LUAD['svg50_pcc']:.3f}</b></td><td>{BEAT['svg50_pcc']:.3f}</td><td>train-defined SVG</td></tr>
    <tr><td>Within-type PCC</td><td>{LUAD['within_type_pcc']:.3f}</td><td>{BEAT['within_type_pcc']:.3f}</td><td></td></tr>
    <tr><td>Cell-type acc / macro-F1</td><td>{LUAD['celltype_accuracy']:.3f} / {LUAD['celltype_macro_f1']:.3f}</td><td>{BEAT['celltype_accuracy']:.3f} / {BEAT['celltype_macro_f1']:.3f}</td><td>9 coarse types</td></tr>
    <tr><td>n test patches</td><td>{LUAD['n_test_patches']}</td><td>{BEAT['n_test_patches']}</td><td>oracle Xenium coords</td></tr>
  </table>
  <p class="muted">探索性消融单种子里 E 臂可到 PCC≈0.121，但不作主结论。信号高度偏 TSU-41，No17≈0（配准/黑楔问题另见 QA）。</p>
  <div class="grid2">
    <figure><img class="fig" src="../assets/showcase/lung_best_metrics.png" alt="lung metrics"><figcaption>图 L1 · last-6 vs beat</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_donor_skew.png" alt="donor skew"><figcaption>图 L2 · holdout 供体偏斜（消融 B 族）</figcaption></figure>
  </div>
</div>

<h2>② 肺 · 分析图（表达 / 注释 / UMAP / 区域）</h2>
<div class="card">
  <div class="grid2">
    <figure><img class="fig" src="../assets/showcase/lung_spatial_genes.png" alt="spatial"><figcaption>空间基因实测 vs 预测 vs 误差</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_gene_pcc.png" alt="gene pcc"><figcaption>逐基因 PCC 分布</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_annot_he.png" alt="annot"><figcaption>H&amp;E 细胞类型注释叠加</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_regions.png" alt="regions"><figcaption>多区域 H&amp;E 标注</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_umap_shared.png" alt="umap"><figcaption>共享 UMAP（一致率低=表达保真瓶颈）</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_umap_marker.png" alt="marker"><figcaption>共享 UMAP + marker-score</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_composition.png" alt="composition"><figcaption>细胞类型组成</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/lung_tsne_umap.png" alt="tsne"><figcaption>tSNE/UMAP 多视图</figcaption></figure>
  </div>
</div>

<h2>③ 肺 · QC / 失败模式分析</h2>
<div class="card">
  <div class="grid2">
    <figure><img class="fig" src="../assets/showcase/qa_no17_A.png" alt="no17 A"><figcaption>No17 · A 类原始伪影</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/qa_no17_B.png" alt="no17 B"><figcaption>No17 · B 类对齐黑楔</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/qa_tsu41_A.png" alt="tsu41 A"><figcaption>TSU-41 · A 类</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/qa_tsu41_C.png" alt="tsu41 C"><figcaption>TSU-41 · C 类配准残差</figcaption></figure>
  </div>
  <p class="muted">A/B/C 禁止混谈；删难区升 PCC ≠ 模型变强。</p>
</div>

<h2>④ 乳腺 · 公平对 GHIST（HER2ST · Wang 4-fold）</h2>
<div class="card">
  <p>这是 GHIST 原文有标准表的任务。CellField DenseNet spot-as-node Wang 4-fold macro：</p>
  <table class="compact">
    <tr><th></th><th>PCC</th><th>SVG</th><th>HVG</th></tr>
    <tr><td>GHIST 文献</td><td>0.160</td><td>0.270</td><td>0.200</td></tr>
    <tr><td><b>CellField DenseNet v4</b></td><td><b>0.210</b></td><td><b>0.273</b></td><td>0.200</td></tr>
    <tr><td>CellField CTransPath</td><td>0.239</td><td>0.192</td><td>0.164</td></tr>
  </table>
  <p class="muted">DenseNet 在 PCC/SVG 上同时不低于文献 GHIST；CTransPath PCC 更高但 SVG 掉了。Fold2 PCC 为负，macro 不能当稳定泛化。</p>
  <div class="grid2">
    <figure><img class="fig" src="../assets/showcase/breast_fair_vs_ghist.png" alt="breast fair"><figcaption>图 B1 · 同任务对比文献 GHIST</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/breast_her2st_per_fold.png" alt="per fold"><figcaption>图 B2 · 分 fold 诚实展示</figcaption></figure>
  </div>
  <div class="grid2">
    <figure><img class="fig" src="../assets/showcase/breast_spatial.png" alt="breast spatial"><figcaption>乳腺空间基因</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/breast_annot.png" alt="breast annot"><figcaption>乳腺 H&amp;E 注释</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/breast_umap.png" alt="breast umap"><figcaption>乳腺 UMAP</figcaption></figure>
    <figure><img class="fig" src="../assets/showcase/breast_regions.png" alt="breast regions"><figcaption>乳腺多区域</figcaption></figure>
  </div>
</div>

<h2>⑤ 接下来做什么（按你这句指令）</h2>
<div class="card">
  <ol>
    <li><b>肺：</b>继续展示/巩固 best last-6 分析图；不把乳腺 0.16 当肺靶心。</li>
    <li><b>乳腺：</b>维持 Wang 4-fold 公平轨；下一步可补官方 GHIST 同折同机复现列（literature 列保留）。</li>
    <li>不把 oracle 肺单细胞与 HER2ST spot 合成一张“打赢 GHIST”。</li>
  </ol>
</div>
</main>
<footer><span>MorphBridge showcase · generated from server artifacts</span></footer>
</body>
</html>
"""
    page = DOCS / "showcase" / "index.html"
    page.parent.mkdir(parents=True, exist_ok=True)
    page.write_text(html, encoding="utf-8")
    print("wrote", page)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    copied = copy_figs()
    plot_lung_best()
    plot_breast_fair()
    write_html(copied)
    summary = {
        "lung_best": {
            "run": "e2e_hexsift_luad",
            "pcc_mean": LUAD["pcc_mean"],
            "svg50_pcc": LUAD["svg50_pcc"],
            "within_type_pcc": LUAD["within_type_pcc"],
            "celltype_accuracy": LUAD["celltype_accuracy"],
            "protocol": LUAD["protocol"],
            "localization": "oracle_xenium_coords",
        },
        "lung_beat": {
            "run": "e2e_beat_ghist",
            "pcc_mean": BEAT["pcc_mean"],
            "svg50_pcc": BEAT["svg50_pcc"],
        },
        "breast_fair_her2st": {
            "protocol": "Wang 4-fold spot-as-node",
            "cellfield_densenet_v4": CF_SUM["cellfield_her2st_v4_densenet"],
            "cellfield_ctrans": CF_SUM["her2st_ctrans"],
            "published_ghist": CF_SUM["published_ghist"],
            "per_fold": HER2ST_FOLDS,
            "note": "Compare to GHIST breast HER2ST literature numbers, not lung.",
        },
        "copied_figures": copied,
        "page": "docs/showcase/index.html",
    }
    SUMMARY_OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("SUMMARY", SUMMARY_OUT)


if __name__ == "__main__":
    main()
