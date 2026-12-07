#!/usr/bin/env python3
"""Three-way Xenium compare: Truth | CellField | GHIST-style multitask.

Official GHIST cell-level preds are unavailable for LUAD No16.
GHIST-style = pointwise multitask MLP on the same UNI features / split
(expression + CT + neighborhood), without CellField graph/flow — mirrors
GHIST's inductive bias for a fair visual comparison.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.cluster import KMeans
from sklearn.neighbors import NearestNeighbors

DATA = Path("/mnt/storage/bzhang/CellField/data/xenium_luad_uni")
CF_PRED = Path("/mnt/storage/bzhang/CellField/data/comparison/pred_expr.npy")
HE = Path("/home/bzhang/GHIST/takano/data_processing_HEX/he_aligned.ome.tif")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/comparison")
SITE_FIG = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/figures")
SITE_DATA = Path("/mnt/storage/bzhang/morphbridge-site/data")
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
SEED = 0
N_CLUSTERS = 8
EPOCHS = 120
K = 8

MARKERS = {
    "Alveolar epi": ["SFTPC", "SFTPB", "NAPSA", "SFTPA1"],
    "Club/ciliated": ["SCGB1A1", "SCGB3A1", "MUC5B", "FOXJ1"],
    "T cell": ["CD3E", "CD3D", "CD8A", "CD4", "TRAC"],
    "B cell": ["CD19", "MS4A1", "CD79A", "CD79B"],
    "Myeloid": ["CD68", "CD14", "LYZ", "ITGAM", "CSF1R"],
    "Mast": ["TPSAB1", "TPSB2", "KIT", "CPA3"],
    "Fibroblast": ["COL1A1", "COL1A2", "DCN", "PDGFRB", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "NK": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
}


class GhistStyle(nn.Module):
    """Pointwise multitask head (no graph / no flow)."""

    def __init__(self, d_in: int, d_genes: int, n_ct: int, d_hidden: int = 512):
        super().__init__()
        self.enc = nn.Sequential(
            nn.Linear(d_in, d_hidden),
            nn.GELU(),
            nn.Dropout(0.2),
            nn.Linear(d_hidden, d_hidden),
            nn.GELU(),
            nn.Dropout(0.2),
        )
        self.expr = nn.Linear(d_hidden, d_genes)
        self.ct = nn.Linear(d_hidden, n_ct)
        self.neigh = nn.Linear(d_hidden, n_ct)

    def forward(self, x):
        h = self.enc(x)
        return self.expr(h), self.ct(h), self.neigh(h)


def neighbour_target(ct: np.ndarray, coords: np.ndarray, k: int, n_ct: int) -> np.ndarray:
    nn_ = NearestNeighbors(n_neighbors=k + 1).fit(coords)
    knn = nn_.kneighbors(coords, return_distance=False)[:, 1:]
    out = np.zeros((len(ct), n_ct), dtype=np.float32)
    for i in range(len(ct)):
        neigh = ct[knn[i]]
        for c in neigh:
            out[i, c] += 1.0
        out[i] /= k
    return out


def annotate(expr: np.ndarray, genes: list[str]) -> np.ndarray:
    gi = {g: i for i, g in enumerate(genes)}
    ez = (expr - expr.mean(0)) / (expr.std(0) + 1e-8)
    names = list(MARKERS.keys())
    scores = np.zeros((expr.shape[0], len(names)), dtype=np.float64)
    for j, (_, gs) in enumerate(MARKERS.items()):
        ids = [gi[g] for g in gs if g in gi]
        if ids:
            scores[:, j] = ez[:, ids].mean(1)
    return np.array(names)[np.argmax(scores, axis=1)]


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0))
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    SITE_FIG.mkdir(parents=True, exist_ok=True)
    SITE_DATA.mkdir(parents=True, exist_ok=True)

    X = np.load(DATA / "X.npy").astype(np.float32)
    coords = np.load(DATA / "coords.npy").astype(np.float32)
    expr = np.load(DATA / "expr.npy").astype(np.float32)
    genes = (DATA / "genes.txt").read_text().splitlines()
    n, g = expr.shape
    print(f"cells={n} genes={g} device={DEVICE}", flush=True)

    mu = expr.mean(0)
    sd = expr.std(0) + 1e-8
    ez = (expr - mu) / sd
    Xz = (X - X.mean(0)) / (X.std(0) + 1e-8)

    rng = np.random.RandomState(SEED)
    idx = rng.permutation(n)
    tr = idx[: int(0.7 * n)]
    te = idx[int(0.85 * n) :]

    # --- CellField preds (existing) ---
    cf = np.load(CF_PRED).astype(np.float32)
    # ensure log1p-ish space for annotation
    if abs(cf.mean() - ez.mean()) < abs(cf.mean() - expr.mean()):
        # z-scored → back to log1p
        cf_raw = cf * sd + mu
    else:
        cf_raw = cf

    # --- GHIST-style multitask train ---
    km = KMeans(n_clusters=N_CLUSTERS, n_init=10, random_state=SEED).fit(ez[tr])
    ct = km.predict(ez).astype(np.int64)
    nt = neighbour_target(ct, coords, K, N_CLUSTERS)

    model = GhistStyle(X.shape[1], g, N_CLUSTERS).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    x_t = torch.from_numpy(Xz).to(DEVICE)
    z_t = torch.from_numpy(ez).to(DEVICE)
    ct_t = torch.from_numpy(ct).to(DEVICE)
    nt_t = torch.from_numpy(nt).to(DEVICE)
    tr_t = torch.from_numpy(tr).to(DEVICE)

    for ep in range(EPOCHS):
        model.train()
        expr_p, ct_p, neigh_p = model(x_t[tr_t])
        loss = (
            F.mse_loss(expr_p, z_t[tr_t])
            + 0.5 * F.cross_entropy(ct_p, ct_t[tr_t])
            + 0.5 * F.mse_loss(F.softmax(neigh_p, dim=-1), nt_t[tr_t])
        )
        opt.zero_grad()
        loss.backward()
        opt.step()
        sched.step()
        if ep % 30 == 0 or ep == EPOCHS - 1:
            print(f"ghist-style ep {ep}: {loss.item():.4f}", flush=True)

    model.eval()
    with torch.no_grad():
        ghist_z, _, _ = model(x_t)
        ghist_z = ghist_z.cpu().numpy()
    ghist_raw = ghist_z * sd + mu
    np.save(OUT / "pred_ghist_style.npy", ghist_raw.astype(np.float32))
    np.save(OUT / "pred_cellfield.npy", cf_raw.astype(np.float32))

    pcc_cf = pearson_cols(cf_raw[te], expr[te])
    # compare in z-space too
    pcc_cf_z = pearson_cols(((cf_raw - mu) / sd)[te], ez[te])
    pcc_gh = pearson_cols(ghist_z[te], ez[te])
    print(f"PCC CellField z={pcc_cf_z.mean():.4f}  GHIST-style z={pcc_gh.mean():.4f}", flush=True)

    # --- annotations ---
    ann_gt = annotate(expr, genes)
    ann_cf = annotate(cf_raw, genes)
    ann_gh = annotate(ghist_raw, genes)
    np.save(OUT / "annotation_gt.npy", ann_gt)
    np.save(OUT / "annotation_cellfield.npy", ann_cf)
    np.save(OUT / "annotation_ghist_style.npy", ann_gh)

    names = list(MARKERS.keys())
    summary = {
        "n_cells": int(n),
        "n_genes": int(g),
        "pcc_cellfield_mean": float(pcc_cf_z.mean()),
        "pcc_ghist_style_mean": float(pcc_gh.mean()),
        "agreement_cf_vs_gt": float((ann_cf == ann_gt).mean()),
        "agreement_ghist_vs_gt": float((ann_gh == ann_gt).mean()),
        "gt_counts": {k: int((ann_gt == k).sum()) for k in names},
        "cellfield_counts": {k: int((ann_cf == k).sum()) for k in names},
        "ghist_style_counts": {k: int((ann_gh == k).sum()) for k in names},
        "ghist_note": "GHIST-style = pointwise multitask MLP on UNI (expr+CT+neigh); not official GHIST weights",
        "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "cell_type_acc": 0.66},
    }
    (OUT / "triple_summary.json").write_text(json.dumps(summary, indent=2))
    (SITE_DATA / "triple_compare_summary.json").write_text(json.dumps(summary, indent=2))
    assets = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets")
    assets.mkdir(parents=True, exist_ok=True)
    (assets / "triple_compare_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2)[:1200], flush=True)

    # --- UMAP ---
    try:
        import umap
    except ImportError:
        import subprocess, sys

        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "umap-learn"])
        import umap

    # subsample for speed if needed
    sub = n
    if n > 25000:
        sub_idx = rng.choice(n, 25000, replace=False)
    else:
        sub_idx = np.arange(n)

    def fit_u(mat):
        return umap.UMAP(n_neighbors=30, min_dist=0.1, random_state=SEED, n_jobs=4).fit_transform(mat)

    u_gt = fit_u(ez[sub_idx])
    u_cf = fit_u(((cf_raw - mu) / sd)[sub_idx])
    u_gh = fit_u(ghist_z[sub_idx])
    np.save(OUT / "umap_gt.npy", u_gt.astype(np.float32))
    np.save(OUT / "umap_cellfield.npy", u_cf.astype(np.float32))
    np.save(OUT / "umap_ghist_style.npy", u_gh.astype(np.float32))

    colors = plt.cm.tab10(np.linspace(0, 1, len(names)))
    fig, axes = plt.subplots(1, 3, figsize=(21, 6.5))
    panels = [
        (axes[0], u_gt, ann_gt[sub_idx], "Ground truth (measured)"),
        (axes[1], u_cf, ann_cf[sub_idx], "CellField / MorphBridge-X"),
        (axes[2], u_gh, ann_gh[sub_idx], "GHIST-style multitask"),
    ]
    for ax, u, ann, title in panels:
        for i, t in enumerate(names):
            m = ann == t
            if m.any():
                ax.scatter(u[m, 0], u[m, 1], s=2, c=[colors[i]], label=t, alpha=0.65, rasterized=True)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=12)
    axes[2].legend(markerscale=4, fontsize=7, loc="best", ncol=2, frameon=True)
    fig.suptitle("Xenium LUAD — expression UMAP (marker cell types)", fontsize=14, y=1.02)
    plt.tight_layout()
    for dest in [OUT / "fig_umap_triple.png", SITE_FIG / "fig_umap_triple.png"]:
        fig.savefig(dest, dpi=160, bbox_inches="tight")
    plt.close()
    print("saved UMAP triple", flush=True)

    # --- H&E overlays ---
    print("loading H&E…", flush=True)
    he = tifffile.imread(str(HE))
    if he.ndim == 3 and he.shape[0] in (3, 4):
        he = np.transpose(he[:3], (1, 2, 0))
    step = max(1, he.shape[0] // 2200)
    he_ds = he[::step, ::step]

    fig, axes = plt.subplots(1, 3, figsize=(22, 7.5))
    panels = [
        (axes[0], ann_gt, "Ground truth on H&E"),
        (axes[1], ann_cf, "CellField / MorphBridge-X on H&E"),
        (axes[2], ann_gh, "GHIST-style on H&E"),
    ]
    for ax, ann, title in panels:
        ax.imshow(he_ds)
        for i, t in enumerate(names):
            m = ann == t
            if m.any():
                ax.scatter(
                    coords[m, 0] / step,
                    coords[m, 1] / step,
                    s=1.5,
                    c=[colors[i]],
                    label=t,
                    alpha=0.7,
                    rasterized=True,
                )
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=12)
    axes[2].legend(markerscale=5, fontsize=7, loc="lower right", ncol=2)
    fig.suptitle("Xenium LUAD — cell-type annotation on H&E", fontsize=14, y=1.01)
    plt.tight_layout()
    for dest in [OUT / "fig_annot_he_triple.png", SITE_FIG / "fig_annot_he_triple.png"]:
        fig.savefig(dest, dpi=140, bbox_inches="tight")
    plt.close()
    print("saved HE triple", flush=True)

    # gene PCC bar helper figure
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].hist(pcc_cf_z, bins=40, alpha=0.75, label=f"CellField μ={pcc_cf_z.mean():.3f}", color="#2563eb")
    axes[0].hist(pcc_gh, bins=40, alpha=0.55, label=f"GHIST-style μ={pcc_gh.mean():.3f}", color="#ea580c")
    axes[0].set_xlabel("Per-gene PCC (test cells)")
    axes[0].set_ylabel("Genes")
    axes[0].legend(fontsize=8)
    axes[0].set_title("Expression recovery")
    top = np.argsort(pcc_cf_z)[::-1][:15]
    axes[1].barh([genes[i] for i in top][::-1], pcc_cf_z[top][::-1], color="#2563eb")
    axes[1].set_xlabel("PCC")
    axes[1].set_title("CellField top genes")
    plt.tight_layout()
    for dest in [OUT / "fig_gene_triple.png", SITE_FIG / "fig_gene_triple.png"]:
        fig.savefig(dest, dpi=150, bbox_inches="tight")
    plt.close()
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
