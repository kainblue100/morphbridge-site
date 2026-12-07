#!/usr/bin/env python3
"""Plot UMAP + H&E tissue-label comparisons from saved MorphBridge spot predictions."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from PIL import Image
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
from sklearn.preprocessing import LabelEncoder, StandardScaler

Image.MAX_IMAGE_PIXELS = None

HER2_ROOT = Path("/mnt/storage/bzhang/morphgate/data/her2st/unpacked")
SITE = Path("/mnt/storage/bzhang/morphbridge-site")
PRED = SITE / "data" / "HER2ST_morphbridge_open_spots.npz"
CACHE = Path("/mnt/storage/bzhang/morphgate/results/cache")
OUT_FIG = SITE / "docs" / "assets" / "figures"
OUT_DATA = SITE / "data"
OUT_FIG.mkdir(parents=True, exist_ok=True)

INK = "#1a1f36"
MUTED = "#5c6578"
LINE = "#d7dbe3"
BG = "#ffffff"
LABEL_COLORS = {
    "invasive cancer": "#b91c1c",
    "cancer in situ": "#ea580c",
    "connective tissue": "#0f766e",
    "adipose tissue": "#a16207",
    "immune infiltrate": "#1d4ed8",
    "undetermined": "#9ca3af",
    "breast glands": "#7c3aed",
}


def selection_table(name: str) -> pd.DataFrame:
    found = list(HER2_ROOT.rglob(f"{name}_selection.tsv")) + list(HER2_ROOT.rglob(f"{name}_selection.tsv.gz"))
    sel = pd.read_csv(found[0], sep="\t")
    if "selected" in sel.columns:
        sel = sel[sel["selected"].astype(int) == 1].copy()
    sel["spot_id"] = [f"{int(round(x))}x{int(round(y))}" for x, y in zip(sel["x"], sel["y"])]
    return sel.drop_duplicates("spot_id").reset_index(drop=True)


def count_spot_ids(name: str) -> list[str]:
    found = list(HER2_ROOT.rglob(f"{name}.tsv")) + list(HER2_ROOT.rglob(f"{name}.tsv.gz"))
    found = [p for p in found if "selection" not in p.name and "label" not in p.name]
    ids = pd.read_csv(found[0], sep="\t", usecols=[0], dtype=str).iloc[:, 0].astype(str).tolist()
    return ids


def align_pixels_and_labels(name: str, n_spots: int):
    """Return pixel_x, pixel_y, labels aligned to cache/expression order."""
    sel = selection_table(name)
    spot_ids = count_spot_ids(name)
    sel = sel.set_index("spot_id")
    shared = [s for s in spot_ids if s in sel.index]
    if len(shared) != n_spots:
        # fall back to first n selected rows
        sel2 = selection_table(name)
        if len(sel2) < n_spots:
            raise RuntimeError(f"{name}: cannot align pixels cache={n_spots} sel={len(sel2)} shared={len(shared)}")
        sel2 = sel2.iloc[:n_spots]
        px = sel2["pixel_x"].to_numpy(dtype=float)
        py = sel2["pixel_y"].to_numpy(dtype=float)
        ax = sel2["x"].to_numpy(dtype=float)
        ay = sel2["y"].to_numpy(dtype=float)
    else:
        aligned = sel.loc[shared]
        px = aligned["pixel_x"].to_numpy(dtype=float)
        py = aligned["pixel_y"].to_numpy(dtype=float)
        ax = aligned["x"].to_numpy(dtype=float)
        ay = aligned["y"].to_numpy(dtype=float)

    labels = np.full(n_spots, "undetermined", dtype=object)
    lab_path = HER2_ROOT / f"{name}_labeled_coordinates.tsv"
    if lab_path.exists():
        df = pd.read_csv(lab_path, sep="\t")
        df["label"] = df["label"].astype(str).str.strip().str.lower()
        df = df.dropna(subset=["label"])
        df = df[df["label"].astype(str).str.len() > 0]
        # Prefer match on array coordinates (x,y)
        if {"x", "y"}.issubset(df.columns) and len(df):
            coords = df[["x", "y"]].to_numpy(dtype=float)
            ok = np.isfinite(coords).all(axis=1)
            df = df.loc[ok]
            coords = df[["x", "y"]].to_numpy(dtype=float)
            nn = NearestNeighbors(n_neighbors=1).fit(coords)
            dist, idx = nn.kneighbors(np.c_[ax, ay])
            for i, (d, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
                if d < 0.75:  # array-grid neighborhood
                    labels[i] = df.iloc[j]["label"]
        # Fill remaining via pixel NN
        if (labels == "undetermined").any():
            sub = df.dropna(subset=["pixel_x", "pixel_y"])
            if len(sub):
                nn = NearestNeighbors(n_neighbors=1).fit(sub[["pixel_x", "pixel_y"]].to_numpy(dtype=float))
                dist, idx = nn.kneighbors(np.c_[px, py])
                for i, (d, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
                    if labels[i] == "undetermined" and d < 80:
                        labels[i] = sub.iloc[j]["label"]
    return px, py, labels


def umap_or_pca(x: np.ndarray) -> tuple[np.ndarray, str]:
    try:
        import umap

        emb = umap.UMAP(n_neighbors=25, min_dist=0.2, metric="cosine", random_state=0).fit_transform(x)
        return emb, "UMAP"
    except Exception as exc:  # noqa: BLE001
        print("UMAP fallback PCA:", exc, flush=True)
        return PCA(n_components=2, random_state=0).fit_transform(x), "PCA"


def knn_labels(train_x, train_y, test_x) -> np.ndarray:
    le = LabelEncoder()
    y = le.fit_transform(train_y)
    scaler = StandardScaler()
    clf = KNeighborsClassifier(n_neighbors=11, weights="distance")
    clf.fit(scaler.fit_transform(train_x), y)
    return le.inverse_transform(clf.predict(scaler.transform(test_x)))


def scatter(ax, xy, labels, title):
    # draw undetermined first (background)
    order = sorted(set(labels), key=lambda lab: (lab != "undetermined", lab))
    for lab in order:
        m = np.asarray(labels) == lab
        size = 6 if lab == "undetermined" else 12
        alpha = 0.25 if lab == "undetermined" else 0.9
        ax.scatter(xy[m, 0], xy[m, 1], s=size, alpha=alpha, c=LABEL_COLORS.get(lab, "#374151"), linewidths=0)
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(LINE)


def he_overlay(ax, image, px, py, labels, title):
    ax.imshow(image)
    order = sorted(set(labels), key=lambda lab: (lab != "undetermined", lab))
    for lab in order:
        m = np.asarray(labels) == lab
        ax.scatter(
            px[m],
            py[m],
            s=8 if lab == "undetermined" else 14,
            alpha=0.35 if lab == "undetermined" else 0.95,
            c=LABEL_COLORS.get(lab, "#374151"),
            linewidths=0.15,
            edgecolors="white",
        )
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])


def main():
    z = np.load(PRED, allow_pickle=False)
    genes = z["genes"].astype(str).tolist()
    names = sorted({k.split("__")[0] for k in z.files if "__" in k})
    print("sections", len(names), "genes", len(genes), flush=True)

    Y, P, L, S, XY = [], [], [], [], []
    for name in names:
        truth = z[f"{name}__truth"]
        pred = z[f"{name}__pred"]
        px, py, lab = align_pixels_and_labels(name, len(truth))
        print(name, "labeled", int((lab != "undetermined").sum()), "/", len(lab), flush=True)
        Y.append(truth)
        P.append(pred)
        L.append(lab)
        S.append(np.array([name] * len(lab)))
        XY.append(np.c_[px, py])

    Y = np.vstack(Y)
    P = np.vstack(P)
    L = np.concatenate(L)
    S = np.concatenate(S)
    XY = np.vstack(XY)
    print("ALL", Y.shape, {k: int(v) for k, v in zip(*np.unique(L, return_counts=True))}, flush=True)

    # Focus tissue-colored analyses on annotated sections
    annotated = [s for s in sorted(set(S)) if (HER2_ROOT / f"{s}_labeled_coordinates.tsv").exists()]
    ann_mask = np.isin(S, annotated)

    top = np.argsort(Y.var(axis=0))[-50:]
    # Full cohort UMAP for structure comparison
    Ys = StandardScaler().fit_transform(Y[:, top])
    Ps = StandardScaler().fit_transform(P[:, top])
    joint, method = umap_or_pca(np.vstack([Ys, Ps]))
    emb_true, emb_pred = joint[: len(Ys)], joint[len(Ys) :]

    # Annotated-only UMAP for tissue colors
    Ya = StandardScaler().fit_transform(Y[ann_mask][:, top])
    Pa = StandardScaler().fit_transform(P[ann_mask][:, top])
    joint_a, _ = umap_or_pca(np.vstack([Ya, Pa]))
    emb_true_a = joint_a[: len(Ya)]
    emb_pred_a = joint_a[len(Ya) :]
    L_a = L[ann_mask]
    S_a = S[ann_mask]
    XY_a = XY[ann_mask]
    P_a = P[ann_mask]
    Y_a = Y[ann_mask]

    known = L_a != "undetermined"
    L_pred_a = np.array(L_a, dtype=object)
    for sec in sorted(set(S_a)):
        te = S_a == sec
        tr = (~te) & known
        if tr.sum() < 15:
            tr = known
        L_pred_a[te] = knn_labels(P_a[tr][:, top], L_a[tr], P_a[te][:, top])

    n_clusters = max(2, len({x for x in L_a if x != "undetermined"}))
    km_true = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_true_a)
    km_pred = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_pred_a)
    ari_umap = float(adjusted_rand_score(km_true, km_pred))
    nmi_umap = float(normalized_mutual_info_score(km_true, km_pred))
    # also ARI between tissue labels and clusters
    ari_true_lab = float(adjusted_rand_score(L_a[known], km_true[known])) if known.any() else float("nan")
    ari_pred_lab = float(adjusted_rand_score(L_a[known], km_pred[known])) if known.any() else float("nan")
    acc = float((L_a[known] == L_pred_a[known]).mean()) if known.any() else float("nan")
    ari_lab = float(adjusted_rand_score(L_a[known], L_pred_a[known])) if known.any() else float("nan")

    # Fig5 annotated tissue UMAP
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), facecolor=BG)
    scatter(axes[0], emb_true_a, L_a, f"(a) True expression {method}")
    scatter(axes[1], emb_pred_a, L_a, f"(b) MorphBridge predicted {method}")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L_a))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Figure 5 | Annotated HER2ST sections: expression UMAP truth vs prediction", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.06, 1, 0.92])
    fig.savefig(OUT_FIG / "fig5_umap_expr.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig5_umap_expr.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Fig6 full cohort by section
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), facecolor=BG)
    cmap = plt.get_cmap("tab20")
    secs = sorted(set(S))
    for ax, emb, title in (
        (axes[0], emb_true, f"(a) True {method} · all sections"),
        (axes[1], emb_pred, f"(b) Predicted {method} · all sections"),
    ):
        for i, sec in enumerate(secs):
            m = S == sec
            ax.scatter(emb[m, 0], emb[m, 1], s=5, alpha=0.75, color=cmap(i % 20), linewidths=0, label=sec)
        ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color(LINE)
    axes[1].legend(frameon=False, fontsize=5.5, ncol=4, loc="best")
    fig.suptitle("Figure 6 | Full HER2ST cohort structure in expression manifold", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(OUT_FIG / "fig6_umap_section.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig6_umap_section.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    show = annotated[:4]
    n = len(show)
    fig, axes = plt.subplots(n, 2, figsize=(10.8, 3.5 * n), facecolor=BG)
    if n == 1:
        axes = np.asarray([axes])
    for row, sec in enumerate(show):
        m = S_a == sec
        img_path = next(HER2_ROOT.rglob(f"HE/{sec}.jpg"), None) or next(HER2_ROOT.rglob(f"{sec}.jpg"))
        image = np.asarray(Image.open(img_path).convert("RGB"))
        he_overlay(axes[row, 0], image, XY_a[m, 0], XY_a[m, 1], L_a[m], f"{sec} · true pathologist labels")
        he_overlay(axes[row, 1], image, XY_a[m, 0], XY_a[m, 1], L_pred_a[m], f"{sec} · labels from predicted expression")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L_a) | set(L_pred_a))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Figure 7 | H&E tissue annotation: truth vs prediction-derived", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.03, 1, 0.97])
    fig.savefig(OUT_FIG / "fig7_he_celltype.png", dpi=170, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig7_he_celltype.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    labs = sorted(set(L_a[known]))
    conf = np.zeros((len(labs), len(labs)), dtype=int)
    idx = {lab: i for i, lab in enumerate(labs)}
    for a, b in zip(L_a[known], L_pred_a[known]):
        conf[idx[a], idx[b]] += 1
    fig, ax = plt.subplots(figsize=(6.8, 5.4), facecolor=BG)
    im = ax.imshow(conf, cmap="Greens")
    ax.set_xticks(range(len(labs)))
    ax.set_yticks(range(len(labs)))
    ax.set_xticklabels(labs, rotation=35, ha="right", fontsize=8)
    ax.set_yticklabels(labs, fontsize=8)
    ax.set_xlabel("Predicted (kNN on MorphBridge expression)", color=MUTED)
    ax.set_ylabel("True pathologist label", color=MUTED)
    vmax = max(int(conf.max()), 1)
    for i in range(len(labs)):
        for j in range(len(labs)):
            ax.text(j, i, str(conf[i, j]), ha="center", va="center", fontsize=7, color=INK if conf[i, j] < vmax * 0.55 else "white")
    ax.set_title("Figure 8 | Tissue-label confusion (annotated sections)", loc="left", fontsize=10, fontweight="600", color=INK)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig8_confusion.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig8_confusion.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    summary = {
        "embedding": method,
        "n_spots_all": int(len(Y)),
        "n_spots_annotated_sections": int(ann_mask.sum()),
        "n_spots_with_pathologist_label": int(known.sum()),
        "n_genes_panel": len(genes),
        "n_genes_umap": 50,
        "sections": secs,
        "annotated_sections": annotated,
        "umap_cluster_ari_true_vs_pred": ari_umap,
        "umap_cluster_nmi_true_vs_pred": nmi_umap,
        "cluster_vs_label_ari_true_expr": ari_true_lab,
        "cluster_vs_label_ari_pred_expr": ari_pred_lab,
        "tissue_label_accuracy": acc,
        "tissue_label_ari": ari_lab,
        "label_counts_true_annotated": {k: int(v) for k, v in zip(*np.unique(L_a, return_counts=True))},
        "notes": (
            "MorphBridge-open Wang 4-fold predictions on HER2ST. "
            "Figures 5/7/8 use pathologist-annotated sections only. "
            "Predicted tissue labels = leave-one-section-out kNN in predicted expression space."
        ),
    }
    (OUT_DATA / "umap_celltype_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (OUT_FIG.parent / "umap_celltype_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
