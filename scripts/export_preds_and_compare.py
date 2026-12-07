#!/usr/bin/env python3
"""Export MorphBridge open-track per-spot predictions and compare UMAP + tissue labels."""
from __future__ import annotations

import json
import sys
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

sys.path.insert(0, "/mnt/storage/bzhang/morphgate/src")
# MorphBridge package (synced or under morphgate sibling)
for p in (
    "/mnt/storage/bzhang/morphbridge/src",
    "/mnt/storage/bzhang/he-st-bench/repos/morphbridge/src",
):
    if Path(p).exists():
        sys.path.insert(0, p)

from morphgate.compare import _folds, _her2_coords  # noqa: E402
from morphgate.lift import (  # noqa: E402
    _center_blocks,
    _design,
    _predict_recipe,
    _recipes,
    _split_rows,
    _stack_embed,
    _take,
)

ROOT = Path("/mnt/storage/bzhang/morphgate")
HER2_ROOT = ROOT / "data" / "her2st" / "unpacked"
CACHE = ROOT / "results" / "cache"
EMBED = ROOT / "results" / "embed"
GENES_NPZ = ROOT / "results" / "comparison" / "HER2ST_morphgate_open.npz"
SITE = Path("/mnt/storage/bzhang/morphbridge-site")
OUT_FIG = SITE / "docs" / "assets" / "figures"
OUT_DATA = SITE / "data"
OUT_FIG.mkdir(parents=True, exist_ok=True)
OUT_DATA.mkdir(parents=True, exist_ok=True)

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
    "undetermined": "#6b7280",
    "breast glands": "#7c3aed",
}


def _selection_table(name: str) -> pd.DataFrame:
    found = list(HER2_ROOT.rglob(f"{name}_selection.tsv")) + list(HER2_ROOT.rglob(f"{name}_selection.tsv.gz"))
    if not found:
        raise FileNotFoundError(name + " selection")
    sel = pd.read_csv(found[0], sep="\t")
    if "selected" in sel.columns:
        sel = sel[sel["selected"].astype(int) == 1].copy()
    sel["spot_id"] = [f"{int(round(x))}x{int(round(y))}" for x, y in zip(sel["x"], sel["y"])]
    return sel.drop_duplicates("spot_id")


def load_sections() -> tuple[dict, list[str]]:
    genes = np.load(GENES_NPZ, allow_pickle=False)["genes"].astype(str).tolist()
    sections: dict = {}
    for path in sorted(CACHE.glob("*.npz")):
        name = path.stem
        stored = np.load(path, allow_pickle=False)
        embedding = np.load(EMBED / f"{name}.npy")
        n = len(embedding)
        sel = _selection_table(name)
        if len(sel) == n:
            px = sel["pixel_x"].to_numpy(dtype=float)
            py = sel["pixel_y"].to_numpy(dtype=float)
            xy = np.column_stack([sel["x"].to_numpy(dtype=float), sel["y"].to_numpy(dtype=float)])
        else:
            x, y = _her2_coords(HER2_ROOT, name)
            if len(x) != n:
                raise RuntimeError(f"{name}: embed={n} sel={len(sel)} coords={len(x)}")
            nn = NearestNeighbors(n_neighbors=1).fit(np.c_[sel["x"], sel["y"]])
            _, idx = nn.kneighbors(np.c_[x, y])
            px = sel.iloc[idx[:, 0]]["pixel_x"].to_numpy(dtype=float)
            py = sel.iloc[idx[:, 0]]["pixel_y"].to_numpy(dtype=float)
            xy = np.column_stack([x, y])
        section = {
            "patient": name[0],
            "expression": stored["expression"],
            "genes": stored["genes"].astype(str).tolist(),
            "embed": embedding,
            "xy": xy,
            "pixel_x": px,
            "pixel_y": py,
        }
        if "features" in stored.files:
            section["features"] = stored["features"]
        sections[name] = section
        print("LOAD", name, n, flush=True)
    return sections, genes


def predict_open(sections: dict, genes: list[str]) -> dict[str, dict]:
    """Wang 4-fold MorphBridge-open; return per-section truth/pred."""
    folds = _folds(sections)
    out: dict[str, dict] = {}
    for fold_index, test_names in enumerate(folds):
        val_names = folds[(fold_index + 1) % len(folds)]
        train_names = [
            name
            for index, names in enumerate(folds)
            if index not in {fold_index, (fold_index + 1) % len(folds)}
            for name in names
        ]
        print("OPEN FOLD", fold_index, "test", test_names, flush=True)
        train_blocks = _center_blocks(sections, train_names)
        val_blocks = _center_blocks(sections, val_names)
        test_blocks = _center_blocks(sections, test_names)
        train_e = _stack_embed(train_blocks)
        val_e = _stack_embed(val_blocks)
        test_e = _stack_embed(test_blocks)
        pca = PCA(n_components=64, random_state=42).fit(train_e)
        train_design = _design(sections, train_names, pca)
        val_design = _design(sections, val_names, pca)
        test_design = _design(sections, test_names, pca)
        train_y = np.vstack([_take(sections[name], genes) for name in train_names])

        best_recipe = ("ridge", 10.0)
        best_score = -np.inf
        for recipe in _recipes():
            raw = _predict_recipe(recipe, train_e, train_y, val_e, train_design, val_design)
            # mean PCC on val
            scores = []
            cursor = 0
            for name in val_names:
                n = len(sections[name]["embed"])
                truth = _take(sections[name], genes)
                pred = raw[cursor : cursor + n]
                cursor += n
                a = truth - truth.mean(0)
                b = pred - pred.mean(0)
                num = (a * b).sum(0)
                den = np.sqrt((a * a).sum(0) * (b * b).sum(0)) + 1e-8
                scores.append(float(np.nanmean(num / den)))
            score = float(np.mean(scores))
            if score > best_score:
                best_score = score
                best_recipe = recipe
        print("  CHOSE", best_recipe, "val", round(best_score, 4), flush=True)
        test_pred = _predict_recipe(best_recipe, train_e, train_y, test_e, train_design, test_design)
        cursor = 0
        for name in test_names:
            n = len(sections[name]["embed"])
            truth = _take(sections[name], genes)
            pred = test_pred[cursor : cursor + n]
            cursor += n
            out[name] = {
                "truth": truth.astype(np.float32),
                "pred": pred.astype(np.float32),
                "pixel_x": sections[name]["pixel_x"].astype(np.float32),
                "pixel_y": sections[name]["pixel_y"].astype(np.float32),
                "fold": fold_index,
                "recipe": list(best_recipe),
            }
    return out


def load_pathologist_labels(section: str, px: np.ndarray, py: np.ndarray) -> np.ndarray:
    path = HER2_ROOT / f"{section}_labeled_coordinates.tsv"
    labels = np.full(len(px), "undetermined", dtype=object)
    if not path.exists():
        return labels
    df = pd.read_csv(path, sep="\t")
    df["label"] = df["label"].astype(str).str.strip().str.lower()
    nn = NearestNeighbors(n_neighbors=1).fit(df[["pixel_x", "pixel_y"]].to_numpy())
    dist, idx = nn.kneighbors(np.c_[px, py])
    for i, (d, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
        if d < 50:
            labels[i] = df.iloc[j]["label"]
    return labels


def umap_or_pca(x: np.ndarray) -> tuple[np.ndarray, str]:
    try:
        import umap

        emb = umap.UMAP(n_neighbors=30, min_dist=0.25, metric="cosine", random_state=0).fit_transform(x)
        return emb, "UMAP"
    except Exception as exc:  # noqa: BLE001
        print("UMAP fallback PCA:", exc, flush=True)
        return PCA(n_components=2, random_state=0).fit_transform(x), "PCA"


def knn_labels(train_x, train_y, test_x) -> np.ndarray:
    le = LabelEncoder()
    y = le.fit_transform(train_y)
    scaler = StandardScaler()
    clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
    clf.fit(scaler.fit_transform(train_x), y)
    return le.inverse_transform(clf.predict(scaler.transform(test_x)))


def scatter(ax, xy, labels, title):
    for lab in sorted(set(labels)):
        m = np.asarray(labels) == lab
        ax.scatter(xy[m, 0], xy[m, 1], s=8, alpha=0.85, c=LABEL_COLORS.get(lab, "#374151"), linewidths=0)
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(LINE)


def he_overlay(ax, image, px, py, labels, title):
    ax.imshow(image)
    for lab in sorted(set(labels)):
        m = np.asarray(labels) == lab
        ax.scatter(
            px[m],
            py[m],
            s=9,
            alpha=0.9,
            c=LABEL_COLORS.get(lab, "#374151"),
            linewidths=0.15,
            edgecolors="white",
        )
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])


def main():
    sections, genes = load_sections()
    preds = predict_open(sections, genes)

    # persist predictions
    payload = {"genes": genes, "sections": {}}
    for name, block in preds.items():
        payload["sections"][name] = block
    np.savez_compressed(OUT_DATA / "HER2ST_morphbridge_open_spots.npz", genes=np.array(genes), **{f"{k}__truth": v["truth"] for k, v in preds.items()}, **{f"{k}__pred": v["pred"] for k, v in preds.items()}, **{f"{k}__pixel_x": v["pixel_x"] for k, v in preds.items()}, **{f"{k}__pixel_y": v["pixel_y"] for k, v in preds.items()})

    names = sorted(preds)
    Y, P, L, S, XY = [], [], [], [], []
    for name in names:
        b = preds[name]
        lab = load_pathologist_labels(name, b["pixel_x"], b["pixel_y"])
        Y.append(b["truth"])
        P.append(b["pred"])
        L.append(lab)
        S.append(np.array([name] * len(lab)))
        XY.append(np.c_[b["pixel_x"], b["pixel_y"]])
    Y = np.vstack(Y)
    P = np.vstack(P)
    L = np.concatenate(L)
    S = np.concatenate(S)
    XY = np.vstack(XY)
    print("spots", Y.shape, "label counts", {k: int(v) for k, v in zip(*np.unique(L, return_counts=True))}, flush=True)

    top = np.argsort(Y.var(axis=0))[-50:]
    Ys = StandardScaler().fit_transform(Y[:, top])
    Ps = StandardScaler().fit_transform(P[:, top])
    joint, method = umap_or_pca(np.vstack([Ys, Ps]))
    emb_true, emb_pred = joint[: len(Ys)], joint[len(Ys) :]

    known = L != "undetermined"
    L_pred = np.array(L, dtype=object)
    for sec in sorted(set(S)):
        te = S == sec
        tr = (~te) & known
        if tr.sum() < 20:
            tr = known
        L_pred[te] = knn_labels(P[tr][:, top], L[tr], P[te][:, top])

    n_clusters = max(2, len({x for x in L if x != "undetermined"}))
    km_true = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_true)
    km_pred = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_pred)
    ari_umap = float(adjusted_rand_score(km_true, km_pred))
    nmi_umap = float(normalized_mutual_info_score(km_true, km_pred))
    acc = float((L[known] == L_pred[known]).mean()) if known.any() else float("nan")
    ari_lab = float(adjusted_rand_score(L[known], L_pred[known])) if known.any() else float("nan")

    # Fig5 UMAP by tissue
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), facecolor=BG)
    scatter(axes[0], emb_true, L, f"(a) True expression {method}")
    scatter(axes[1], emb_pred, L, f"(b) MorphBridge predicted {method}")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Figure 5 | Expression manifold: truth vs MorphBridge prediction", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.06, 1, 0.92])
    fig.savefig(OUT_FIG / "fig5_umap_expr.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig5_umap_expr.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Fig6 by section
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), facecolor=BG)
    cmap = plt.get_cmap("tab10")
    secs = sorted(set(S))
    for ax, emb, title in ((axes[0], emb_true, f"(a) True {method} · by section"), (axes[1], emb_pred, f"(b) Predicted {method} · by section")):
        for i, sec in enumerate(secs):
            m = S == sec
            ax.scatter(emb[m, 0], emb[m, 1], s=7, alpha=0.85, color=cmap(i % 10), linewidths=0, label=sec)
        ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color(LINE)
    axes[1].legend(frameon=False, fontsize=6, ncol=3, loc="best")
    fig.suptitle("Figure 6 | Section structure in expression manifold", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(OUT_FIG / "fig6_umap_section.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig6_umap_section.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Fig7 H&E overlays for annotated sections
    annotated = [s for s in secs if (HER2_ROOT / f"{s}_labeled_coordinates.tsv").exists()]
    show = annotated[:4] or secs[:2]
    n = len(show)
    fig, axes = plt.subplots(n, 2, figsize=(10.8, 3.5 * n), facecolor=BG)
    if n == 1:
        axes = np.asarray([axes])
    for row, sec in enumerate(show):
        m = S == sec
        img_path = next(HER2_ROOT.rglob(f"HE/{sec}.jpg"), None) or next(HER2_ROOT.rglob(f"{sec}.jpg"))
        image = np.asarray(Image.open(img_path).convert("RGB"))
        he_overlay(axes[row, 0], image, XY[m, 0], XY[m, 1], L[m], f"{sec} · true pathologist labels")
        he_overlay(axes[row, 1], image, XY[m, 0], XY[m, 1], L_pred[m], f"{sec} · labels from predicted expression")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L) | set(L_pred))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Figure 7 | H&E tissue annotation: truth vs prediction-derived", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.03, 1, 0.97])
    fig.savefig(OUT_FIG / "fig7_he_celltype.png", dpi=170, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig7_he_celltype.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Fig8 confusion
    labs = sorted(set(L[known]))
    conf = np.zeros((len(labs), len(labs)), dtype=int)
    idx = {lab: i for i, lab in enumerate(labs)}
    for a, b in zip(L[known], L_pred[known]):
        conf[idx[a], idx[b]] += 1
    fig, ax = plt.subplots(figsize=(6.8, 5.4), facecolor=BG)
    im = ax.imshow(conf, cmap="Greens")
    ax.set_xticks(range(len(labs)))
    ax.set_yticks(range(len(labs)))
    ax.set_xticklabels(labs, rotation=35, ha="right", fontsize=8)
    ax.set_yticklabels(labs, fontsize=8)
    ax.set_xlabel("Predicted (kNN on MorphBridge expression)", color=MUTED)
    ax.set_ylabel("True pathologist label", color=MUTED)
    for i in range(len(labs)):
        for j in range(len(labs)):
            ax.text(j, i, str(conf[i, j]), ha="center", va="center", fontsize=7, color=INK if conf[i, j] < max(conf.max(), 1) * 0.55 else "white")
    ax.set_title("Figure 8 | Tissue-label confusion", loc="left", fontsize=10, fontweight="600", color=INK)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig8_confusion.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT_FIG / "fig8_confusion.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    summary = {
        "embedding": method,
        "n_spots": int(len(Y)),
        "n_genes_panel": len(genes),
        "n_genes_umap": 50,
        "sections": secs,
        "annotated_sections": annotated,
        "umap_cluster_ari_true_vs_pred": ari_umap,
        "umap_cluster_nmi_true_vs_pred": nmi_umap,
        "tissue_label_accuracy": acc,
        "tissue_label_ari": ari_lab,
        "label_counts_true": {k: int(v) for k, v in zip(*np.unique(L, return_counts=True))},
        "notes": (
            "MorphBridge-open Wang 4-fold predictions. "
            "Tissue labels predicted by leave-one-section-out kNN in predicted expression space "
            "using HER2ST pathologist labels as supervision."
        ),
    }
    (OUT_DATA / "umap_celltype_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
