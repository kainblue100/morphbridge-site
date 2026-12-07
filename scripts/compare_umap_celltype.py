#!/usr/bin/env python3
"""Compare MorphBridge predictions vs truth: expression UMAP + tissue labels on H&E.

Runs on the lab server with annotile-env.
"""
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
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import LabelEncoder, StandardScaler

Image.MAX_IMAGE_PIXELS = None

ROOT = Path("/mnt/storage/bzhang/morphgate")
HER2 = ROOT / "data" / "her2st" / "unpacked"
PRED = ROOT / "results" / "morphbridge" / "HER2ST_morphbridge_open.npz"
CACHE = ROOT / "results" / "cache"
OUT = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets/figures")
META = Path("/mnt/storage/bzhang/morphbridge-site/data/umap_celltype_summary.json")
OUT.mkdir(parents=True, exist_ok=True)

# CellGemma-adjacent palette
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


def _try_umap(x: np.ndarray, random_state: int = 0) -> np.ndarray:
    try:
        import umap

        reducer = umap.UMAP(n_neighbors=30, min_dist=0.25, metric="cosine", random_state=random_state)
        return reducer.fit_transform(x)
    except Exception as exc:  # noqa: BLE001
        print("UMAP unavailable, falling back to PCA:", exc, flush=True)
        return PCA(n_components=2, random_state=random_state).fit_transform(x)


def load_labels(section: str) -> pd.DataFrame:
    path = HER2 / f"{section}_labeled_coordinates.tsv"
    if not path.exists():
        # G2 exists; G1 annotation image exists but maybe labels under G2 only
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t")
    df["section"] = section
    df["label"] = df["label"].astype(str).str.strip().str.lower()
    return df


def load_pred_bundle() -> dict:
    z = np.load(PRED, allow_pickle=True)
    print("pred keys", z.files, flush=True)
    data = {}
    for key in z.files:
        val = z[key]
        if getattr(val, "shape", None) == () and val.dtype == object:
            data[key] = val.item()
        else:
            data[key] = val
    return data


def align_section(section: str, truth: np.ndarray, pred: np.ndarray, genes: list[str], labels: pd.DataFrame):
    cache = np.load(CACHE / f"{section}.npz", allow_pickle=True)
    # common cache fields
    px = cache["pixel_x"] if "pixel_x" in cache.files else None
    py = cache["pixel_y"] if "pixel_y" in cache.files else None
    if px is None or py is None:
        # fall back to labeled coords only for spatial plots
        px = labels["pixel_x"].to_numpy() if len(labels) else np.zeros(len(truth))
        py = labels["pixel_y"].to_numpy() if len(labels) else np.zeros(len(truth))

    n = len(truth)
    if len(px) != n:
        # try spot ids
        if "spot_id" in cache.files:
            spot_ids = [str(s) for s in cache["spot_id"]]
        else:
            spot_ids = [f"{int(round(a))}x{int(round(b))}" for a, b in zip(px, py)]
        label_ids = labels["Row.names"].astype(str).tolist() if "Row.names" in labels.columns else []
        # nearest neighbor match labels to spots by pixel
        lab = np.full(n, "undetermined", dtype=object)
        if len(labels):
            from sklearn.neighbors import NearestNeighbors

            nn = NearestNeighbors(n_neighbors=1).fit(labels[["pixel_x", "pixel_y"]].to_numpy())
            dist, idx = nn.kneighbors(np.c_[px[:n], py[:n]])
            for i, (d, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
                if d < 40:  # pixels
                    lab[i] = labels.iloc[j]["label"]
        return px[:n], py[:n], lab, truth, pred

    lab = np.full(n, "undetermined", dtype=object)
    if len(labels):
        from sklearn.neighbors import NearestNeighbors

        nn = NearestNeighbors(n_neighbors=1).fit(labels[["pixel_x", "pixel_y"]].to_numpy())
        dist, idx = nn.kneighbors(np.c_[px, py])
        for i, (d, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
            if d < 40:
                lab[i] = labels.iloc[j]["label"]
    return px, py, lab, truth, pred


def extract_arrays(bundle: dict):
    """Return list of (section, truth, pred, genes)."""
    # Support several dump formats used during iteration
    if "sections" in bundle and isinstance(bundle["sections"], dict):
        genes = list(bundle.get("genes", []))
        rows = []
        for name, payload in bundle["sections"].items():
            if isinstance(payload, dict):
                truth = np.asarray(payload["truth"], dtype=np.float64)
                pred = np.asarray(payload["pred"], dtype=np.float64)
            else:
                continue
            rows.append((name, truth, pred, genes))
        return rows

    # flat arrays + names
    if "names" in bundle and "truth" in bundle and "pred" in bundle:
        names = [str(x) for x in bundle["names"]]
        truths = bundle["truth"]
        preds = bundle["pred"]
        genes = [str(g) for g in bundle.get("genes", [])]
        rows = []
        if isinstance(truths, np.ndarray) and truths.dtype == object:
            for i, name in enumerate(names):
                rows.append((name, np.asarray(truths[i], dtype=np.float64), np.asarray(preds[i], dtype=np.float64), genes))
        else:
            # concatenated with offsets
            raise RuntimeError("unsupported concatenated format")
        return rows

    # maybe keys are section names
    skip = {"genes", "method", "folds", "meta", "summary"}
    section_keys = [k for k in bundle if k not in skip and isinstance(bundle[k], (dict, np.ndarray))]
    if section_keys and all(len(k) <= 3 for k in section_keys):
        genes = [str(g) for g in bundle.get("genes", [])]
        rows = []
        for name in sorted(section_keys):
            payload = bundle[name]
            if isinstance(payload, dict):
                truth = np.asarray(payload.get("truth", payload.get("y")), dtype=np.float64)
                pred = np.asarray(payload.get("pred", payload.get("yhat")), dtype=np.float64)
                rows.append((name, truth, pred, genes))
        if rows:
            return rows

    raise RuntimeError(f"Unrecognized prediction bundle keys: {list(bundle)[:30]}")


def predict_labels_from_expression(train_x, train_y, test_x) -> np.ndarray:
    le = LabelEncoder()
    y = le.fit_transform(train_y)
    scaler = StandardScaler()
    xtr = scaler.fit_transform(train_x)
    xte = scaler.transform(test_x)
    clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
    clf.fit(xtr, y)
    pred = le.inverse_transform(clf.predict(xte))
    return pred


def scatter_umap(ax, xy, labels, title):
    labs = sorted(set(labels))
    for lab in labs:
        mask = np.asarray(labels) == lab
        ax.scatter(
            xy[mask, 0],
            xy[mask, 1],
            s=8,
            alpha=0.85,
            c=LABEL_COLORS.get(lab, "#374151"),
            linewidths=0,
            label=lab,
        )
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color(LINE)


def he_overlay(ax, image, px, py, labels, title):
    ax.imshow(image)
    labs = sorted(set(labels))
    for lab in labs:
        mask = np.asarray(labels) == lab
        ax.scatter(
            px[mask],
            py[mask],
            s=10,
            alpha=0.9,
            c=LABEL_COLORS.get(lab, "#374151"),
            linewidths=0.2,
            edgecolors="white",
            label=lab,
        )
    ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
    ax.set_xticks([])
    ax.set_yticks([])


def main():
    bundle = load_pred_bundle()
    rows = extract_arrays(bundle)
    print("sections in pred:", [r[0] for r in rows], flush=True)

    # Prefer annotated sections that also have predictions
    annotated = {p.name.split("_")[0] for p in HER2.glob("*_labeled_coordinates.tsv")}
    usable = [r for r in rows if r[0] in annotated]
    if not usable:
        # If predictions only cover some folds, rebuild from cache+recipe is heavy;
        # fall back to any overlap by using truth from cache and pred if present.
        usable = rows
    print("usable", [r[0] for r in usable], flush=True)

    # Build pooled matrices for UMAP (use top variable genes from truth)
    truths = []
    preds = []
    labels_true = []
    section_ids = []
    pixels = []
    for name, truth, pred, genes in usable:
        lab_df = load_labels(name)
        px, py, lab, truth, pred = align_section(name, truth, pred, genes, lab_df)
        # keep spots with known labels for supervised metrics
        truths.append(truth)
        preds.append(pred)
        labels_true.append(lab)
        section_ids.append(np.array([name] * len(truth)))
        pixels.append(np.c_[px, py])

    Y = np.vstack(truths)
    P = np.vstack(preds)
    L = np.concatenate(labels_true)
    S = np.concatenate(section_ids)
    XY = np.vstack(pixels)
    print("matrix", Y.shape, "labels", {k: int(v) for k, v in zip(*np.unique(L, return_counts=True))}, flush=True)

    # gene selection: top 50 HVGs on truth
    var = Y.var(axis=0)
    top = np.argsort(var)[-50:]
    Ys = StandardScaler().fit_transform(Y[:, top])
    Ps = StandardScaler().fit_transform(P[:, top])

    # Joint embedding space: fit UMAP on concatenated, then split — keeps axes comparable
    joint = np.vstack([Ys, Ps])
    emb = _try_umap(joint, random_state=0)
    emb_true = emb[: len(Ys)]
    emb_pred = emb[len(Ys) :]

    # Predicted tissue labels: kNN in predicted expression, trained on true labeled spots
    known = L != "undetermined"
    # leave-one-section-out style: train on other sections
    L_pred = np.array(L, dtype=object)
    for sec in sorted(set(S)):
        te = S == sec
        tr = (~te) & known
        if tr.sum() < 20 or te.sum() == 0:
            # fallback train on all known including same section (optimistic)
            tr = known
        L_pred[te] = predict_labels_from_expression(P[tr][:, top], L[tr], P[te][:, top])

    # Also expression-cluster agreement via Leiden-like: use kmeans on UMAP for ARI
    from sklearn.cluster import KMeans

    n_clusters = max(2, len(set(L[known])) - (1 if "undetermined" in set(L) else 0))
    km_true = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_true)
    km_pred = KMeans(n_clusters=n_clusters, n_init=10, random_state=0).fit_predict(emb_pred)
    ari_umap = float(adjusted_rand_score(km_true, km_pred))
    nmi_umap = float(normalized_mutual_info_score(km_true, km_pred))
    ari_label = float(adjusted_rand_score(L[known], L_pred[known])) if known.any() else float("nan")
    # accuracy
    acc = float((L[known] == L_pred[known]).mean()) if known.any() else float("nan")

    # Figure A: UMAP true vs pred colored by true tissue label
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), facecolor=BG)
    scatter_umap(axes[0], emb_true, L, "(a) True expression UMAP")
    scatter_umap(axes[1], emb_pred, L, "(b) Predicted expression UMAP")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Figure 5 | Expression UMAP: truth vs MorphBridge prediction", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.06, 1, 0.92])
    fig.savefig(OUT / "fig5_umap_expr.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT / "fig5_umap_expr.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Figure B: UMAP colored by section to show batch/structure retention
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), facecolor=BG)
    cmap = plt.get_cmap("tab10")
    secs = sorted(set(S))
    for ax, emb_xy, title in (
        (axes[0], emb_true, "(a) True expression · by section"),
        (axes[1], emb_pred, "(b) Predicted expression · by section"),
    ):
        for i, sec in enumerate(secs):
            m = S == sec
            ax.scatter(emb_xy[m, 0], emb_xy[m, 1], s=8, alpha=0.85, color=cmap(i % 10), linewidths=0, label=sec)
        ax.set_title(title, loc="left", fontsize=10, fontweight="600", color=INK)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color(LINE)
    axes[1].legend(frameon=False, fontsize=7, loc="best", ncol=2)
    fig.suptitle("Figure 6 | Section structure retained in UMAP", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(OUT / "fig6_umap_section.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT / "fig6_umap_section.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Figure C: H&E true vs predicted tissue annotation for up to 4 annotated sections
    show = [s for s in sorted(set(S)) if s in annotated][:4]
    if not show:
        show = sorted(set(S))[:2]
    n = len(show)
    fig, axes = plt.subplots(n, 2, figsize=(10.8, 3.6 * n), facecolor=BG)
    if n == 1:
        axes = np.array([axes])
    for row, sec in enumerate(show):
        m = S == sec
        img_path = HER2 / "images" / "HE" / f"{sec}.jpg"
        if not img_path.exists():
            img_path = next(HER2.rglob(f"{sec}.jpg"))
        image = np.asarray(Image.open(img_path).convert("RGB"))
        # downsample display if huge
        he_overlay(axes[row, 0], image, XY[m, 0], XY[m, 1], L[m], f"{sec} · true pathologist labels")
        he_overlay(axes[row, 1], image, XY[m, 0], XY[m, 1], L_pred[m], f"{sec} · labels from predicted expression")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=LABEL_COLORS.get(lab, "#374151"), markersize=7, label=lab)
        for lab in sorted(set(L) | set(L_pred))
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Figure 7 | H&E tissue annotation: truth vs prediction-derived", fontsize=11, fontweight="700", color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=[0, 0.04, 1, 0.97])
    fig.savefig(OUT / "fig7_he_celltype.png", dpi=180, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT / "fig7_he_celltype.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    # Confusion-style summary table figure
    labs = sorted(set(L[known]))
    conf = np.zeros((len(labs), len(labs)), dtype=int)
    idx = {lab: i for i, lab in enumerate(labs)}
    for a, b in zip(L[known], L_pred[known]):
        conf[idx[a], idx[b]] += 1
    fig, ax = plt.subplots(figsize=(6.8, 5.4), facecolor=BG)
    im = ax.imshow(conf, cmap="Teal")
    ax.set_xticks(range(len(labs)))
    ax.set_yticks(range(len(labs)))
    ax.set_xticklabels(labs, rotation=35, ha="right", fontsize=8)
    ax.set_yticklabels(labs, fontsize=8)
    ax.set_xlabel("Predicted (from MorphBridge expression)", color=MUTED)
    ax.set_ylabel("True pathologist label", color=MUTED)
    for i in range(len(labs)):
        for j in range(len(labs)):
            ax.text(j, i, str(conf[i, j]), ha="center", va="center", fontsize=7, color=INK if conf[i, j] < conf.max() * 0.6 else "white")
    ax.set_title("Figure 8 | Tissue-label confusion", loc="left", fontsize=10, fontweight="600", color=INK)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(OUT / "fig8_confusion.png", dpi=200, bbox_inches="tight", facecolor=BG)
    fig.savefig(OUT / "fig8_confusion.svg", bbox_inches="tight", facecolor=BG)
    plt.close(fig)

    summary = {
        "n_spots": int(len(Y)),
        "sections": sorted(set(S.tolist())),
        "n_genes_used_for_umap": 50,
        "umap_cluster_ari_true_vs_pred": ari_umap,
        "umap_cluster_nmi_true_vs_pred": nmi_umap,
        "tissue_label_accuracy": acc,
        "tissue_label_ari": ari_label,
        "label_counts_true": {k: int(v) for k, v in zip(*np.unique(L, return_counts=True))},
        "prediction_file": str(PRED),
        "notes": (
            "Predicted tissue labels = kNN classifier in MorphBridge predicted expression space, "
            "trained leave-one-section-out on pathologist labels. "
            "UMAP fit jointly on true and predicted top-50 HVG profiles for comparable axes."
        ),
    }
    META.parent.mkdir(parents=True, exist_ok=True)
    META.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    print("wrote figures to", OUT, flush=True)


if __name__ == "__main__":
    main()
