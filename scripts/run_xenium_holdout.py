#!/usr/bin/env python3
"""Xenium holdout v2: neighbor-augmented UNI, CT-first then residual."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, confusion_matrix
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_multi")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/xenium_holdout")
SITE = Path("/mnt/storage/bzhang/morphbridge-site")
HOLDOUT = ("Xenium_LUAD_No17", "Xenium_TSU-41")
SEED = 0
K = 8
CT_EPOCHS = 25
RES_EPOCHS = 20
BATCH = 8192

MARKERS = {
    "Alveolar epi": ["SFTPC", "SFTPB", "SFTPD", "NAPSA", "NKX2-1"],
    "Club/ciliated": ["SCGB1A1", "SCGB3A1", "MUC5B", "FOXJ1"],
    "T cell": ["CD3E", "CD8A", "CD4", "CD40LG"],
    "B cell": ["CD19", "MZB1", "BANK1"],
    "Myeloid": ["CD68", "CD163", "MARCO", "ITGAM", "CD33"],
    "Mast": ["KIT"],
    "Fibroblast": ["COL1A1", "COL11A1", "PDGFRA", "ACTA2"],
    "Endothelial": ["PECAM1"],
    "NK": ["NCAM1", "PRF1"],
}


class CTNet(nn.Module):
    def __init__(self, d_in, n_types):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, 512), nn.GELU(), nn.Dropout(0.25),
            nn.Linear(512, 256), nn.GELU(), nn.Dropout(0.15),
            nn.Linear(256, n_types),
        )

    def forward(self, x):
        return self.net(x)


class ResidNet(nn.Module):
    def __init__(self, d_in, n_genes, n_types):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in + n_types, 512), nn.GELU(), nn.Dropout(0.2),
            nn.Linear(512, 256), nn.GELU(),
            nn.Linear(256, n_genes),
        )

    def forward(self, x, type_prob):
        return self.net(torch.cat([x, type_prob], dim=-1))


def load_sample(path: Path):
    return (
        np.load(path / "X.npy").astype(np.float32),
        np.load(path / "expr.npy").astype(np.float32),
        np.load(path / "coords.npy").astype(np.float32),
        (path / "genes.txt").read_text().splitlines(),
    )


def annotate(expr, genes):
    names = list(MARKERS)
    gi = {g: i for i, g in enumerate(genes)}
    ez = (expr - expr.mean(0)) / (expr.std(0) + 1e-8)
    scores = np.zeros((len(expr), len(names)), np.float32)
    for j, gs in enumerate(MARKERS.values()):
        ids = [gi[g] for g in gs if g in gi]
        if ids:
            scores[:, j] = ez[:, ids].mean(1)
    top = scores.argmax(1)
    labels = np.array(names)[top]
    # T vs NK: keep T if T score is close when NK wins
    t_j, nk_j = names.index("T cell"), names.index("NK")
    nk_win = top == nk_j
    labels[nk_win & (scores[:, t_j] > scores[:, nk_j] - 0.15)] = "T cell"
    return labels


def neighbor_feat(X, coords, k=8):
    kk = min(k + 1, len(X))
    idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
    return np.concatenate([X, X[idx].mean(1)], axis=1).astype(np.float32)


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0)) + 1e-12
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def spatial_score(expr, coords, k=8):
    kk = min(k + 1, len(expr))
    idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
    return pearson_cols(expr[idx].mean(1), expr)


def smooth(arr, coords, k=8):
    kk = min(k + 1, len(arr))
    idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
    return 0.5 * arr + 0.5 * arr[idx].mean(1)


def main():
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", device, flush=True)

    samples = sorted(p for p in ROOT.iterdir() if (p / "expr.npy").exists())
    hold = [p for p in samples if p.name in HOLDOUT] or samples[-2:]
    train_paths = [p for p in samples if p not in hold]
    genes = sorted(set.intersection(*[set((p / "genes.txt").read_text().splitlines()) for p in samples]))
    names = list(MARKERS)
    print("train", [p.name for p in train_paths], "hold", [p.name for p in hold], "genes", len(genes), flush=True)

    def pack(paths):
        Xs, Es, Cs, Ys = [], [], [], []
        for p in paths:
            X, expr, coords, g = load_sample(p)
            expr = expr[:, [g.index(x) for x in genes]]
            Xn = neighbor_feat(X, coords, K)
            lab = annotate(expr, genes)
            Xs.append(Xn); Es.append(expr); Cs.append(coords); Ys.append(lab)
            print(p.name, len(X), {k: int((lab == k).sum()) for k in names}, flush=True)
        return np.concatenate(Xs), np.concatenate(Es), Cs, np.concatenate(Ys)

    Xtr, Etr, Ctr, Ytr = pack(train_paths)
    Xte, Ete, Cte, Yte = pack(hold)

    # prototypes from train measured expression
    proto = np.stack([Etr[Ytr == n].mean(0) if (Ytr == n).sum() >= 30 else Etr.mean(0) for n in names]).astype(np.float32)
    np.save(OUT / "prototype.npy", proto)

    # standardize features
    sc = StandardScaler().fit(Xtr)
    Xtr_z = sc.transform(Xtr).astype(np.float32)
    Xte_z = sc.transform(Xte).astype(np.float32)
    ytr = np.array([names.index(y) for y in Ytr], np.int64)
    yte = np.array([names.index(y) for y in Yte], np.int64)
    counts = np.bincount(ytr, minlength=len(names)).astype(np.float32)
    w = (counts.sum() / np.maximum(counts, 1.0))
    w = (w / w.mean()).astype(np.float32)

    # Stage A: sklearn logistic baseline on train (fast sanity)
    lr = LogisticRegression(max_iter=200, class_weight="balanced", n_jobs=-1, random_state=SEED)
    # subsample for speed
    rs = np.random.RandomState(SEED)
    sub = rs.choice(len(Xtr_z), size=min(80000, len(Xtr_z)), replace=False)
    lr.fit(Xtr_z[sub], ytr[sub])
    lr_te = lr.predict(Xte_z)
    print("logreg test acc", float(accuracy_score(yte, lr_te)), "macroF1", float(f1_score(yte, lr_te, average="macro")), flush=True)

    # Stage B: neural CT
    ct = CTNet(Xtr_z.shape[1], len(names)).to(device)
    opt = torch.optim.AdamW(ct.parameters(), lr=1.5e-3, weight_decay=1e-4)
    wt = torch.from_numpy(w).to(device)
    n = len(Xtr_z)
    for ep in range(CT_EPOCHS):
        ct.train()
        perm = np.random.permutation(n)
        tot = 0.0; nb = 0
        for i in range(0, n, BATCH):
            b = perm[i:i+BATCH]
            logits = ct(torch.from_numpy(Xtr_z[b]).to(device))
            loss = F.cross_entropy(logits, torch.from_numpy(ytr[b]).to(device), weight=wt)
            opt.zero_grad(); loss.backward(); opt.step()
            tot += float(loss.item()); nb += 1
        if ep % 5 == 0 or ep == CT_EPOCHS - 1:
            ct.eval()
            with torch.no_grad():
                pred = []
                for i in range(0, len(Xte_z), BATCH):
                    pred.append(ct(torch.from_numpy(Xte_z[i:i+BATCH]).to(device)).argmax(1).cpu().numpy())
                pred = np.concatenate(pred)
            print(f"ct ep {ep}: loss {tot/nb:.4f} test_acc {accuracy_score(yte, pred):.3f} f1 {f1_score(yte, pred, average='macro'):.3f}", flush=True)

    ct.eval()
    with torch.no_grad():
        logits_tr = np.concatenate([ct(torch.from_numpy(Xtr_z[i:i+BATCH]).to(device)).cpu().numpy() for i in range(0, len(Xtr_z), BATCH)])
        logits_te = np.concatenate([ct(torch.from_numpy(Xte_z[i:i+BATCH]).to(device)).cpu().numpy() for i in range(0, len(Xte_z), BATCH)])
    prob_tr = torch.softmax(torch.from_numpy(logits_tr), dim=-1).numpy().astype(np.float32)
    prob_te = torch.softmax(torch.from_numpy(logits_te), dim=-1).numpy().astype(np.float32)
    type_te = np.array(names)[prob_te.argmax(1)]

    # Stage C: residual in z-space
    emu, esd = Etr.mean(0), Etr.std(0) + 1e-8
    Etr_z = ((Etr - emu) / esd).astype(np.float32)
    proto_z = ((proto - emu) / esd).astype(np.float32)
    prior_tr = (prob_tr @ proto_z).astype(np.float32)
    target_resid = Etr_z - prior_tr

    resid = ResidNet(Xtr_z.shape[1], Etr.shape[1], len(names)).to(device)
    opt2 = torch.optim.AdamW(resid.parameters(), lr=2e-3, weight_decay=1e-4)
    for ep in range(RES_EPOCHS):
        resid.train()
        perm = np.random.permutation(n)
        tot = 0.0; nb = 0
        for i in range(0, n, BATCH):
            b = perm[i:i+BATCH]
            xb = torch.from_numpy(Xtr_z[b]).to(device)
            pb = torch.from_numpy(prob_tr[b]).to(device)
            yb = torch.from_numpy(target_resid[b]).to(device)
            loss = F.mse_loss(resid(xb, pb), yb)
            opt2.zero_grad(); loss.backward(); opt2.step()
            tot += float(loss.item()); nb += 1
        if ep % 5 == 0 or ep == RES_EPOCHS - 1:
            print(f"res ep {ep}: {tot/nb:.4f}", flush=True)

    resid.eval()
    with torch.no_grad():
        r_te = np.concatenate([
            resid(torch.from_numpy(Xte_z[i:i+BATCH]).to(device), torch.from_numpy(prob_te[i:i+BATCH]).to(device)).cpu().numpy()
            for i in range(0, len(Xte_z), BATCH)
        ])
    # smooth residual per slide
    offset = 0
    r_s = r_te.copy()
    for coords in Cte:
        n_i = len(coords)
        r_s[offset:offset+n_i] = smooth(r_te[offset:offset+n_i], coords, K)
        offset += n_i
    pred_te = ((prob_te @ proto_z) + r_s) * esd + emu

    # SVG ranking from train
    svg = np.zeros(len(genes))
    for coords, expr in zip(Ctr, np.split(Etr, np.cumsum([len(c) for c in Ctr])[:-1])):
        svg += spatial_score(expr, coords, K)
    svg /= max(len(Ctr), 1)
    top50 = np.argsort(svg)[::-1][:50]
    pcc = pearson_cols(pred_te, Ete)
    # prior-only baseline
    prior_only = (prob_te @ proto_z) * esd + emu
    pcc_prior = pearson_cols(prior_only, Ete)

    acc = float(accuracy_score(Yte, type_te))
    f1 = float(f1_score(Yte, type_te, labels=names, average="macro", zero_division=0))
    per = {}
    offset = 0
    for coords, path in zip(Cte, hold):
        n_i = len(coords); sl = slice(offset, offset+n_i)
        pc = pearson_cols(pred_te[sl], Ete[sl])
        per[path.name] = {
            "n": int(n_i),
            "pcc_mean": float(pc.mean()),
            "svg50_pcc": float(pc[top50].mean()),
            "accuracy": float(accuracy_score(Yte[sl], type_te[sl])),
            "macro_f1": float(f1_score(Yte[sl], type_te[sl], labels=names, average="macro", zero_division=0)),
        }
        offset += n_i

    summary = {
        "protocol": "whole-sample holdout; neighbor-augmented UNI; CT-first then residual; prototypes from train markers",
        "train_samples": [p.name for p in train_paths],
        "holdout_samples": [p.name for p in hold],
        "n_train": int(len(Xtr)),
        "n_test": int(len(Xte)),
        "common_genes": len(genes),
        "logreg_test_acc": float(accuracy_score(yte, lr_te)),
        "logreg_test_macro_f1": float(f1_score(yte, lr_te, average="macro")),
        "celltype_accuracy": acc,
        "celltype_macro_f1": f1,
        "pcc_mean": float(pcc.mean()),
        "pcc_median": float(np.median(pcc)),
        "svg50_pcc": float(pcc[top50].mean()),
        "prior_only_pcc_mean": float(pcc_prior.mean()),
        "prior_only_svg50_pcc": float(pcc_prior[top50].mean()),
        "svg50_genes": [genes[i] for i in top50[:12]],
        "per_sample": per,
        "true_counts": {k: int((Yte == k).sum()) for k in names},
        "pred_counts": {k: int((type_te == k).sum()) for k in names},
        "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66, "top_svg_pcc": 0.70},
        "previous_xenium_uni_inslide": {"pcc_mean": 0.0984, "annotation_agreement": 0.220},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    (SITE / "data" / "xenium_holdout_summary.json").write_text(json.dumps(summary, indent=2))
    (SITE / "docs" / "assets" / "xenium_holdout_summary.json").write_text(json.dumps(summary, indent=2))
    np.save(OUT / "pred_expr_test.npy", pred_te.astype(np.float32))
    np.save(OUT / "type_true_test.npy", Yte)
    np.save(OUT / "type_pred_test.npy", type_te)
    print(json.dumps(summary, indent=2), flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cm = confusion_matrix(Yte, type_te, labels=names)
    cmn = cm / np.maximum(cm.sum(1, keepdims=True), 1)
    fig, ax = plt.subplots(figsize=(8.2, 6.8))
    im = ax.imshow(cmn, cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(len(names)), names, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(names)), names, fontsize=8)
    ax.set_xlabel("Predicted from H&E (UNI+neighbor)")
    ax.set_ylabel("Measured marker type")
    ax.set_title(f"Held-out  acc={acc:.2f}  macro-F1={f1:.2f}")
    fig.colorbar(im, ax=ax, fraction=0.046)
    fig.tight_layout()
    figd = SITE / "docs" / "assets" / "figures"
    figd.mkdir(parents=True, exist_ok=True)
    fig.savefig(figd / "fig_xenium_holdout_confusion.png", dpi=140)
    fig.savefig(OUT / "fig_confusion.png", dpi=140)
    plt.close()
    print("DONE_V2", flush=True)


if __name__ == "__main__":
    main()
