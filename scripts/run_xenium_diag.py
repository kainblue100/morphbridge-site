#!/usr/bin/env python3
"""Diagnostics: in-slide CT upper bound + holdout direct residual (no type prior)."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

ROOT = Path("/mnt/storage/bzhang/CellField/data/xenium_multi")
OUT = Path("/mnt/storage/bzhang/morphgate/results/cellfield/xenium_holdout")
SITE = Path("/mnt/storage/bzhang/morphbridge-site")
HOLDOUT = ("Xenium_LUAD_No17", "Xenium_TSU-41")
SEED = 0
K = 8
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
    t_j, nk_j = names.index("T cell"), names.index("NK")
    nk_win = top == nk_j
    labels[nk_win & (scores[:, t_j] > scores[:, nk_j] - 0.15)] = "T cell"
    return labels


def neigh(X, coords, k=8):
    kk = min(k + 1, len(X))
    idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
    return np.concatenate([X, X[idx].mean(1)], 1).astype(np.float32)


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0)) + 1e-12
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


class MLP(nn.Module):
    def __init__(self, d_in, d_out):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, 512), nn.GELU(), nn.Dropout(0.2),
            nn.Linear(512, 256), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(256, d_out),
        )
    def forward(self, x):
        return self.net(x)


def main():
    torch.manual_seed(SEED); np.random.seed(SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    samples = sorted(p for p in ROOT.iterdir() if (p / "expr.npy").exists())
    genes = sorted(set.intersection(*[set((p / "genes.txt").read_text().splitlines()) for p in samples]))
    names = list(MARKERS)
    hold = [p for p in samples if p.name in HOLDOUT]
    train_paths = [p for p in samples if p not in hold]

    # ---- in-slide upper bound on No16 ----
    p16 = ROOT / "Xenium_LUAD_No16"
    X = np.load(p16 / "X.npy").astype(np.float32)
    expr = np.load(p16 / "expr.npy").astype(np.float32)
    coords = np.load(p16 / "coords.npy").astype(np.float32)
    g = (p16 / "genes.txt").read_text().splitlines()
    expr = expr[:, [g.index(x) for x in genes]]
    Xn = neigh(X, coords)
    y = annotate(expr, genes)
    y_i = np.array([names.index(t) for t in y])
    rs = np.random.RandomState(SEED)
    idx = rs.permutation(len(X))
    tr, te = idx[: int(0.7 * len(X))], idx[int(0.7 * len(X)) :]
    sc = StandardScaler().fit(Xn[tr])
    Xz = sc.transform(Xn).astype(np.float32)
    counts = np.bincount(y_i[tr], minlength=len(names)).astype(np.float32)
    w = torch.from_numpy((counts.sum() / np.maximum(counts, 1)) / (counts.sum() / np.maximum(counts, 1)).mean()).float().to(device)
    ct = MLP(Xz.shape[1], len(names)).to(device)
    opt = torch.optim.AdamW(ct.parameters(), lr=1.5e-3, weight_decay=1e-4)
    for ep in range(30):
        ct.train(); perm = np.random.permutation(tr)
        for i in range(0, len(perm), BATCH):
            b = perm[i:i+BATCH]
            loss = F.cross_entropy(ct(torch.from_numpy(Xz[b]).to(device)), torch.from_numpy(y_i[b]).to(device), weight=w)
            opt.zero_grad(); loss.backward(); opt.step()
    ct.eval()
    with torch.no_grad():
        pred = ct(torch.from_numpy(Xz[te]).to(device)).argmax(1).cpu().numpy()
    inslide = {
        "accuracy": float(accuracy_score(y_i[te], pred)),
        "macro_f1": float(f1_score(y_i[te], pred, average="macro")),
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
    }
    print("inslide", inslide, flush=True)

    # ---- holdout direct expression (no type) ----
    def pack(paths):
        Xs, Es, Cs = [], [], []
        for p in paths:
            X = np.load(p / "X.npy").astype(np.float32)
            expr = np.load(p / "expr.npy").astype(np.float32)
            coords = np.load(p / "coords.npy").astype(np.float32)
            g = (p / "genes.txt").read_text().splitlines()
            expr = expr[:, [g.index(x) for x in genes]]
            Xs.append(neigh(X, coords)); Es.append(expr); Cs.append(coords)
            print("loaded", p.name, len(X), flush=True)
        return np.concatenate(Xs), np.concatenate(Es), Cs

    Xtr, Etr, Ctr = pack(train_paths)
    Xte, Ete, Cte = pack(hold)
    sc2 = StandardScaler().fit(Xtr)
    Xtrz, Xtez = sc2.transform(Xtr).astype(np.float32), sc2.transform(Xte).astype(np.float32)
    emu, esd = Etr.mean(0), Etr.std(0) + 1e-8
    Etrz = ((Etr - emu) / esd).astype(np.float32)
    model = MLP(Xtrz.shape[1], Etr.shape[1]).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    n = len(Xtrz)
    for ep in range(25):
        model.train(); perm = np.random.permutation(n); tot=0; nb=0
        for i in range(0, n, BATCH):
            b = perm[i:i+BATCH]
            loss = F.mse_loss(model(torch.from_numpy(Xtrz[b]).to(device)), torch.from_numpy(Etrz[b]).to(device))
            opt.zero_grad(); loss.backward(); opt.step(); tot += float(loss.item()); nb += 1
        if ep % 5 == 0 or ep == 24:
            print(f"direct ep {ep}: {tot/nb:.4f}", flush=True)
    model.eval()
    with torch.no_grad():
        pred_z = np.concatenate([model(torch.from_numpy(Xtez[i:i+BATCH]).to(device)).cpu().numpy() for i in range(0, len(Xtez), BATCH)])
    pred = pred_z * esd + emu
    pcc = pearson_cols(pred, Ete)
    # svg50 from train neighbor autocorr
    svg = np.zeros(len(genes))
    for coords, expr in zip(Ctr, np.split(Etr, np.cumsum([len(c) for c in Ctr])[:-1])):
        kk = min(K+1, len(expr))
        idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
        svg += pearson_cols(expr[idx].mean(1), expr)
    svg /= max(len(Ctr), 1)
    top50 = np.argsort(svg)[::-1][:50]

    # merge into existing summary
    prev = json.loads((OUT / "summary.json").read_text()) if (OUT / "summary.json").exists() else {}
    prev.update({
        "inslide_ct_upper_bound_No16": inslide,
        "holdout_direct_expr_pcc_mean": float(pcc.mean()),
        "holdout_direct_expr_pcc_median": float(np.median(pcc)),
        "holdout_direct_expr_svg50_pcc": float(pcc[top50].mean()),
        "diagnosis": "Frozen UNI(+neighbor) cannot recover marker types under sample holdout (logreg~0.14, NN~0.16). In-slide CT upper bound reported separately. Direct expr residual without type prior is the better expression path with current features.",
    })
    (OUT / "summary.json").write_text(json.dumps(prev, indent=2))
    (SITE / "data" / "xenium_holdout_summary.json").write_text(json.dumps(prev, indent=2))
    (SITE / "docs" / "assets" / "xenium_holdout_summary.json").write_text(json.dumps(prev, indent=2))
    print(json.dumps({k: prev[k] for k in prev if k in (
        "celltype_accuracy","pcc_mean","svg50_pcc","inslide_ct_upper_bound_No16",
        "holdout_direct_expr_pcc_mean","holdout_direct_expr_svg50_pcc","diagnosis")}, indent=2), flush=True)
    print("DONE_DIAG", flush=True)


if __name__ == "__main__":
    import json
    main()
