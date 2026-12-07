#!/usr/bin/env python3
"""CPU smoke: CellField on Xenium UNI subset for early single-cell signal."""
import sys
import time

import numpy as np
import torch
import torch.nn.functional as F
from sklearn.cluster import KMeans
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, "/mnt/storage/bzhang/CellField")
from cellfield import CellField
from cellfield.data import neighbour_composition_target

DATA = "/mnt/storage/bzhang/CellField/data/xenium_luad_uni"
DEVICE = "cpu"
EPOCHS = 80
K = 8
N_CLUSTERS = 8
SEED = 0
SUBSET = 12000


def build_edges(coords, k=8):
    nn = NearestNeighbors(n_neighbors=k + 1).fit(coords)
    knn = nn.kneighbors(coords, return_distance=False)
    src = np.repeat(np.arange(len(coords)), k)
    dst = knn[:, 1:].reshape(-1)
    return torch.from_numpy(src.astype(np.int64)), torch.from_numpy(dst.astype(np.int64))


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0))
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def main():
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    X = np.load(f"{DATA}/X.npy").astype(np.float32)
    coords = np.load(f"{DATA}/coords.npy").astype(np.float32)
    expr = np.load(f"{DATA}/expr.npy").astype(np.float32)
    genes = open(f"{DATA}/genes.txt").read().splitlines()

    rng = np.random.RandomState(SEED)
    keep = np.sort(rng.choice(len(X), min(SUBSET, len(X)), replace=False))
    X, coords, expr = X[keep], coords[keep], expr[keep]
    n, g = expr.shape
    print(f"smoke data: {n} cells, {g} genes", flush=True)

    mu = expr.mean(0)
    sd = expr.std(0) + 1e-8
    ez = (expr - mu) / sd
    mx = X.mean(0)
    sx = X.std(0) + 1e-8
    Xz = (X - mx) / sx

    idx = rng.permutation(n)
    tr = idx[: int(0.7 * n)]
    te = idx[int(0.85 * n) :]
    print("train/test:", len(tr), len(te), flush=True)

    src, dst = build_edges(coords, k=K)
    edge_index = (src.to(DEVICE), dst.to(DEVICE))
    x = torch.from_numpy(Xz).to(DEVICE)
    z1 = torch.from_numpy(ez).to(DEVICE)

    km = KMeans(n_clusters=N_CLUSTERS, n_init=10, random_state=SEED).fit(ez[tr])
    pseudo = km.predict(ez).astype(np.int64)
    ct = torch.from_numpy(pseudo).to(DEVICE)
    nt = neighbour_composition_target(ct, edge_index, N_CLUSTERS)

    model = CellField(
        d_in=X.shape[1],
        d_genes=g,
        n_cell_types=N_CLUSTERS,
        d_hidden=128,
        d_flow_hidden=256,
        n_graph_layers=3,
        dropout=0.2,
    ).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    tr_t = torch.from_numpy(tr).to(DEVICE)

    t0 = time.time()
    for ep in range(EPOCHS):
        model.train()
        h = model.encode(x, edge_index)
        z1_tr, h_tr = z1[tr_t], h[tr_t]
        z0 = torch.randn_like(z1_tr)
        t = torch.rand(z1_tr.shape[0], 1, device=DEVICE)
        zt = (1 - t) * z0 + t * z1_tr
        v = model.velocity(zt, t, h_tr)
        loss_flow = ((v - (z1_tr - z0)) ** 2).mean()
        loss_reg = F.mse_loss(model.predict_expression(h_tr), z1_tr)
        loss_ct = F.cross_entropy(model.predict_cell_type(h_tr), ct[tr_t])
        loss_nc = F.mse_loss(F.softmax(model.predict_neighborhood(h_tr), dim=-1), nt[tr_t])
        total = loss_flow + loss_reg + 0.5 * loss_ct + 0.5 * loss_nc
        opt.zero_grad()
        total.backward()
        opt.step()
        sched.step()
        if ep % 20 == 0 or ep == EPOCHS - 1:
            print(
                f"  ep {ep}: flow {loss_flow.item():.4f} reg {loss_reg.item():.4f} "
                f"ct {loss_ct.item():.4f} ({time.time() - t0:.0f}s)",
                flush=True,
            )

    model.eval()
    with torch.no_grad():
        h = model.encode(x, edge_index)
        pred = model.predict_expression(h).cpu().numpy()

    pcc = pearson_cols(pred[te], ez[te])
    print("=== XENIUM CPU SMOKE (test cells) ===", flush=True)
    print(f"per-gene pcc mean: {pcc.mean():.4f}  median: {np.median(pcc):.4f}", flush=True)
    print(f"pcc > 0.1 genes: {(pcc > 0.1).sum()}/{len(pcc)}", flush=True)
    top = np.argsort(pcc)[::-1][:15]
    print("top genes:", [(genes[i], round(float(pcc[i]), 3)) for i in top], flush=True)


if __name__ == "__main__":
    main()
