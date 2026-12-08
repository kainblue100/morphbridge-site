#!/usr/bin/env python3
"""End-to-end cell model on HEX-SIFT-aligned H&E (not a GHIST UNet clone).

Differences from GHIST:
  - cell-centric ViT (UNI) fine-tune, not whole-slide UNet3+
  - frozen CELLxGENE LUAD labels for type; matched signed-diff + ranking
  - test-time: H&E patches only (no measured types / expression)

Shared with the beat-GHIST goal:
  - whole-sample holdout, HEX-SIFT registration, reference cell types
  - multitask type + expression under one trainable backbone
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import tifffile
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neighbors import NearestNeighbors

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
HEX = Path("/mnt/storage/bzhang/morphgate/results/hexsift")
WEIGHTS = Path("/mnt/storage/bzhang/CellField/weights/uni/pytorch_model.bin")
OUT = Path(os.environ.get("OUT_ROOT", "/mnt/storage/bzhang/morphgate/results/cellfield/e2e_hexsift"))
HOLDOUT = tuple(os.environ.get("HOLDOUT", "Xenium_LUAD_No17,Xenium_TSU-41").split(","))
LABEL_TAG = os.environ.get("LABEL_TAG", "luad")  # luad|hlca_core|hlca_full|luca_core|luca_ext
SEED = 0
PATCH = 224
HALF = PATCH // 2
BATCH = 12
EPOCHS = int(os.environ.get("EPOCHS", "8"))
TRAIN_PER = int(os.environ.get("TRAIN_PER", "6000"))
K_PAIR = 16
W_CT = 2.0
W_EXPR = 1.0
W_DIFF = 0.75
W_RANK = 0.5
UNFREEZE_LAST = 6  # last N ViT blocks + norm
MEAN = torch.tensor([0.485, 0.456, 0.406]).view(1, 3, 1, 1)
STD = torch.tensor([0.229, 0.224, 0.225]).view(1, 3, 1, 1)


def label_path(sample: Path) -> Path:
    """Prefer type_coarse_<tag>.npy; fall back to luad/hlca_cxg aliases. Never raise."""
    p = sample / f"type_coarse_{LABEL_TAG}.npy"
    if p.exists():
        return p
    if LABEL_TAG == "luad":
        return sample / "type_coarse_luad_cxg.npy"
    if LABEL_TAG == "hlca_core":
        alt = sample / "type_coarse_hlca_cxg.npy"
        if alt.exists():
            return alt
    return p


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0)) + 1e-12
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def knn_idx(coords, k):
    kk = min(k + 1, len(coords))
    dist, idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords)
    return dist[:, 1:], idx[:, 1:]


def match_pairs(coords, y):
    dist, idx = knn_idx(coords, K_PAIR)
    partner = np.full(len(coords), -1, np.int64)
    pdist = np.full(len(coords), np.nan, np.float32)
    for i in range(len(coords)):
        for t, j in enumerate(idx[i]):
            if y[j] == y[i]:
                partner[i] = int(j)
                pdist[i] = dist[i, t]
                break
    good = partner >= 0
    if int(good.sum()) > 20:
        partner[pdist > np.quantile(pdist[good], 0.9)] = -1
    return partner


def spatial_score(expr, coords):
    idx = knn_idx(coords, 8)[1]
    return pearson_cols(expr[idx].mean(1), expr)


def within_type_pcc(pred, truth, labels):
    vals = []
    for t in np.unique(labels):
        m = labels == t
        if int(m.sum()) < 80:
            continue
        vals.append(float(pearson_cols(pred[m], truth[m]).mean()))
    return float(np.mean(vals)) if vals else float("nan")


def delta_corr(pred, truth, partner):
    i = np.flatnonzero(partner >= 0)
    j = partner[i]
    keep = i < j
    i, j = i[keep], j[keep]
    if len(i) < 50:
        return float("nan"), 0
    return float(pearson_cols(pred[i] - pred[j], truth[i] - truth[j]).mean()), int(len(i))


def read_he(folder: str):
    path = HEX / folder / "final" / "he_aligned.ome.tif"
    he = tifffile.imread(path)
    if he.ndim == 3 and he.shape[0] in (1, 3) and he.shape[-1] not in (3, 4):
        he = np.transpose(he, (1, 2, 0))
    if he.ndim == 2:
        he = np.stack([he] * 3, -1)
    if he.shape[-1] > 3:
        he = he[..., :3]
    if he.dtype != np.uint8:
        he = np.clip(he, 0, 255).astype(np.uint8)
    return np.ascontiguousarray(he)


def crop_batch(he, coords, idx):
    H, W = he.shape[:2]
    out = np.zeros((len(idx), PATCH, PATCH, 3), np.uint8)
    keep = []
    for j, i in enumerate(idx):
        x = int(round(float(coords[i, 0])))
        y = int(round(float(coords[i, 1])))
        if x < HALF or y < HALF or x >= W - HALF or y >= H - HALF:
            continue
        patch = he[y - HALF:y + HALF, x - HALF:x + HALF]
        if patch.shape[:2] != (PATCH, PATCH):
            continue
        out[len(keep)] = patch
        keep.append(j)
    if not keep:
        return np.zeros((0, PATCH, PATCH, 3), np.uint8), np.zeros((0,), np.int64)
    return out[:len(keep)], np.asarray(keep, np.int64)


def load_uni(device):
    import timm
    model = timm.create_model(
        "vit_large_patch16_224", img_size=224, pretrained=False, num_classes=0, init_values=1e-5
    )
    model.load_state_dict(torch.load(WEIGHTS, map_location="cpu"), strict=False)
    model.to(device)
    for p in model.parameters():
        p.requires_grad = False
    for blk in model.blocks[-UNFREEZE_LAST:]:
        for p in blk.parameters():
            p.requires_grad = True
    for p in model.norm.parameters():
        p.requires_grad = True
    return model


def batch_img(patches, device):
    t = torch.from_numpy(patches).to(device, non_blocking=True)
    t = t.permute(0, 3, 1, 2).float().div_(255.0)
    return (t - MEAN.to(device)) / STD.to(device)


class Heads(nn.Module):
    def __init__(self, n_types, n_genes):
        super().__init__()
        self.ct = nn.Sequential(nn.Linear(1024, 512), nn.GELU(), nn.Dropout(0.2), nn.Linear(512, n_types))
        self.ex = nn.Sequential(nn.Linear(1024, 512), nn.GELU(), nn.Dropout(0.15), nn.Linear(512, n_genes))

    def forward(self, feat):
        return self.ct(feat), self.ex(feat)


def encode(model, img, train_mode):
    # frozen early blocks under no_grad; later blocks trainable
    model.eval()
    with torch.no_grad():
        x = model.patch_embed(img)
        x = model._pos_embed(x)
        x = model.patch_drop(x)
        x = model.norm_pre(x)
        for blk in model.blocks[:-UNFREEZE_LAST]:
            x = blk(x)
    if train_mode:
        for blk in model.blocks[-UNFREEZE_LAST:]:
            blk.train()
        model.norm.train()
    x = x.detach().requires_grad_(train_mode)
    for blk in model.blocks[-UNFREEZE_LAST:]:
        x = blk(x)
    x = model.norm(x)
    return x[:, 0]


def main():
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", device, "unfreeze_last", UNFREEZE_LAST, flush=True)

    samples = sorted(
        p for p in ROOT.iterdir()
        if p.is_dir() and label_path(p).exists() and (p / "expr.npy").exists()
    )
    hold = [p for p in samples if p.name in HOLDOUT]
    if len(hold) < 2:
        hold = samples[-2:]
    train_paths = [p for p in samples if p not in hold]
    genes = (train_paths[0] / "genes.txt").read_text().splitlines()
    all_labs = [np.load(label_path(p), allow_pickle=True).astype(str) for p in samples]
    names = sorted(set(np.concatenate(all_labs)))
    if "Other" not in names:
        names.append("Other")
    print("label_tag", LABEL_TAG, "train", [p.name for p in train_paths], "hold", [p.name for p in hold], "types", names, flush=True)

    # build train cache of patches (subsampled) — keep in RAM as uint8
    rng = np.random.RandomState(SEED)
    tr_img, tr_y, tr_z, tr_partner = [], [], [], []
    emu = None
    esd = None
    svg = np.zeros(len(genes), np.float64)
    n_svg = 0

    # first pass stats on full stored cells
    E_all = []
    for p in train_paths:
        expr = np.load(p / "expr.npy").astype(np.float32)
        coords = np.load(p / "coords.npy").astype(np.float32)
        E_all.append(expr)
        svg += spatial_score(expr, coords)
        n_svg += 1
    Ecat = np.concatenate(E_all)
    emu = Ecat.mean(0).astype(np.float32)
    esd = (Ecat.std(0) + 1e-8).astype(np.float32)
    svg /= max(n_svg, 1)
    top50 = np.argsort(svg)[::-1][:50]
    del E_all, Ecat

    for p in train_paths:
        expr = np.load(p / "expr.npy").astype(np.float32)
        coords = np.load(p / "coords.npy").astype(np.float32)
        lab = np.load(label_path(p), allow_pickle=True).astype(str)
        y = np.array([names.index(t) if t in names else names.index("Other") for t in lab], np.int64)
        partner = match_pairs(coords, y)
        take = min(TRAIN_PER, len(expr))
        idx = np.sort(rng.choice(len(expr), take, replace=False))
        he = read_he(p.name)
        patches, local = crop_batch(he, coords, idx)
        del he
        if len(local) == 0:
            print(p.name, "no patches", flush=True)
            continue
        sel = idx[local]
        # remap partners into selected subset (-1 if partner not in sel)
        pos = {int(i): j for j, i in enumerate(sel)}
        part = np.full(len(sel), -1, np.int64)
        for j, i in enumerate(sel):
            pj = partner[i]
            if pj >= 0 and int(pj) in pos:
                part[j] = pos[int(pj)]
        # offset later when concatenating
        tr_img.append(patches)
        tr_y.append(y[sel])
        tr_z.append(((expr[sel] - emu) / esd).astype(np.float32))
        tr_partner.append(part)
        print(p.name, "train patches", len(sel), flush=True)

    # offset partners across samples
    offs = 0
    parts = []
    for part in tr_partner:
        q = part.copy()
        m = q >= 0
        q[m] += offs
        parts.append(q)
        offs += len(part)
    tr_img = np.concatenate(tr_img)
    tr_y = np.concatenate(tr_y)
    tr_z = np.concatenate(tr_z)
    tr_partner = np.concatenate(parts)
    print("train total", len(tr_img), flush=True)

    # test: all cells with patches
    te_img, te_y, te_expr, te_partner, te_names = [], [], [], [], []
    for p in hold:
        expr = np.load(p / "expr.npy").astype(np.float32)
        coords = np.load(p / "coords.npy").astype(np.float32)
        lab = np.load(label_path(p), allow_pickle=True).astype(str)
        y = np.array([names.index(t) if t in names else names.index("Other") for t in lab], np.int64)
        partner = match_pairs(coords, y)
        he = read_he(p.name)
        patches, local = crop_batch(he, coords, np.arange(len(expr)))
        del he
        sel = local  # indices into full arrays
        pos = {int(i): j for j, i in enumerate(sel)}
        part = np.full(len(sel), -1, np.int64)
        for j, i in enumerate(sel):
            pj = partner[i]
            if pj >= 0 and int(pj) in pos:
                part[j] = pos[int(pj)]
        te_img.append(patches)
        te_y.append(y[sel])
        te_expr.append(expr[sel])
        te_partner.append(part)
        te_names.append(p.name)
        print(p.name, "test patches", len(sel), flush=True)
    # offset test partners
    offs = 0
    parts = []
    for part in te_partner:
        q = part.copy()
        m = q >= 0
        q[m] += offs
        parts.append(q)
        offs += len(part)
    te_img = np.concatenate(te_img)
    te_y = np.concatenate(te_y)
    te_expr = np.concatenate(te_expr)
    te_partner = np.concatenate(parts)

    counts = np.bincount(tr_y, minlength=len(names)).astype(np.float32)
    w = counts.sum() / np.maximum(counts, 1.0)
    w = torch.tensor(w / w.mean(), dtype=torch.float32, device=device)

    model = load_uni(device)
    heads = Heads(len(names), len(genes)).to(device)
    n_tune = sum(p.numel() for p in model.parameters() if p.requires_grad)
    print("tunable", n_tune, flush=True)
    opt = torch.optim.AdamW(
        [
            {"params": [p for p in model.parameters() if p.requires_grad], "lr": 5e-5},
            {"params": heads.parameters(), "lr": 1e-3},
        ],
        weight_decay=1e-4,
    )
    scaler = torch.cuda.amp.GradScaler(enabled=device == "cuda")

    n = len(tr_img)
    for ep in range(EPOCHS):
        heads.train()
        perm = np.random.permutation(n)
        tot = 0.0
        nb = 0
        for i in range(0, n, BATCH):
            b = perm[i:i + BATCH]
            img = batch_img(tr_img[b], device)
            yb = torch.from_numpy(tr_y[b]).to(device)
            zb = torch.from_numpy(tr_z[b]).to(device)
            with torch.cuda.amp.autocast(enabled=device == "cuda"):
                feat = encode(model, img, True)
                logit, pred_z = heads(feat)
                loss = W_CT * F.cross_entropy(logit, yb, weight=w) + W_EXPR * F.mse_loss(pred_z, zb)
                pb = tr_partner[b]
                m = pb >= 0
                if m.any():
                    # partners may be outside batch — encode separately
                    j = pb[m]
                    img_j = batch_img(tr_img[j], device)
                    feat_j = encode(model, img_j, True)
                    _, pred_j = heads(feat_j)
                    mask = torch.from_numpy(np.ascontiguousarray(m)).to(device)
                    d_pred = pred_z[mask] - pred_j
                    d_true = zb[mask] - torch.from_numpy(tr_z[j]).to(device)
                    loss = loss + W_DIFF * F.huber_loss(d_pred, d_true, delta=1.0)
                    keep = d_true.abs().mean(1) > 0.15
                    if keep.any():
                        loss = loss + W_RANK * F.relu(0.1 - torch.sign(d_true[keep]) * d_pred[keep]).mean()
            opt.zero_grad(set_to_none=True)
            scaler.scale(loss).backward()
            scaler.step(opt)
            scaler.update()
            tot += float(loss.detach())
            nb += 1
        print(f"ep {ep} loss {tot / max(nb, 1):.4f}", flush=True)

    # eval
    model.eval()
    heads.eval()
    pred_y, pred_z_all = [], []
    with torch.no_grad():
        for i in range(0, len(te_img), BATCH):
            img = batch_img(te_img[i:i + BATCH], device)
            with torch.cuda.amp.autocast(enabled=device == "cuda"):
                feat = encode(model, img, False)
                logit, pred_z = heads(feat)
            pred_y.append(logit.argmax(1).cpu().numpy())
            pred_z_all.append(pred_z.float().cpu().numpy())
    pred_y = np.concatenate(pred_y)
    pred = np.concatenate(pred_z_all) * esd + emu
    pcc = pearson_cols(pred, te_expr)
    acc = float(accuracy_score(te_y, pred_y))
    f1 = float(f1_score(te_y, pred_y, average="macro", zero_division=0))
    dcorr, npair = delta_corr(pred, te_expr, te_partner)
    summary = {
        "protocol": "E2E UNI last-6-block fine-tune on HEX-SIFT H&E patches; CXG type labels; expr + matched diff/rank. Not UNet3+/GHIST.",
        "label_tag": LABEL_TAG,
        "holdout_samples": [p.name for p in hold],
        "train_samples": [p.name for p in train_paths],
        "n_train_patches": int(len(tr_img)),
        "n_test_patches": int(len(te_img)),
        "epochs": EPOCHS,
        "unfreeze_last_blocks": UNFREEZE_LAST,
        "types": names,
        "celltype_accuracy": acc,
        "celltype_macro_f1": f1,
        "pcc_mean": float(pcc.mean()),
        "pcc_median": float(np.median(pcc)),
        "svg50_pcc": float(pcc[top50].mean()),
        "within_type_pcc": within_type_pcc(pred, te_expr, te_y),
        "neighbor_delta_corr": dcorr,
        "n_delta_pairs": npair,
        "pred_counts": {names[i]: int((pred_y == i).sum()) for i in range(len(names))},
        "true_counts": {names[i]: int((te_y == i).sum()) for i in range(len(names))},
        "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66, "top_svg_pcc": 0.70},
        "previous_frozen_hex_ready": True,
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    torch.save({"heads": heads.state_dict(), "names": names, "emu": emu, "esd": esd}, OUT / "heads.pt")
    print(json.dumps(summary, indent=2), flush=True)
    print("DONE_E2E", flush=True)


if __name__ == "__main__":
    main()
