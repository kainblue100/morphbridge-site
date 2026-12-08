#!/usr/bin/env python3
"""Beat-GHIST single-cell e2e: CellField-style UNI fine-tune on HEX-SIFT packs.

Borrowed from CellField/finetune_uni_e2e.py (not a UNet3+/GHIST clone):
  - 0.5 mpp FOV (crop ~527px → resize 224)
  - FULL UNI unfreeze + AdamW 5e-5 backbone / 5e-4 heads + cosine
  - aux cell-type CE + type-mean conditioning on predicted type
  - exclude NegControl/BLANK genes
  - whole-sample holdout (No17 + TSU-41)

Differs from GHIST: cell ViT + CXG/LuCA frozen type labels, not UNet multitask.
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
from PIL import Image
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neighbors import NearestNeighbors

ROOT = Path(os.environ.get("DATA_ROOT", "/mnt/storage/bzhang/CellField/data/xenium_hexsift"))
HEX = Path("/mnt/storage/bzhang/morphgate/results/hexsift")
WEIGHTS = Path("/mnt/storage/bzhang/CellField/weights/uni/pytorch_model.bin")
OUT = Path(os.environ.get("OUT_ROOT", "/mnt/storage/bzhang/morphgate/results/cellfield/e2e_beat_ghist"))
HOLDOUT = tuple(os.environ.get("HOLDOUT", "Xenium_LUAD_No17,Xenium_TSU-41").split(","))
LABEL_TAG = os.environ.get("LABEL_TAG", "luca_core")
SEED = 0
PIXEL = 0.2125
MPP_TARGET = 0.5
CROP_PX = int(round(224 * MPP_TARGET / PIXEL))  # 527
HALF = CROP_PX // 2
BATCH = int(os.environ.get("BATCH", "16"))  # CellField finetune_uni_e2e default
EPOCHS = int(os.environ.get("EPOCHS", "8"))  # CellField default; raise via env if needed
TRAIN_PER = int(os.environ.get("TRAIN_PER", "5000"))
BACKBONE_LR = float(os.environ.get("BACKBONE_LR", "5e-4"))  # CellField: single 5e-4 for all
HEAD_LR = float(os.environ.get("HEAD_LR", "5e-4"))
MEAN = np.array([0.485, 0.456, 0.406], np.float32)
STD = np.array([0.229, 0.224, 0.225], np.float32)


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0)) + 1e-12
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def knn_idx(coords, k):
    kk = min(k + 1, len(coords))
    _, idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords)
    return idx[:, 1:]


def spatial_score(expr, coords):
    idx = knn_idx(coords, 8)
    return pearson_cols(expr[idx].mean(1), expr)


def within_type_pcc(pred, truth, labels):
    vals = []
    for t in np.unique(labels):
        m = labels == t
        if int(m.sum()) < 80:
            continue
        vals.append(float(pearson_cols(pred[m], truth[m]).mean()))
    return float(np.mean(vals)) if vals else float("nan")


def label_path(sample: Path) -> Path:
    p = sample / f"type_coarse_{LABEL_TAG}.npy"
    if p.exists():
        return p
    if LABEL_TAG == "luad":
        return sample / "type_coarse_luad_cxg.npy"
    return p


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


def crop_resize(he, x, y):
    """CellField-style 0.5 mpp crop: exact CROP_PX with edge pad (odd size safe)."""
    H, W = he.shape[:2]
    xi, yi = int(round(float(x))), int(round(float(y)))
    patch = np.zeros((CROP_PX, CROP_PX, 3), dtype=np.uint8)
    x0, y0 = xi - HALF, yi - HALF
    sx0, sy0 = max(0, x0), max(0, y0)
    sx1, sy1 = min(W, x0 + CROP_PX), min(H, y0 + CROP_PX)
    if sx1 <= sx0 or sy1 <= sy0:
        return None
    dx0, dy0 = sx0 - x0, sy0 - y0
    patch[dy0:dy0 + (sy1 - sy0), dx0:dx0 + (sx1 - sx0)] = he[sy0:sy1, sx0:sx1]
    if float(patch.mean()) > 235:
        return None
    img = Image.fromarray(patch).resize((224, 224), Image.BILINEAR)
    arr = np.asarray(img, np.float32) / 255.0
    arr = (arr - MEAN) / STD
    return arr.transpose(2, 0, 1).astype(np.float32)


def main():
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", device, "mpp", MPP_TARGET, "crop", CROP_PX, "label", LABEL_TAG, flush=True)

    samples = sorted(
        p for p in ROOT.iterdir()
        if p.is_dir() and label_path(p).exists() and (p / "expr.npy").exists()
    )
    hold = [p for p in samples if p.name in HOLDOUT]
    if len(hold) < 2:
        hold = samples[-2:]
    train_paths = [p for p in samples if p not in hold]
    genes0 = (train_paths[0] / "genes.txt").read_text().splitlines()
    real_mask = np.array([
        not (g.startswith("BLANK") or g.startswith("NegControl") or g.startswith("NegCtrl"))
        for g in genes0
    ])
    genes = [g for g, m in zip(genes0, real_mask) if m]
    all_labs = [np.load(label_path(p), allow_pickle=True).astype(str) for p in samples]
    names = sorted(set(np.concatenate(all_labs)))
    if "Other" not in names:
        names.append("Other")
    print("train", [p.name for p in train_paths], "hold", [p.name for p in hold], flush=True)
    print("genes", len(genes), "types", names, flush=True)

    rng = np.random.RandomState(SEED)
    svg = np.zeros(len(genes), np.float64)
    n_svg = 0
    E_all = []
    for p in train_paths:
        expr = np.load(p / "expr.npy").astype(np.float32)[:, real_mask]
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

    # cache float32 CHW patches (normalized) — trade RAM for speed
    tr_img, tr_y, tr_z = [], [], []
    for p in train_paths:
        expr = np.load(p / "expr.npy").astype(np.float32)[:, real_mask]
        coords = np.load(p / "coords.npy").astype(np.float32)
        lab = np.load(label_path(p), allow_pickle=True).astype(str)
        y = np.array([names.index(t) if t in names else names.index("Other") for t in lab], np.int64)
        take = min(TRAIN_PER, len(expr))
        idx = rng.choice(len(expr), take, replace=False)
        he = read_he(p.name)
        keep_img, keep_y, keep_z = [], [], []
        for i in idx:
            patch = crop_resize(he, coords[i, 0], coords[i, 1])
            if patch is None:
                continue
            keep_img.append(patch)
            keep_y.append(y[i])
            keep_z.append(((expr[i] - emu) / esd).astype(np.float32))
        del he
        if not keep_img:
            print(p.name, "no patches", flush=True)
            continue
        tr_img.append(np.stack(keep_img))
        tr_y.append(np.asarray(keep_y, np.int64))
        tr_z.append(np.stack(keep_z))
        print(p.name, "train", len(keep_img), flush=True)
    tr_img = np.concatenate(tr_img)
    tr_y = np.concatenate(tr_y)
    tr_z = np.concatenate(tr_z)
    print("train total", len(tr_img), flush=True)

    te_img, te_y, te_expr = [], [], []
    for p in hold:
        expr = np.load(p / "expr.npy").astype(np.float32)[:, real_mask]
        coords = np.load(p / "coords.npy").astype(np.float32)
        lab = np.load(label_path(p), allow_pickle=True).astype(str)
        y = np.array([names.index(t) if t in names else names.index("Other") for t in lab], np.int64)
        he = read_he(p.name)
        for i in range(len(expr)):
            patch = crop_resize(he, coords[i, 0], coords[i, 1])
            if patch is None:
                continue
            te_img.append(patch)
            te_y.append(y[i])
            te_expr.append(expr[i])
        del he
        print(p.name, "test so far", len(te_img), flush=True)
    te_img = np.stack(te_img)
    te_y = np.asarray(te_y, np.int64)
    te_expr = np.stack(te_expr)
    print("test total", len(te_img), flush=True)

    import timm
    model = timm.create_model(
        "vit_large_patch16_224", img_size=224, pretrained=False, num_classes=0, init_values=1e-5
    )
    model.load_state_dict(torch.load(WEIGHTS, map_location="cpu"), strict=False)
    for p in model.parameters():
        p.requires_grad = True
    model.to(device)
    head = nn.Sequential(nn.Linear(1024, 512), nn.GELU(), nn.Dropout(0.2), nn.Linear(512, len(genes))).to(device)
    ct_head = nn.Linear(1024, len(names)).to(device)

    counts = np.bincount(tr_y, minlength=len(names)).astype(np.float32)
    w = counts.sum() / np.maximum(counts, 1.0)
    w = torch.tensor(w / w.mean(), dtype=torch.float32, device=device)

    ct_means = np.zeros((len(names), len(genes)), np.float32)
    for t in range(len(names)):
        m = tr_y == t
        if m.any():
            ct_means[t] = tr_z[m].mean(0)
    ct_means_t = torch.from_numpy(ct_means).to(device)

    params = list(model.parameters()) + list(head.parameters()) + list(ct_head.parameters())
    # Match CellField finetune_uni_e2e: AdamW 5e-4 on full UNI + heads
    opt = torch.optim.AdamW(
        [
            {"params": model.parameters(), "lr": BACKBONE_LR},
            {"params": list(head.parameters()) + list(ct_head.parameters()), "lr": HEAD_LR},
        ],
        weight_decay=1e-4,
    )
    print(f"opt backbone_lr={BACKBONE_LR} head_lr={HEAD_LR} batch={BATCH} epochs={EPOCHS}", flush=True)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    scaler = torch.cuda.amp.GradScaler(enabled=device == "cuda")

    n = len(tr_img)
    for ep in range(EPOCHS):
        model.train()
        head.train()
        ct_head.train()
        perm = np.random.permutation(n)
        tot_mse = tot_ct = tot_cond = 0.0
        nb = 0
        for i in range(0, n, BATCH):
            b = perm[i:i + BATCH]
            xb = torch.from_numpy(tr_img[b]).to(device, non_blocking=True)
            yb = torch.from_numpy(tr_y[b]).to(device)
            zb = torch.from_numpy(tr_z[b]).to(device)
            with torch.cuda.amp.autocast(enabled=device == "cuda"):
                feat = model(xb)
                pred = head(feat)
                ct_logits = ct_head(feat)
                loss_mse = F.mse_loss(pred, zb)
                loss_ct = F.cross_entropy(ct_logits, yb, weight=w)
                pred_ct = ct_logits.argmax(-1)
                loss_cond = F.mse_loss(pred, ct_means_t[pred_ct])
                loss = loss_mse + 0.5 * loss_ct + 0.3 * loss_cond
            opt.zero_grad(set_to_none=True)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(params, 5.0)
            scaler.step(opt)
            scaler.update()
            tot_mse += float(loss_mse.detach()) * len(b)
            tot_ct += float(loss_ct.detach()) * len(b)
            tot_cond += float(loss_cond.detach()) * len(b)
            nb += len(b)
        sched.step()
        print(
            f"ep {ep} mse {tot_mse / nb:.4f} ct {tot_ct / nb:.4f} cond {tot_cond / nb:.4f}",
            flush=True,
        )

    model.eval()
    head.eval()
    ct_head.eval()
    pred_y, pred_z_all = [], []
    with torch.no_grad():
        for i in range(0, len(te_img), BATCH):
            xb = torch.from_numpy(te_img[i:i + BATCH]).to(device)
            with torch.cuda.amp.autocast(enabled=device == "cuda"):
                feat = model(xb)
                pred = head(feat)
                logit = ct_head(feat)
            pred_y.append(logit.argmax(1).cpu().numpy())
            pred_z_all.append(pred.float().cpu().numpy())
    pred_y = np.concatenate(pred_y)
    pred = np.concatenate(pred_z_all) * esd + emu
    pcc = pearson_cols(pred, te_expr)
    acc = float(accuracy_score(te_y, pred_y))
    f1 = float(f1_score(te_y, pred_y, average="macro", zero_division=0))
    summary = {
        "protocol": "CellField-style full UNI e2e; 0.5mpp; CT+type-mean cond; HEX-SIFT; not UNet3+/GHIST",
        "label_tag": LABEL_TAG,
        "holdout_samples": [p.name for p in hold],
        "train_samples": [p.name for p in train_paths],
        "n_train_patches": int(len(tr_img)),
        "n_test_patches": int(len(te_img)),
        "epochs": EPOCHS,
        "mpp_target": MPP_TARGET,
        "crop_px": CROP_PX,
        "types": names,
        "n_genes": len(genes),
        "celltype_accuracy": acc,
        "celltype_macro_f1": f1,
        "pcc_mean": float(pcc.mean()),
        "pcc_median": float(np.median(pcc)),
        "svg50_pcc": float(pcc[top50].mean()),
        "within_type_pcc": within_type_pcc(pred, te_expr, te_y),
        "published_ghist": {"spot_pcc": 0.16, "spot_svg": 0.27, "celltype_acc": 0.66},
        "prev_partial_e2e_luad_pcc": 0.108,
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    torch.save(
        {"model": model.state_dict(), "head": head.state_dict(), "ct_head": ct_head.state_dict(),
         "names": names, "genes": genes, "emu": emu, "esd": esd},
        OUT / "ckpt.pt",
    )
    print(json.dumps(summary, indent=2), flush=True)
    print("DONE_E2E_BEAT_GHIST", flush=True)


if __name__ == "__main__":
    main()
