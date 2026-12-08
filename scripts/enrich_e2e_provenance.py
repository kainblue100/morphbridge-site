#!/usr/bin/env python3
"""Add SVG gene IDs, per-sample denominators, run metadata to e2e summaries."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from sklearn.neighbors import NearestNeighbors

BASE = Path("/mnt/storage/bzhang/morphgate/results/cellfield")
PACK = Path("/mnt/storage/bzhang/CellField/data/xenium_hexsift")
SITE = Path("/mnt/storage/bzhang/morphbridge-site/docs/assets")
HOLDOUT = ["Xenium_LUAD_No17", "Xenium_TSU-41"]
TAGS = ["luad", "hlca_core", "hlca_full", "luca_core", "luca_ext"]


def pearson_cols(pred, truth):
    p = pred.astype(np.float64) - pred.mean(0, keepdims=True)
    t = truth.astype(np.float64) - truth.mean(0, keepdims=True)
    d = np.sqrt((p * p).sum(0) * (t * t).sum(0)) + 1e-12
    return np.nan_to_num((p * t).sum(0) / d, nan=0.0)


def spatial_score(expr, coords):
    kk = min(9, len(coords))
    _, idx = NearestNeighbors(n_neighbors=kk).fit(coords).kneighbors(coords)
    return pearson_cols(expr[idx[:, 1:]].mean(1), expr)


def real_gene_mask(genes):
    return np.array([
        not (g.startswith("BLANK") or g.startswith("NegControl") or g.startswith("NegCtrl"))
        for g in genes
    ])


def train_svg_genes():
    """Recompute train-set SVG ranking (same rule as trainers) → top50 gene IDs."""
    train = sorted(
        p for p in PACK.iterdir()
        if p.is_dir() and p.name not in HOLDOUT and (p / "expr.npy").exists()
    )
    genes0 = (train[0] / "genes.txt").read_text().splitlines()
    mask = real_gene_mask(genes0)
    genes = [g for g, m in zip(genes0, mask) if m]
    svg = np.zeros(len(genes), np.float64)
    n = 0
    for p in train:
        expr = np.load(p / "expr.npy").astype(np.float32)[:, mask]
        coords = np.load(p / "coords.npy").astype(np.float32)
        svg += spatial_score(expr, coords)
        n += 1
    svg /= max(n, 1)
    top50 = np.argsort(svg)[::-1][:50]
    return {
        "n_train_samples_for_svg": n,
        "n_real_genes": len(genes),
        "svg50_gene_ids": [genes[i] for i in top50],
        "svg50_gene_indices": [int(i) for i in top50],
        "svg_definition": "per-gene PCC of expression vs mean of 8 spatial neighbors; ranked on TRAIN slides only; test PCC then averaged on those 50 genes",
    }


def per_holdout_denominators():
    out = {}
    for name in HOLDOUT:
        p = PACK / name
        coords = np.load(p / "coords.npy")
        out[name] = {
            "n_cells_in_pack": int(len(coords)),
            "note": "pack N; e2e n_test_patches may be lower after border/white crop filters",
        }
    return out


def main():
    svg_meta = train_svg_genes()
    dens = per_holdout_denominators()
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = []
    for tag in TAGS:
        p = BASE / f"e2e_hexsift_{tag}" / "summary.json"
        if not p.exists():
            continue
        d = json.loads(p.read_text())
        d["run_id"] = f"e2e_hexsift_{tag}"
        d["summary_enriched_at"] = stamp
        d["svg50_meta"] = svg_meta
        d["holdout_pack_denominators"] = dens
        d["metric_denominator_note"] = {
            "pcc_mean": "mean over all real genes of per-gene PCC on concatenated holdout patches that passed crop filters",
            "svg50_pcc": "mean PCC over the 50 train-ranked SVG genes (IDs in svg50_meta.svg50_gene_ids)",
            "n_test_patches": "count after border/white filters — not raw pack cell count",
            "aggregation": "patches pooled across holdout slides then gene-wise PCC (not slide-equal mean unless stated)",
        }
        p.write_text(json.dumps(d, indent=2))
        rows.append({
            "tag": tag,
            "run_id": d["run_id"],
            "pcc_mean": d.get("pcc_mean"),
            "svg50_pcc": d.get("svg50_pcc"),
            "n_test_patches": d.get("n_test_patches"),
            "celltype_accuracy": d.get("celltype_accuracy"),
            "celltype_macro_f1": d.get("celltype_macro_f1"),
        })
        print("enriched", tag, flush=True)

    beat = BASE / "e2e_beat_ghist" / "summary.json"
    if beat.exists():
        d = json.loads(beat.read_text())
        d["run_id"] = "e2e_beat_ghist_luad"
        d["summary_enriched_at"] = stamp
        d["svg50_meta"] = svg_meta
        d["holdout_pack_denominators"] = dens
        beat.write_text(json.dumps(d, indent=2))
        print("enriched beat", flush=True)

    # refresh site all5 with provenance
    all5 = {
        "updated_at": stamp,
        "run_id": f"e2e_all5_snapshot_{stamp}",
        "protocol": "E2E UNI last-6 vs CELLxGENE refs on HEX-SIFT packs; whole-sample holdout No17+TSU-41",
        "svg50_meta": svg_meta,
        "holdout_pack_denominators": dens,
        "beats_ghist_spot_pcc": False,
        "beats_ghist_note": "Do not compare lung Xenium SC PCC to Fu GHIST breast HER2ST spot 0.16",
        "results": rows,
        "beat_ghist": None,
    }
    if beat.exists():
        bd = json.loads(beat.read_text())
        all5["beat_ghist"] = {
            "run_id": bd.get("run_id"),
            "pcc_mean": bd.get("pcc_mean"),
            "svg50_pcc": bd.get("svg50_pcc"),
            "celltype_accuracy": bd.get("celltype_accuracy"),
            "celltype_macro_f1": bd.get("celltype_macro_f1"),
            "status": "done",
        }
        all5["beat_ghist_status"] = "done"
    if rows:
        best = max(rows, key=lambda r: r["pcc_mean"] or -1)
        all5["best_tag"] = best["tag"]
        all5["best_pcc"] = best["pcc_mean"]
    (BASE / "e2e_all5_summary.json").write_text(json.dumps(all5, indent=2))
    (SITE / "e2e_all5_summary.json").write_text(json.dumps(all5, indent=2))
    (SITE / "svg50_gene_ids.json").write_text(json.dumps(svg_meta, indent=2))
    print("DONE_ENRICH", stamp, "svg50", len(svg_meta["svg50_gene_ids"]), flush=True)


if __name__ == "__main__":
    main()
