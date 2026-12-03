# MorphBridge

Integrates **MorphGate** (morphology-linked gene gate) and **HistoBridge** (cross-resolution transfer protocol + evaluation discipline) with advantages from **Path2Space / HEiST** (foundation-style image features, robust-gene reporting, clinical-ready spatial composition) and the field framing around **R_max**.

## Claim

Predict only what morphology can support; use strong image features with a light head; always report a trivial baseline; never merge expression accuracy with clinical SpatioType claims into one leaderboard.

## What each source contributes

| Source | Kept |
|---|---|
| MorphGate | Gene gate (cross-patient morphology–expression Pearson ≥ τ); constant fill for rejected genes; deterministic splits |
| HistoBridge | Specimen-level splits; trivial baseline in every table; separate tracks; go/no-go vs mean and PCA+ridge before heavy models; optional shared latent when Xenium+Visium coexist |
| Path2Space / HEiST | Tile/spot embeddings + light regressor; report *robust* genes (consistently predictable) separately from full panel; downstream use is spatial composition, not raw PCC bragging |
| Field / R_max | Low predictability is often biology, not capacity; prefer high Moran / high expression genes for discovery |

## Pipeline

```
H&E spot tile
  -> image embedding (ResNet-18 here; UNI/CTransPath when available)
  -> PCA + 6-neighbor context  (+ optional MorphGate stain summary)
  -> MorphBridge head (val-selected ridge / knn / prototype / blend)
  -> MorphGate-style gate on alphabetically first training patient
       keep genes with train-side stain↔expression Pearson ≥ 0.10
       others filled with training mean (score 0 under PCC convention)
  -> metrics under Wang et al. Nat Commun 2025 4-fold protocol
```

Cross-resolution extension (HistoBridge Stage 3, not required for the GHIST table):

```
same specimen: Visium spots + Xenium cells
  -> shared molecular latent
  -> shuffle-pairing negative control
```

## Comparison policy vs GHIST

1. Same Wang folds and gene panels as MorphGate `compare.py`.
2. Three local arms: MorphGate (stain), GHIST-spot (6 expression programs), MorphBridge (embedding + gate).
3. MorphBridge-open (no gate) reported separately — never mixed into the gated column.
4. Published Fu et al. GHIST network numbers are **literature values** (different protocol / model selection), not a same-run column.
5. Trivial slide-mean baseline always included.

## Expected behavior

- Gating lowers all-gene mean PCC (constants score 0) but raises honesty of what the image supports.
- Stronger embeddings should lift MorphBridge-open above MorphGate-open and GHIST-spot on the same protocol.
- Beating published GHIST (PCC 0.16 / SVG 0.27) is a stretch goal, not the primary claim.

## Results (Wang et al. 2025 4-fold, server run 2026-12-02)

Protocol-matched local arms only. Published Fu et al. GHIST is literature, not same-run.

### HER2ST (785 genes)

| Method | PCC | SVG PCC | HVG PCC | Notes |
|---|---:|---:|---:|---|
| Trivial mean | 0.000 | 0.000 | 0.000 | HistoBridge baseline |
| MorphGate (gated) | 0.025 | 0.074 | 0.027 | stain features |
| GHIST-spot | 0.044 | 0.063 | 0.044 | 6 expression programs |
| **MorphBridge (gated)** | **0.030** | **0.145** | **0.070** | ~200 genes/fold pass gate |
| MorphGate open | 0.071 | 0.141 | 0.072 | no gate |
| **MorphBridge open** | **0.079** | **0.224** | **0.127** | best local arm |
| Published GHIST network | 0.16 | 0.27 | 0.20 | literature value |

### cSCC (997 genes)

| Method | PCC | SVG PCC | HVG PCC |
|---|---:|---:|---:|
| Trivial mean | 0.000 | 0.000 | 0.000 |
| MorphGate (gated) | 0.036 | 0.000 | 0.014 |
| GHIST-spot | 0.093 | 0.006 | 0.036 |
| MorphBridge (gated) | 0.055 | 0.054 | 0.032 |
| MorphGate open | 0.099 | 0.038 | 0.051 |
| **MorphBridge open** | **0.140** | **0.185** | **0.144** |
| Published GHIST (HER2ST lit.) | 0.16 | 0.27 | 0.20 |

Artifacts: `/mnt/storage/bzhang/morphgate/results/morphbridge/morphbridge_vs_ghist.json`
