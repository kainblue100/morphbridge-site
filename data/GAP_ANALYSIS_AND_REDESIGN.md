# Why MorphBridge lags published GHIST — and how to close the gap

## Current gap (HER2ST, Wang-style reporting)

| Arm | All-gene PCC | SVG PCC | What it actually is |
|---|---:|---:|---|
| MorphBridge-open | **0.079** | **0.224** | Frozen ResNet-18 + neighbor + classical head |
| Local GHIST-spot | 0.043 | 0.063 | 6 k-means expression programs + ridge on H&E feats |
| **Published Fu GHIST network** | **~0.16** | **~0.27** | UNet3+ multitask cell-level network (literature) |

Absolute gap ≈ **+0.08 PCC / +0.05 SVG**. MorphBridge already beats the *local* GHIST-spot surrogate; it has **not** matched the published network.

---

## Root causes (ranked)

### 1. We were not competing with the same model
Local `GHIST-spot` in MorphGate/MorphBridge is a **spot-level program mixture**:
k-means programs on training expression → predict mixture weights from H&E features → reconstruct expression.

Published GHIST is a **deep multitask network**:
- UNet 3+ backbone for nuclei segmentation + cell-type map
- Heads for morphology, cell type, neighborhood composition, gene expression
- Multi-head cross-attention refining expression with composition
- Optional unpaired scRNA **avgexp** cell-type priors
- Cell-level prediction aggregated to spots for the HER2ST table

Comparing MorphBridge to the literature number without re-running official GHIST mixes **capacity + protocol + surrogate**.

### 2. Representation ceiling (spot tile ≠ cell field)
MorphBridge sees a ResNet-18 embedding of a spot crop (+ 6 neighbors).  
GHIST sees nuclear instances, areas, types, and local cell-type composition.  
Many HER2ST SVGs (immune / stromal / IG genes) are **composition-driven**; without a cell field, PCC saturates.

### 3. No molecular prior
GHIST can blend morphology toward cell-type reference expression profiles (`use_avgexp`).  
MorphBridge predicts expression only from image features — harder for rare / weakly morphological genes.

### 4. Shallow decoder vs learned interactions
MorphBridge val-picks ridge / kNN / prototype / blend on PCA’d embeds.  
GHIST trains end-to-end with losses coupling cell type ↔ neighborhood ↔ expression.  
That multi-task inductive bias is a large part of the SVG lift (0.27 vs our 0.224).

### 5. Encoder strength
ResNet-18 ImageNet features ≪ pathology foundation models (UNI / CTransPath) and ≪ a task-trained UNet3+.  
DenseNet121 embeds exist on the server but were not the reported open track.

### 6. Training regime
GHIST: GPU, fold-wise deep training, nuclei masks, multi-task losses.  
MorphBridge: frozen encoder + closed-form heads — fast and honest, but underpowered for SOTA PCC.

### 7. Possible metric / preprocessing mismatch
Published Figure 3 uses the Wang benchmarking framework, but aggregation from cells→spots, gene transforms, and SVG definitions must be byte-aligned before claiming a loss. Same-run official GHIST is mandatory.

---

## Redesign: MorphBridge-X (gap-closing)

Keep MorphBridge discipline (trivial baseline, MorphGate tracks, Wang folds, never silent literature merge).  
Absorb the **mechanisms** that make GHIST strong.

```
H&E WSI / spot FOV
  ├─ Foundation tile encoder (UNI / CTransPath / DenseNet)          [B1]
  ├─ Nuclei branch (CellViT / Hover-Net / GHIST UNet backbone)     [B2]
  │     -> nucleus morph features
  │     -> soft cell-type map
  │     -> neighborhood composition histogram at each spot
  ├─ Optional scRNA atlas prior (avgexp by cell type)              [B3]
  └─ Fusion head                                                   [B4]
        composition tokens + morph tokens
        gene queries via multi-head cross-attention
        residual to program / mean baseline
  -> MorphGate gene gate (τ=0.10) on held-out train patient        [B5]
  -> report: trivial | gated | open | official-GHIST-same-run
```

### Work packages

| ID | Change | Expected lift | Priority |
|---|---|---|---|
| **P0** | Fair-run official GHIST under identical Wang folds + gene panel | Removes false gap / sets true target | P0 |
| **P1** | Swap ResNet-18 → UNI/CTransPath/DenseNet121 embeds (already partially on server) | +0.01–0.03 PCC | P0 |
| **P2** | Spot composition features: nuclei count, area, stain stats, predicted CT histogram | +0.02–0.04 SVG | P0 |
| **P3** | scRNA avgexp mixture head (GHIST-style `mlp_weights @ ref`) | +0.02–0.05 PCC on immune/SVG | P1 |
| **P4** | Cross-attention gene head (8-head) trained end-to-end on spot FOVs | +0.02–0.04 PCC | P1 |
| **P5** | Multi-task loss: expr + CT consistency + neighb KL | stabilizes SVG | P1 |
| **P6** | Optional: distill / fine-tune from GHIST checkpoint then MorphGate | closes residual | P2 |

### Training recipe (server-only)
1. Stage A — freeze foundation encoder; train fusion head 50–100 epochs, AdamW, fold-wise.  
2. Stage B — LoRA / last-block fine-tune encoder if Stage A plateaus.  
3. Curriculum: optimize SVG/HVG loss first 20 epochs, then full 785-gene panel.  
4. Early-stop on val PCC **without** gate; select gate on held-out train patient.  
5. Never enable aggressive spatial smoothing (already shown to hurt PCC).

### Success criteria
- **S1 Fairness:** official GHIST same-run number locked.  
- **S2 Local SOTA:** MorphBridge-X open > MorphBridge-open and > same-run GHIST-spot.  
- **S3 Literature chase:** MorphBridge-X open ≥ published 0.16 PCC **or** ≥ same-run official GHIST (whichever is the honest target).  
- **S4 Honesty:** gated track still beats trivial; tables keep separate tracks.

### Explicit non-goals
- Do not inflate all-gene PCC by dropping MorphGate from the gated column.  
- Do not report published Fu numbers as if they were this run.  
- Do not claim cell-type accuracy as expression accuracy.

---

## Immediate next experiments (server)

1. `fair_compare/run_official_ghist.py` — train/eval SydneyBioX/GHIST on HER2ST Wang folds.  
2. `morphbridge_x/embed_uni.py` — replace ResNet with foundation embeds; re-score open track.  
3. `morphbridge_x/spot_composition.py` — nuclei + CT histogram features → concat to design matrix.  
4. `morphbridge_x/train_attn_head.py` — cross-attn + avgexp prior; ablate P1–P5.
