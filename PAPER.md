# MorphBridge: disciplined morphology-to-transcript prediction for spatial transcriptomics

*Report structure and figure captioning inspired by the CellGemma technical report.*

## Abstract

We present **MorphBridge**, a framework that connects H&E morphology to spatial gene expression with MorphGate gene selection, HistoBridge evaluation hygiene, and a light multi-scale predictor. Under Wang et al. (2025) four-fold patient-aware cross-validation on HER2ST and cSCC, MorphBridge-open improves over MorphGate-open and a local GHIST-spot baseline, while published Fu et al. GHIST numbers remain an external literature reference (~0.16 / ~0.27 on HER2ST).

## 1. Background

Predicting RNA from H&E is bounded by how tightly each gene couples to visible morphology. Methods that maximize all-gene Pearson correlation can look strong while predicting near-constants. MorphGate zeros genes that fail a morphology-linked gate; HistoBridge insists on specimen-level splits and trivial baselines; Path2Space / HEiST emphasize foundation features, robust genes, and downstream utility; GHIST remains a strong published network reference that must not be silently mixed into same-run tables.

## 2. Design

**Inputs.** Center-spot H&E patches plus neighbor context.  
**Encoder.** ResNet / DenseNet / foundation embeddings.  
**Heads.** Ridge, kNN retrieval, prototype blending, optional residual path.  
**Gate.** MorphGate τ = 0.10 fit on a held-out training patient; failing genes score 0 on the gated track.  
**Protocol.** Wang 4-fold CV; trivial baseline always present; gated / open / literature tracks labeled separately.

![Figure 1](docs/assets/figures/fig1_overview.png)

**Figure 1 | MorphBridge overview.**

## 3. Results

![Figure 2](docs/assets/figures/fig2_results.png)

**Figure 2 | Protocol-matched comparison.**

### HER2ST (Wang 4-fold)

| Method | All-gene PCC | SVG PCC | Track |
|--------|-------------:|--------:|-------|
| Trivial mean | 0.000 | 0.000 | baseline |
| MorphGate gated | 0.025 | 0.074 | gated |
| MorphGate open | 0.071 | 0.141 | open |
| GHIST-spot (local) | 0.043 | 0.063 | open-local |
| MorphBridge gated | 0.030 | 0.145 | gated |
| **MorphBridge open** | **0.079** | **0.224** | open-local |
| Fu et al. GHIST (published) | ~0.16 | ~0.27 | literature |

### cSCC (Wang 4-fold)

| Method | All-gene PCC | SVG PCC | Track |
|--------|-------------:|--------:|-------|
| Trivial mean | 0.000 | 0.000 | baseline |
| MorphGate gated | 0.036 | 0.000 | gated |
| MorphGate open | 0.099 | 0.038 | open |
| GHIST-spot (local) | 0.093 | 0.006 | open-local |
| MorphBridge gated | 0.055 | 0.054 | gated |
| **MorphBridge open** | **0.140** | **0.185** | open-local |

![Figure 4](docs/assets/figures/fig4_gate.png)

**Figure 4 | Gate effect.** Open vs gated MorphBridge.

## 4. Discussion

MorphBridge’s primary claim is a reproducible evaluation contract plus a competitive light predictor under that contract. It already beats MorphGate and local GHIST-spot on the open track. Closing the gap to published Fu GHIST should proceed through stronger encoders and multi-scale / retrieval ideas without abandoning gating or trivial baselines.

## 5. Limitations

- Published GHIST figures are literature values, not same-run columns.
- DenseNet / foundation swaps require regenerating tables.
- Downstream SpatioType / biomarker tracks are planned.
- Biological R_max implies many genes should remain unscored.

## Companion site

Browse `docs/` for interactive pages: Paper · Principles · Tutorial · Results.
