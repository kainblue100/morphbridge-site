# CUR-01 execution report (M01–M10 continuation)

**Run ID:** `heqc_20261208T0947Z`  
**When:** 2026-12-08T09:47Z  

## M01 — Where wedges first appear

Per-sample heuristic (black fraction / corner / stripe) comparing:

| Stage | Meaning |
|-------|---------|
| A_raw_decode | Input `XeniumHE_*.tif` before HEX-SIFT |
| B_aligned_decode_chw_fix | `he_aligned.ome.tif` after HEX-SIFT (CHW→HWC) |
| C_plot_downsample | Annot-style stride downsample |

| Sample | First failure | raw black_frac | aligned black_frac | plot-ds |
|--------|---------------|----------------|--------------------|---------|
| No14 | none_detected_by_heuristic | 0.003 | 0.011 | 0.011 |
| No16 | **B_aligned_decode_chw_fix** | 0.003 | **0.951** | 0.951 |
| No17 | **B_aligned** | 0.003 | **0.633** | 0.633 |
| No3 | **B_aligned** | 0.004 | **0.937** | 0.937 |
| TSU-25 | **B_aligned** | 0.003 | **0.981** | 0.981 |
| TSU-41 | **B_aligned** | 0.000 | **0.108** | 0.108 |

**Conclusion:** Raw H&E looks clean. Artifacts appear at **HEX-SIFT aligned OME** (warp/write/decode), not at plot downsampling (C matches B). Plate remains **BLOCKED**. `bbox-out=0` recorded but **not** a registration pass.

**Evidence paths**
- Server: `/mnt/storage/bzhang/morphgate/results/cellfield/he_qc/<sample>/`
- Site: `docs/assets/figures/he_qc/<sample>/{thumb_raw,thumb_aligned,thumb_plot_downsample,thumb_coords}.png` + `qc.json`
- Summary: `docs/assets/he_qc_summary.json`
- Script: `scripts/qc_he_artifact_trace.py`

## V02 — Paper Fig.2 + no cross-task win/lose

| Check | Result |
|-------|--------|
| `fig2_results.png` SHA256[:16] | `bf03dc092902a461` |
| equals `fig2_results_her2st_archive.png` | **yes** |
| differs from `fig_holdout_benchmark.png` | **yes** |
| `live.js` red/green beats UI | removed (CUR-01 rewrite); local pull watcher that re-broke it was killed |
| Results/compare pages | tracks separated; plate marked BLOCKED |

## SVG gene IDs / denominators / run IDs

| Item | Location |
|------|----------|
| SVG50 gene IDs (n=50) | `docs/assets/svg50_gene_ids.json` (e.g. SFTPB, NAPSA, SCGB3A2, …) |
| Definition | train-slide spatial neighbor PCC rank; test mean over those 50 |
| `n_test_patches` | filtered patches after border/white crop (≠ pack N) |
| Pack holdout N | in enriched tag `summary.json` → `holdout_pack_denominators` |
| e2e snapshot run_id | written by `sync_docs_live.sh` as `e2e_all5_snapshot_<UTC>` |
| Enrich script | `scripts/enrich_e2e_provenance.py` |

## Remaining blockers

1. **Fix HEX-SIFT aligned HE** for No16/No17/No3/TSU-25/(TSU-41) — re-run alignment or repair OME write; raw inputs are OK.
2. **Independent landmark / nucleus-in QC** after aligned HE is clean (not yet run; required for plate eligibility).
3. **Slide-equal vs pooled** aggregation tables still need explicit export for every metric (partial in enrich notes).
4. **luca_core / luca_ext** last-6 e2e not finished.
5. **beat-GHIST full-UNI** finished but weak (PCC≈0.063); needs diagnosis after HE QC.

## Acceptance snapshot

| ID | Status |
|----|--------|
| V01 | **partial** — first-failure localized to aligned OME; not yet repaired |
| V02 | **pass** |
| V03 | partial (unchanged) |
| V04 | **partial→improved** — SVG IDs + denominators documented |
| V05 | pass |
| V06 | **blocked** — plate blocked until aligned HE fixed + landmark QC |
| V07 | **pass** — run_id / snapshot notes in live card + JSON |
