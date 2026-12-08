# Figure audit acceptance (M01–M10 / V01–V07)

Source audit: MorphBridge 图表审计与修正 HTML (2026-12-08).

| ID | Status | Evidence |
|----|--------|----------|
| V01 | **blocked** | Registration QC not repaired on server OME; overlays marked QA blocked; plate withdrawn (`fig_hexsift_qa_blocked.png`) |
| V02 | **pass** | Results page tracks A/B; live.js removed red/green beats; paper Fig.2 restored to HER2ST archive |
| V03 | **partial** | Swimlane figure separates train/inference/eval; full donor isolation audit still needs server logs |
| V04 | **partial** | Holdout figure shows acc+F1; SVG gene list / pooled vs slide-equal still need scripted source tables |
| V05 | **pass** | Modules table uses evidence levels (proxy / exploratory / QA blocked) |
| V06 | **blocked** | Main registration + same-nucleus expression plates await QC-passed HE |
| V07 | **pass** | live.js notes snapshot vs static PNG; e2e card shows run time + completed ref count |

P0 done: artifact plate, cross-axis ranking, wrong paper fig, honest modules.
P1 partial: captions/history labels/swimlanes/live honesty.
P2 blocked on registration repair (server HE decode).
