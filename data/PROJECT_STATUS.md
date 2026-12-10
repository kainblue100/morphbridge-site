# MorphBridge 项目状态（2026-12-10 改口径）

服务器：`bzhang@10.13.8.200` · 约束：SERVER-ONLY

## 现行分工（用户确认）

1. **肺：** 展示目前最好结果 + 分析图（不对齐 HER2ST 文献 0.16/0.27）。
2. **乳腺：** 在 HER2ST 上与 GHIST **公平同任务**比较（Wang 4-fold）。

展示页：`docs/showcase/index.html` → https://kainblue100.github.io/morphbridge-site/showcase/

## 肺 · 当前最好 holdout

| 跑 | PCC | SVG50 | Within-type | CT acc |
|---|---:|---:|---:|---:|
| **UNI last-6** `e2e_hexsift_luad` | **0.108** | **0.300** | 0.049 | 0.282 |
| Beat full-UNI `e2e_beat_ghist` | 0.063 | 0.151 | 0.033 | 0.184 |

- 定位：oracle Xenium 坐标（非 H&E 核检测端到端）
- Holdout：No17 + TSU-41；信号偏 TSU-41，No17≈0
- 分析图：空间基因 / 逐基因 PCC / H&E 注释 / 多区域 / 共享 UMAP / GrandQC A·B·C

## 乳腺 · 公平对 GHIST（HER2ST）

| | PCC | SVG | HVG |
|---|---:|---:|---:|
| GHIST 文献 | 0.160 | 0.270 | 0.200 |
| **CellField DenseNet v4 Wang-4fold** | **0.210** | **0.273** | 0.200 |
| CellField CTransPath Wang-4fold | 0.239 | 0.192 | 0.164 |

- 协议：spot-as-node · Wang 4-fold（与 GHIST 原文 HER2ST 任务对齐）
- 诚实点：fold2 PCC 为负；macro 不能当稳定泛化
- 下一步可选：同机复现官方 GHIST 权重作为同跑对照列（literature 列保留）

## 已完成诊断（仍有效，不再当主线阻塞借口）

CUR-01/02/03、GrandQC01、TSU-41 官方 GrandQC A、No17 GHIST 配对骨架（matched 11407，模型分仍缺）

## 不再作为“必须先做完才能展示”的项

- 用肺分数追齐乳腺 GHIST 0.16/0.27
- 等官方肺 GHIST 模型分才展示肺结果
