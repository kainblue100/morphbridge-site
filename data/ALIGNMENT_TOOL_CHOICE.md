# H&E–Xenium 配准工具选型

| 工具 | 场景 | 对本任务 | 结论 |
|---|---|---|---|
| **HEX-SIFT** | H&E → Xenium DAPI，SIFT+FLANN 单应性 | 专为该问题设计；环境已在 `/home/bzhang/HEX-SIFT-main`；GHIST Takano 已产出 `he_aligned.ome.tif` | **选用** |
| VALIS | 同模态连续切片刚体+非刚体 | 本仓用于乳腺连续 H&E 三维叠片，不是 H&E↔荧光 DAPI | 不用 |
| 自研密度搜索 | 细胞点密度 vs H&E 组织掩膜 | 17 例中大量 corr&lt;0.35，无法严格通过 | 停用 |

选用理由：跨模态关键点匹配、输出 H&E 到 DAPI 坐标系、可与细胞坐标（µm / 0.2125）直接对齐；不引入 GHIST 的 UNet 表达模型。
