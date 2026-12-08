# MorphBridge 产品路线：对标 8 篇公众号 + STEP

优先级：**先单细胞超过 GHIST**（CellField 风格 e2e），再并行落地模块。

## 公众号映射（按用户给出的链接顺序）

| # | 链接尾缀 | 文章主题 | MorphBridge 功能 |
|---|---|---|---|
| 1 | `JfF9IvUu…` | Path2Space：H&E→ST，SpatioTypes，疗效 | 表达预测底座 + 空间分型/疗效原型 |
| 2 | `VSxc86_z…` | **Hist2Prot**：H&E→单细胞空间蛋白组 | **空间蛋白组预测**（主文） |
| 3 | `8uBZxvF…` | **stPainter**：泛癌扩散补全低覆盖 panel | **全转录组补全**（主文之一） |
| 4 | `6nqgp2j…` | OmiCLIP/Loki：跨器官 ST-bank，多任务 | **跨组织/跨癌肿** 预测与检索 |
| 5 | `rMhYGV3…` | **VISTA**：基准对比 + 预后空间域 | **比较分析**（对标全部方法/图） |
| 6 | `V59l-TE…` | LUNA：由表达生成空间坐标 | 空间重建 / 缺失核补全（辅助） |
| 7 | `dtxFrVW…` | **PRISM**：H&E 预测 NSCLC 系统治疗早期疗效 | **分型 + 预后/疗效** |
| 8 | `sjdNXzI…` | sc+ST+基因组：CNV、克隆演化、生态位 | **CNV 预测 + 演化推断** |

用户点名对应关系：

1. **比较分析** ← 第 5 篇 VISTA（全指标 vs SOTA、外部队列、TCGA 预后）
2. **全转录组补全** ← 第 6 篇用户编号；工程上以 **stPainter(#3)** + **STEP GeneEnhancement** 为主实现
3. **空间蛋白组** ← 第 2 篇 Hist2Prot + 论文 **STEP**（Xenium/CITE-seq/IMC 三模态）
4. **跨组织跨癌肿** ← 第 4 篇 Loki/OmiCLIP（ST-bank 多器官条件）
5. **分型与预后** ← 第 7 篇 PRISM（+ Path2Space SpatioTypes / VISTA Cluster）
6. **CNV + 演化** ← 第 8 篇（InferCNV/CopyKAT 风格 + 克隆映射回切片）

## STEP（Nat Genet）并行能力

仓库：`childishHU/STEP`  
流水线：`ExtractFeatures → CellIdentification → GeneEnhancement`  
用于：全转录组增强、蛋白/ADT 推断、整片未测区域补全。

## 单细胞超 GHIST（当前冲刺）

| 项 | 做法 |
|---|---|
| 对齐 | HEX-SIFT 14/17 |
| 标签 | 5× CELLxGENE（优先 `luca_core` / `luad`） |
| 训练 | `train_e2e_beat_ghist.py`：0.5 mpp、**全量解冻 UNI**、CT + type-mean 条件、整样本 holdout |
| 成功线 | holdout per-gene PCC / CT-acc / SVG50 ≥ 同机 GHIST；文献 spot 0.16/0.27 作参照不冒充 |

## 模块落地顺序（可并行工程）

| ID | 模块 | 首批交付物 |
|---|---|---|
| M0 | Beat GHIST e2e | `e2e_beat_ghist/summary.json` |
| M1 | Compare (VISTA-style) | `docs/compare/` 扩展：PCC/MI/JSD/SSIM/GAS/SAS 表 |
| M2 | Full transcriptome | `scripts/impute_stpainter_style.py` + STEP GeneEnhancement 封装 |
| M3 | Spatial proteomics | Hist2Prot 风格头 + STEP 蛋白分支；HEMIT 公开验证 |
| M4 | Cross-cancer | 癌种条件嵌入 / LuCA+HLCA 联合；跨 holdout 组织 |
| M5 | Subtype/prognosis | 空间域 → SpatioType / PRISM 式疗效头（TCGA 代理） |
| M6 | CNV/evolution | 转录组 InferCNV → 克隆 → 空间映射报告 |

## 站点入口（拟）

`docs/modules/{compare,fulltx,proteomics,cross,prognosis,cnv}/index.html`  
导航挂到 `docs/index.html`。
