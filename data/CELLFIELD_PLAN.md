# MorphBridge → CellField：单细胞层面超越 GHIST

参考：[CellField 站点](https://kainblue100.github.io/CellField/) · 本地实现 `/mnt/storage/bzhang/CellField/`

## 调研结论（综合）

| 方法 | 粒度 | 关键机制 | 可借鉴点 |
|---|---|---|---|
| **GHIST** (Nat Methods 2025) | 单细胞 | UNet3+ 多任务（类型/邻域/形态/表达） | 多任务归纳偏置、avgexp 先验；发表 HER2ST ~0.16/0.27 |
| **CellField** | 细胞图 + 流匹配 | GraphSAGE + 条件流匹配 + 基础模型嵌入 | 打 GHIST 三盲区：直方图邻域 / 点回归 / 从零训 UNet |
| **DeepSpot2Cell** | 虚单细胞 | DeepSet + 多尺度 PFM（cell/spot/邻域 tile）+ spot 监督 | Visium 弱监督→细胞预测 |
| **sCellST** (Nat Commun 2025) | 单细胞 | CellViT 核检测 + MoCo SSL + MIL 聚合 | spot 标签反推细胞表达 |
| **CELLO** | 单细胞 | 单次 PFM 前向 + 网格采样 + 距离衰减交叉注意力 | 可扩展细胞特征抽取 |
| **STFlow / Phoenix** | WSI / 细胞 | 流匹配生成空间转录组 | 整片联合分布 vs 逐点回归 |
| **Hist2Cell** | 细胞丰度 | 图注意力 + Transformer | 细胞共定位图结构 |

MorphBridge-X（CTransPath open **0.094 / 0.247**）已证明：冻结病理基础模型 > 浅层 ResNet，但仍缺 **细胞图消息传递** 与 **生成式共表达建模**。

**综合选型（已落地）**：以 CellField 为骨架（图 + 流匹配 + CT/邻域多任务），换更强 PFM（CTransPath / UNI），HER2ST 用 Wang 折 spot 代理先冲 S2，Xenium 用真细胞节点冲 S3；Hover-Net 核实例用于后续真细胞图（替代 spot-as-node）。

## 成功标准

1. **S2 spot**：HER2ST Wang 4-fold `pcc_mean > 0.16` 且 `svg_pcc > 0.27`（已有 CellField DenseNet 初跑：0.210 / 0.273，需 CTransPath 复现加固）
2. **S3 单细胞**：Xenium LUAD 测试细胞 per-gene PCC / 细胞类型准确率 ≥ 同机 GHIST
3. **S5 诚实**：fold 方差、gated/open、文献数字分列；不把 spot-as-node 冒充真单细胞

## 执行阶段

| ID | 内容 | 状态 |
|---|---|---|
| CF0 | 调研 + 方案文档（本文） | 进行中 |
| CF1 | HER2ST CellField：换 CTransPath 嵌入重跑 Wang 4-fold | 排队 |
| CF2 | Xenium 真单细胞：UNI/HE 细胞嵌入 + 流匹配训练/评测 | 排队 |
| CF3 | 补完 Hover-Net 剩余 8 片 → 真细胞节点图（替代 spot-as-node） | 等 GPU |
| CF4 | 写入站点 results/gap；与 MorphBridge-X / 发表 GHIST 同表 | 待数字 |

## 架构（落地版）

```
H&E
  → 核实例 (Hover-Net) 或 spot 代理节点
  → 病理基础模型细胞/spot 嵌入 (CTransPath / UNI)
  → kNN 细胞图（仅同切片内）
  → Graph 编码器 + 多任务头（CT / 邻域）
  → 流匹配速度场 + 回归残差
  → Wang 折 / Xenium hold-out 评测
```

## 已有数字（需标注）

- CellField HER2ST v4（DenseNet spot-as-node，fold-macro）：**PCC 0.2096 / SVG 0.2732**（fold2 为负，方差大）
- MorphBridge-X CTransPath open：0.0944 / 0.2473
- 发表 GHIST：~0.16 / ~0.27
