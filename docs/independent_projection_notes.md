# 独立单细胞队列 LODO 正交投影 — 方法、口径与复现结论

生成日期：2026-12-25
脚本：`D:/KIRC_IJMS/scripts/02_scRNA/11_independent_projection.R`
种子：20261224；BLAS/OMP/MKL 线程均为 2。

## 1. LODO 口径（先于分析固定）

- 本研究主力发现来自两套**已完整**公开数据集的整合分析：GSE207493（57,000 细胞，19 例，全部 ccRCC，无正常样本）与 GSE159115（20,623 细胞，ccRCC 7 例 + normal 6 例；chRCC 样本 SI_21561 已排除）。主分析合计 77,623 细胞。
- **GSE269826 未下载完成，定位为后续补充队列，本次 LODO 不作为发现队列、也不作为验证队列，未进入任何评分、对照或作图。**
- 留一方式为两套完整数据集互留一（leave-one-dataset-out）：
  - 方向 A：参考 GSE207493 → 目标 GSE159115；
  - 方向 B：参考 GSE159115 → 目标 GSE207493。
- **评分与状态判定不做联合整合（no joint integration）**：基因集、抑制 TAM 阈值均来自参考数据集；目标细胞在自身 log-normalized 表达上独立评分，不与参考数据集做 harmony/CCA 对齐。
- 目标对象在子集内各自重建干净 v5 assay（counts + data 双图层），独立选择高变基因、ScaleData、PCA（30 PCs）、UMAP（dims 1:20，seed 20261224），仅用于可视化投影，不参与跨数据集打分。

## 2. 评分与状态定义

### 2.1 M2 12 基因 signature

- 基因清单：LUCAT1、MT1G、XCL1、AURKB、HJURP、TROAP、TPSB2、DLAT、DPEP1、SLC6A3、ALDOB、LILRA4（12/12 在位）。
- 12 个基因中**仅 DLAT 为铜死亡锚点基因**，其余为候选 signature 成员；不得将该签名整体表述为铜死亡签名。
- 评分方法：稀疏矩阵 `Matrix::colMeans` 对 log-normalized 表达在 12 个基因上取细胞均值。**未使用 Seurat `AddModuleScore`**（本环境在 77k 细胞多套评分下会病态挂起，已验证为性能死路）。

### 2.2 免疫抑制 TAM 状态

- 状态判定：`cell_type == "TAM/Macrophage"` 且 `score_tam_m2 ≥ 参考数据集 TAM 内 score_tam_m2 中位数`。
- 阈值随参考集迁移到目标集：方向 A 阈值 1.5176（GSE207493 TAM 中位数）；方向 B 阈值 1.4148（GSE159115 TAM 中位数）。目标集不使用自身中位数作为阈值。
- `score_tam_m2` 为主流程已算好的 TAM/m2 谱系评分，沿用主对象注释，未在本次重算。

### 2.3 一致性判定规则

- 主分析方向在完整 master 对象上计算（仅用于符号匹配）：
  - M2：ccRCC 中位数 0.0000，normal 中位数 0.22385，delta = −0.22385，方向 **higher_in_normal**；
  - 抑制 TAM 占比：ccRCC 0.5377，normal 0.0218，delta = 0.5159，方向 **enriched_in_ccRCC**。
- 复现判定：留出集效应量符号与主分析符号一致记 `reproduced=yes`，否则 `no`。M2 用中位数差（ccRCC − normal）与 Wilcoxon AUC；抑制 TAM 用 TAM 内状态占比、Fisher 精确检验 OR。

## 3. 两方向结果

### 3.1 方向 A：参考 GSE207493 → 目标 GSE159115（目标内含 ccRCC + normal）

| 指标 | 比较 | n ccRCC | n normal | 效应量 | AUC | p 值 | 复现 |
|---|---|---:|---:|---|---:|---:|---|
| M2 signature 评分 | target ccRCC vs target normal | 16,076 | 4,547 | median ccRCC 0，normal 0.22385；delta −0.22385 | 0.2396 | ≈0 | yes |
| 抑制 TAM 占比 | target ccRCC vs target normal | 3,253（TAM） | 827（TAM） | frac 0.5435 vs 0.0181；OR 64.53 | — | 3.05e-209 | yes |

- M2 方向：normal 侧更高，与主分析 higher_in_normal 一致。
- 抑制 TAM：ccRCC TAM 内富集，与主分析 enriched_in_ccRCC 一致。

### 3.2 方向 B：参考 GSE159115 → 目标 GSE207493（目标无正常样本）

| 指标 | 比较 | n ccRCC | normal 对照 | 效应量 | AUC | p 值 | 复现 |
|---|---|---:|---|---|---:|---:|---|
| M2 signature 评分 | target ccRCC vs reference normal baseline | 57,000 | 参考集 normal 基线 | median ccRCC 0，normal 0.22385；delta −0.22385 | 0.2147 | ≈0 | yes |
| 抑制 TAM 占比 | target ccRCC vs reference normal baseline | 7,255（TAM） | 参考集 normal TAM 基线 | frac 0.5858 vs 0.0278；OR 49.45 | — | 6.48e-246 | yes |

- 目标 GSE207493 全部为 ccRCC，**目标内不存在肿瘤-正常对照**；normal 一栏为参考数据集（GSE159115）正常细胞基线，不构成目标集内的肿瘤-正常检验。
- M2 与抑制 TAM 相对参考正常基线的方向，与主分析一致。

## 4. 逐条复现/未复现清单

1. M2 评分方向，方向 A（GSE159115 内对照）：**复现**（normal 更高，符号匹配主分析）。
2. 抑制 TAM 富集，方向 A（GSE159115 内对照）：**复现**（ccRCC TAM 内占比显著更高，OR 64.53）。
3. M2 评分方向，方向 B（GSE207493 vs 参考正常基线）：**复现**（符号匹配主分析 higher_in_normal）。
4. 抑制 TAM 富集，方向 B（GSE207493 vs 参考正常基线）：**复现**（OR 49.45）。

**不可检验 / 未声称的项：**

- 方向 B 目标集内**无法做肿瘤-正常对照**；其 normal 比较项仅为参考集正常基线，不能表述为 GSE207493 自身的正常组织差异。
- 单细胞层面 M2 签名为 log-normalized 表达均值，**在两套数据中均在正常侧更高**；这与 bulk 预后/风险评分的高风险方向不可直接等同。本次复现的是主分析单细胞方向，**不是**把 bulk 风险签名在单细胞层证明为肿瘤高表达。
- 小样本问题（如 GSE29609 类小队列）不适用本次 LODO；本次未纳入该队列。

## 5. 局限

- 细胞级 Wilcoxon/Fisher 检验把细胞视为独立单位，存在伪重复；样本级推断（按患者聚合）未在本次投影中完成。
- 投影未对参考与目标之间做批次校正，跨数据集评分差异可能叠加批次/平台效应。
- 抑制 TAM 状态由参考集 TAM 中位数阈值定义，属相对划分；阈值随参考集变化，不代表绝对生物学边界。
- M2 签名仅 DLAT 一个铜死亡锚点，签名整体不能标注为铜死亡驱动签名。
- 未做双细胞二次复核、未做 CNV 层面恶性/正常上皮判定（沿用主流程既有方法局限）。

## 6. 交付物

- 图：`D:/KIRC_IJMS/figures/Fig_independent_projection.pdf`（cairo）+ `Fig_independent_projection.png`（300 dpi）。
- 表：`D:/KIRC_IJMS/results/tables/scrna_independent_projection_consistency.csv`。
- 对象：`D:/KIRC_IJMS/results/rds/scrna_projection_GSE159115.rds`（20,623 细胞）、`scrna_projection_GSE207493.rds`（57,000 细胞）。
- 日志：`D:/KIRC_IJMS/results/logs/11_independent_projection.log`、`sessionInfo_11_independent_projection.txt`。
