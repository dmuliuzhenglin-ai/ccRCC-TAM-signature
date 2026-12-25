# 供体级 pseudobulk 复核（抑制 TAM 程序）— 方法、口径与结论

生成日期：2026-12-25
主脚本：`D:/KIRC_IJMS/scripts/02_scRNA/12_donor_pseudobulk.R`
辅助脚本：`12c_recompute_consistency.R`（一致性表重算）、`12d_figure_pseudobulk.R`（独立出图）、`12e_verify.R`（交付核验）。
种子 20261224；BLAS/OpenMP/MKL 线程均为 2；全程串行，未打断正在运行的 SCENIC 进程。

## 1. 供体口径

- 供体（donor）= `sample_id`。GSE159115 的 `patient` 字段在多样本间重复，不能作为供体键。
- 共 32 个供体：26 ccRCC、6 normal。
  - GSE159115：7 ccRCC + 6 normal（唯一可做数据集内肿瘤-正常供体比较的队列）。
  - GSE207493：19 ccRCC，无正常样本，仅作描述性汇总，不进入肿瘤-正常检验。
- 细胞数 77,623；原始计数来自 `scrna_qc.rds` 的 32 个 counts 层（整数 raw counts，条码与注释表 100% 重合）。未重跑整合，未改动主整合对象。

## 2. 方法

- **Pseudobulk 计数**：按样本把原始计数逐基因求和，得到 22,307 基因 × 32 供体矩阵（低表达零基因剔除）。
- **抑制 TAM 状态（细胞级定义，复用到供体层面）**：`cell_type == "TAM/Macrophage"` 且 `score_tam_m2 ≥ TAM 内 tam_m2 中位数`；主分析阈值 1.4882。
- **供体级指标**：
  - `frac_supp_tam`：供体内抑制 TAM 数 / TAM 数；
  - `mean_tam_m2_tam`：供体内 TAM 的 tam_m2 均值；
  - `pb_marker_program`：pseudobulk 中抑制 TAM 标志基因集的 mean log2(CPM+1)。
- **标志基因集**：来自 `scrna_suppressive_markers.csv`，lineage=TAM、抑制 TAM 簇（5,3,0,12,9,17,2,1,4,10）、padj<0.05 且 logFC>0，去重后 4,570 个在 pseudobulk 中检出。
- **供体层统计**：GSE159115 内 7 ccRCC vs 5 normal（1 例正常供体 0 个 TAM，在 TAM 占比/评分中剔除），Wilcoxon 秩和（exact=FALSE），报告中位数、均值、差值、AUC、p。
- **Pseudobulk DE**：edgeR 准似然（QL），TMM 标准化，filterByExpr 过滤，design ~ group；BH 校正 FDR。DE 仅在 GSE159115 供体内做。

## 3. 供体级结果（GSE159115，Wilcoxon）

| 指标 | n ccRCC | n normal | 中位数 ccRCC | 中位数 normal | 差值 | AUC | p | 与细胞级方向 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 抑制 TAM / TAM 占比 | 7 | 5 | 0.6556 | 0.0183 | +0.6373 | 1.000 | 0.00568 | 一致（ccRCC 更高） |
| TAM tam_m2 均值 | 7 | 5 | 1.5436 | 0.5666 | +0.9770 | 1.000 | 0.00577 | 一致（ccRCC 更高） |
| Pseudobulk 标志程序 | 7 | 6 | 3.1314 | 3.4237 | −0.2923 | 0.0476 | 0.00822 | **不一致**（整体组织 pseudobulk 中 ccRCC 更低） |

- 细胞级主分析方向：抑制 TAM 在 ccRCC 富集（ccRCC 0.5377 vs normal 0.0218）。供体层面 TAM 构成与 TAM 内在评分同向，且不依赖细胞级伪重复。
- Pseudobulk 整体组织标志程序方向相反：4,563 个进入 DE 的标志基因中 0 个 FDR<0.05；全转录组 22,140 基因中 45 个 FDR<0.05，均不在标志集内。

## 4. 局限（如实报告）

- 正常供体仅 6 例（TAM 相关指标可用 5 例），样本量小，秩和检验功效有限；尽管前两项 AUC=1.0，仍不应外推为强人群效应。
- 整体组织 pseudobulk 受细胞组成（上皮占比）与批次/平台混杂；宽 TAM 标志基因集（4,570）含正常驻留髓系标志，整体组织层面的程序差异不能直接等同于 TAM 内在差异。TAM 构成/内在评分与整体组织表达程序是两个不同层次，结论不可互相替代。
- GSE207493 19 例 ccRCC 无正常对照，只做描述性汇总（中位抑制 TAM 占比 0.5684、tam_m2 1.4025、程序 3.6720），未参与肿瘤-正常检验。
- DE 未在模型中校正数据集；正常样本全部来自 GSE159115，数据集与疾病部分共线。
- 未改动主稿、整合对象与既有 bulk 产物。
