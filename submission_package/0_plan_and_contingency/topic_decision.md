# 选题决策记录（下游所有分析以本文件为准）

- 决策日期：2026-12-24
- 证据来源：`docs/novelty_search.md`（70 条已核验 PMID/DOI）；关键撞车文献已由组织者经 E-utilities 独立复核。

## 决策
- 原乳酸化（lactylation）锚点：**NO-GO**。PMID 42625671（Front Endocrinol 2026，sc+ML 乳酸化 13 基因模型，含 ICB 响应，CDT1）与 PMID 41817785（Discov Oncol 2026，bulk+scRNA 11 基因 LRGS，E-MTAB-1980 验证、Treg/免疫障碍）已直接占据原框架，增量不可辩护。
- 最终机制锚点：**铜死亡 cuproptosis**。现有 ccRCC 工作仅 39044005（2024 sc+spatial 亚群，无 bulk 多队列 signature）与 37350959（2023 单调控因子 PDHB），未出现"scRNA 亚群→铜死亡程序评分→bulk 多队列 signature→免疫排斥→ICB 验证"完整链条。

## 最终英文题目
*Integrated single-cell and bulk transcriptomics defines a cuproptosis-related immune signature associated with prognosis and immunotherapy response in clear cell renal cell carcinoma*

## 下游必须遵守的框架约束
1. 基因集使用 `data/reference/reference_genes.csv` 中 `anchor_cuproptosis`（12 个）作为机制核心，配合 `tam_m2`、`cd8_exhaustion`、`treg`、`caf` 及各细胞 marker；乳酸化相关类别仅作背景，不作为主线。
2. **表述方向由数据决定**：ccRCC 中 FDX1/DLAT/PDHB 等多为下调/抑癌样，禁止写成"铜死亡单向促瘤"；统一框定为"铜死亡能力/铜稳态-脂酰化状态（copper homeostasis–lipoylation state）与免疫浸润、排斥及治疗响应的关联"。
3. 分析中区分两类基因：铜转运/稳态（SLC31A1、ATP7A、ATP7B、ATOX1）与脂酰化 TCA 死亡执行（FDX1、LIAS、LIPT1、DLAT、DLD、DLST、PDHA1、PDHB）。
4. 制图与可复现标准统一遵循 `docs/analysis_conventions.md`；随机种子 20261224。
5. 数据集与设计书 §3 完全一致，无需更换；仅机制评分与解释从乳酸化改为铜死亡。
