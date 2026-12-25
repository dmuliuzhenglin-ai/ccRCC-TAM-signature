# ccRCC 铜死亡–免疫抑制 signature · 结果汇总（基于实际落盘数据）

- 工作目录：`D:\KIRC_IJMS`
- 汇总日期：2026-12-24
- 全局种子：20261224；R 4.4.3
- 重要说明：原 `study_protocol.md` 锚点为"乳酸化"，但实际建模后 **13 基因 signature 由铜死亡程序主导（6/13）**，故文章实际定位调整为"**铜死亡关联的免疫抑制 TAM 预后 signature**"。乳酸化机器基因未进入最终 signature，仅在 scRNA 程序评分层面保留。

---

## 1. 最终 signature（13 基因，固定多因素 Cox 系数）

| 类别 | 基因 |
|---|---|
| 铜死亡核心（6） | FDX1、DLAT、DLD、DLST、SLC31A1、ATP7B |
| 免疫抑制 TAM（7） | C1QA、C1QB、MRC1（CD206）、VSIG4、MARCO、LGMN、IL2RA（CD25） |

风险评分 = Σ(固定系数 × 队列内基因 z-score)。系数有正有负（多因素 Cox 校正后），完整系数见 `results/tables/bulk_signature_coef.csv`。

候选路径：scRNA 池 242 基因 → 与 TCGA bulk 证据（DEG/铜死亡/免疫程序）及单因素 Cox universe 交集后 **39 候选** → 单因素 Cox p<0.05 得 19 → LASSO（lambda.min）选 13 → 多因素 Cox 固定系数。

---

## 2. scRNA 机制结果（GSE269826，107,702 细胞；巨噬 4,142 个）

- 巨噬 Harmony 校正后分 **11 亚群**，其中 6 个为免疫抑制 TAM（cluster 0/1/3/4/7/9），5 个为炎症/resident（2/5/6/8/10）。
- 巨噬程序评分中位数（ccRCC vs N）：
  - TAM-M2 **0.344 vs 0.243**；铜死亡 **0.0193 vs 0**；双硫死亡 0.167 vs 0.134；乳酸糖酵解 0.164 vs 0.130；衰老 SASP 0.110 vs 0.103。
- 抑制 TAM 在 ccRCC 中高度富集：cluster 4 = 92.2%、9 = 90.2%、7 = 89.8%、1 = 77.9%。
- CellChat：ccRCC **570 条交互 / 总强度 0.817**，正常 286 条 / 0.275；ccRCC 通讯网络显著更密。
- monocle3 拟时序（3,978 可达）：抑制 TAM 位于高 pseudotime（cluster 1 中位 25.2、4 23.9、0 22.7、7 23.1），炎症/resident 位于低 pseudotime（cluster 6 0.08、2 5.64）。
- 程序–pseudotime Spearman：TAM-M2 **ρ=0.77（p≈0）**；乳酸糖酵解 ρ=−0.237；双硫死亡 ρ=−0.096；**铜死亡 ρ=−0.012（p=0.46，不显著）**。

> 解读：scRNA 强力支持"ccRCC 中存在向 M2 抑制态极化的 TAM 轨迹"，但铜死亡评分本身与拟时序无显著共变，提示铜死亡更像一个**关联/代谢背景信号**而非 TAM 极化的直接驱动——这一措辞需在讨论中谨慎，避免过度因果声明。

---

## 3. TCGA 训练队列内部表现（532 肿瘤，175 OS 事件）

- KM log-rank（高/低风险，中位 cutpoint，各 266 例）：
  - **OS p=4.2×10⁻¹⁴；DSS p=5.3×10⁻¹⁴；PFI p=5.9×10⁻⁹**，全部极显著。
- timeROC AUC：**1 年 0.766、3 年 0.742、5 年 0.743**（CI 下限均 >0.68）。
- 多因素 Cox（校正年龄、性别、分期、分级）：**risk_score HR=1.96（95%CI 1.57–2.45），p=2.3×10⁻⁹**，为独立预后因子；分期 HR 1.58、年龄显著，性别/分级不显著。
- 已构建 nomogram + 校准（1000 次 bootstrap）。

---

## 4. 外部验证

| 队列 | 性质 | n / 事件 | log-rank p | C-index | AUC（1/3/5y） |
|---|---|---|---|---|---|
| **E-MTAB-1980** | ccRCC，独立 Agilent 平台 | 101 / 23 | **0.0050** | **0.688** | **0.826 / 0.707 / 0.682** |
| GSE29609 | ccRCC，Agilent | 39 / 17 | 0.617 | 0.61（bootstrap CI 0.45–0.76） | 0.330 / 0.332 / 0.582 |
| GSE167573 | **TFE3 易位 RCC，非 ccRCC** | 55 / 10 | 0.011 | — | 0.768 / 0.828 / 0.631 |

- **E-MTAB-1980 为主要外部验证，结论稳健**：同公式、队列内 z-score，独立平台成功复现高风险=差 OS。
- GSE29609 点估计 C-index 0.61 方向正确，但事件少、CI 宽，未达显著。文献中该队列在其他 signature 下同样 event-limited（有报道 p=0.27、存在批次效应），可作为次要/支持性队列并在讨论中引用，**不得包装成显著**。
- GSE167573 仅作探索性，明确标注非 ccRCC，不能用于支持 ccRCC 结论。

---

## 5. 免疫微环境、检查点与免疫治疗

- 免疫检查点 vs 风险评分（TCGA 肿瘤，Spearman，全部 p 极小）：
  - **LGALS9 ρ=0.406、CTLA4 0.324、PDCD1 0.286、LAG3 0.286、TIGIT 0.237、KLRC1 0.228、IDO2 0.221**。高风险组检查点普遍高表达，支持免疫抑制/耗竭表型。
- TIDE-like proxy（参考基因集 ssGSEA，**非 TIDE 官方分数**）：Dysfunction ρ=0.165、Exclusion ρ=0.168（弱但显著，p<0.001）；综合 TIDE-like score ρ=0.058（p=0.18，不显著）。
- **Braun CheckMate 025（nivolumab/everolimus）——阴性结果，须如实报告**：
  - 二分类响应 AUC：Benefit 0.518、ORR 0.498（几乎无区分）。
  - PFS Cox：nivolumab HR 1.07（p=0.41）、everolimus HR 1.05（p=0.70）、ALL HR 1.07（p=0.33），均不显著。
  - **结论：本 signature 不能稳定预测 ICB 客观响应或 PFS。**

---

## 6. 强项、局限与文章定位

### 强项
1. TCGA 内部预后信号极强且为独立预后因子；E-MTAB-1980 独立平台成功验证。
2. scRNA 机制链完整：抑制 TAM 亚群、通讯增强、拟时序极化轨迹、检查点高表达相互印证。
3. 全部基于公开数据、脚本可复现、参考基因逐条带 PMID/DOI 可溯源。

### 局限（必须在 Limitations 显式写出）
1. **ICB 响应预测阴性**（Braun AUC≈0.5、PFS 不显著）；文章不应主打"预测免疫治疗响应"，应定位为预后 + 免疫微环境机制研究，ICB 部分作为探索性阴性结果。
2. GSE29609 事件少、未达显著；铜死亡评分与拟时序不显著共变，避免对铜死亡做直接驱动的因果声明。
3. TIDE 为 proxy 非官方分数；药敏仅靶基因表达描述，无 GDSC IC50（oncoPredict/pRRophetic 与本地训练数据缺失）。
4. WGCNA 多个模块与铜死亡评分/临床性状/生存事件显著相关（见 §9），但网络用于解释而非直接筛选；signature 证据主要来自 DEG + Cox。回顾性、无湿实验验证。

### 建议定位与题目
- 定位：**铜死亡关联的免疫抑制 TAM 预后 signature（预后 + 免疫微环境机制）**。
- 参考题目：*Integrated single-cell and bulk transcriptomics identifies a cuproptosis-associated immunosuppressive tumor-associated macrophage signature for prognosis in clear cell renal cell carcinoma*
- 题目中**删除"immunotherapy response"**，与阴性结果保持一致，避免审稿人质疑。

---

## 7. 出版级图（已完成，20 个 PDF + 300 dpi PNG）

脚本 11–15 生成，统一 IJMS 主题（Arial、OI 配色、ragg/cairo 矢量）。

- **Fig1** 研究流程图（15_workflow_figure）：Data→Integrated analysis→Outputs。
- **Fig3（scRNA 巨噬，10 面板，12/13 脚本）**：a UMAP cluster、b 注释、c 条件、d TAM-M2 feature、e 铜死亡 feature、f 程序评分热图、g 拟时序 UMAP、h 拟时序 violin、i CellChat 热图、j CellChat 网络。
- **Fig4（signature 建模，11 脚本）**：a LASSO path、b LASSO CV、c 多因素 Cox 森林、d TCGA KM、e timeROC。
- **Fig5（11 脚本）**：a E-MTAB-1980 外部 KM。
- **Fig6（11 脚本）**：检查点–风险相关。
- **Fig7（14 脚本）**：a hub 肿瘤 vs 正常、b hub 免疫相关热图。

---

## 8. 英文正文（已完成）

`docs/manuscript_draft.md`，IJMS 结构：Title、结构化 Abstract、Keywords、Introduction、Results（2.1–2.11）、Discussion（3.1–3.5）、Materials and Methods（4.1–4.16）、Conclusions。全部统计数字与落盘表一致；阴性结果（ICB、GSE29609、铜死亡–拟时序不共变）如实报告，未包装。

---

## 9. WGCNA 前缀 bug 修复（重要，已处理）

排查发现 `05_signature_build.R` 存在模块名前缀不一致：module-trait 表用 `MEblack`（带 ME），module-membership 表用 `black`（不带），导致 `wgcna$module %in% sig_mods` 静默匹配 0 个基因（即 layers 中 WGCNA_sig_module=0 的真实原因）。

处理决策（不改变已验证 signature）：
- 修复前缀（`sub("^ME","",...)`），正确算出 4,873 个显著模块基因，单独写入 `bulk_wgcna_sig_module_genes.csv` 供报告。
- 将 WGCNA 明确定位为探索性网络/module-trait 分析，不强制喂入 signature 候选；候选交集改为 scRNA 池 ∩ (DEG/铜死亡/免疫) ∩ Cox universe。
- 重跑 05 后经 Compare-Object 验证：13 基因、系数、HR、p 值与修复前**完全一致**，下游无需重跑。

---

## 10. 参考文献与安全核查（已完成）

- 5 条核心引用全部核实 PMID/DOI（JAMA、Nat Rev Urol、JECCR、Cancer Cell、Science），无虚构文献。
- 全项目检索：无 jwt/token/secret/credential/.env 等敏感文件，无硬编码 Bearer/密码；正文无 TODO/占位/占位邮箱。

---

## 11. 待办（下一步）

- [x] 系统补出版级图：20 个 PDF + 300 dpi PNG，全部跑通并目检。
- [x] 英文正文、参考文献核查、打包前安全核查。
- [ ] 期刊：当前按 IJMS（MDPI，用户明确指定）；若最终回避 MDPI，首选非 MDPI 备选 CSBJ。
- [ ] 可选清理：3 个早期重复 PNG + 1 个系数备份表（bulk_signature_coef_backup.csv）+ 临时诊断脚本。
- [ ] 投稿前语言润色与 AI 痕迹人工复核（语法、句式多样化）。
