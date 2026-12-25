# ccRCC（KIRC）选题查新报告：乳酸化锚点 Go/No-GO 判定与备选锚点排序

- 项目：ccRCC 单细胞 + bulk 整合生信研究（设计书 `study_protocol.md`）
- 执行人：选题查新与参考基因集负责人
- 查新日期：2026-12-24（本地时区 UTC+8）
- 检索平台：PubMed / NCBI E-utilities（esearch、esummary、efetch）；未下载任何 GEO/测序数据
- 时间窗：重点 2024-01 至 2026-12，同时回溯奠基性文献（2016–2023）

---

## 1. 检索策略与检索式

下列检索式经 E-utilities 实际执行；MeSH 映射由 PubMed 自动扩展（如 `ccRCC` → "carcinoma, renal cell"[MeSH] 等）。

| 编号 | 检索主题 | E-utilities 检索式（节选） |
|---|---|---|
| Q1 | ccRCC × 乳酸化 | `("renal clear cell carcinoma" OR ccRCC OR KIRC OR "kidney renal clear cell carcinoma") AND (lactylation OR lactyl OR Kla OR "lysine lactylation")` |
| Q2 | ccRCC × 乳酸/糖酵解 × 免疫/巨噬细胞 | `("renal cell carcinoma"[MeSH] OR ccRCC) AND (lactate OR "lactic acid" OR glycolysis) AND (macrophage OR TAM OR M2 OR immune OR microenvironment OR exclusion)` |
| Q3 | ccRCC × 单细胞 × 免疫/排斥 | `("renal cell carcinoma"[MeSH] OR ccRCC) AND ("single-cell" OR scRNA OR spatial) AND (immune OR microenvironment OR exclusion OR TAM OR exhaustion)` |
| Q4 | 乳酸化 × 肿瘤免疫（奠基/泛癌） | `(lactylation OR Kla) AND (macrophage OR M2 OR CD8 OR exhaustion OR TME OR "tumor microenvironment")` |
| Q5 | 乳酸化 × 风险 signature/预后 | `(lactylation OR Kla) AND (signature OR "risk model" OR prognostic OR "immune infiltration")` |
| Q6a | 备选：双硫死亡 × RCC | `disulfidptosis AND ("renal cell carcinoma"[MeSH] OR kidney OR RCC)` |
| Q6b | 备选：APOE+ TAM / POSTN+ CAF niche | `(APOE OR POSTN) AND (macrophage OR TAM OR "cancer-associated fibroblast" OR niche) AND (renal OR RCC OR ccRCC)` |
| Q6c | 备选：细胞衰老 / SASP × RCC | `("cellular senescence"[MeSH] OR senescence OR SASP) AND ("renal cell carcinoma"[MeSH] OR kidney OR ccRCC)` |
| Q6d | 备选：铜死亡 × RCC | `cuproptosis AND ("renal cell carcinoma"[MeSH] OR kidney OR RCC)` |
| Q7–Q9 | 备选锚点单细胞交叉复核 | 衰老/铜死亡/双硫死亡分别 × `single-cell OR scRNA OR spatial OR signature` |
| 复核 | 酶学奠基文献 | p300/EP300、HDAC1/2/3、SIRT1/2/3、KAT5、KAT8、AARS1/AARS2、BRD9/YEATS 与 lactylation/delactylation/reader 组合检索 |

**纳入标准**：ccRCC/KIRC 直接相关；或乳酸化/铜死亡/双硫死亡/衰老机制在肿瘤免疫中的奠基性或综述性文献；题录、摘要可核验。
**排除标准**：与肾脏/肿瘤无关的动脉硬化、糖尿病肾病、心肌纤维化等泛化结果（仅在机制酶学证据必要时保留并注明组织背景）；已撤稿文献仅作记录，不进入证据链。

---

## 2. 纳入文献证据表

> 数据类型标注：**bulk** = 转录组/bulk 队列建模；**sc** = 含单细胞测序；**spatial** = 空间转录组；**实验** = 细胞/动物/蛋白实验验证；**综述**；**数据库/图集**。
> 所有 PMID→DOI 映射经 E-utilities esummary 复核（见 §6）。

### 2.1 乳酸化 × ccRCC：直接相关工作（Go/No-GO 判定核心证据）

| PMID | DOI | 年/期刊 | 标题（缩写） | 数据类型 | 机制 / signature | 与本设计重叠点 |
|---|---|---|---|---|---|---|
| 42625671 | 10.3389/fendo.2026.1883553 | 2026 Front Endocrinol | Integrating single-cell analysis and ML algorithms to explore lactylation-related mechanisms in ccRCC, identifying CDT1 | **sc + bulk**；10 种 ML 算法；体外/体内验证 | 整合 scRNA 与 bulk 转录组；4 种基因集评分；WGCNA + DEG；13 基因乳酸化预后模型；高低危组生存、免疫微环境特征、**免疫治疗响应**；核心基因 CDT1 | **高度重叠**：与设计书 §A（单细胞评分/亚群）+ §B（bulk Cox/ML signature、免疫、ICB 预测）的主线一致 |
| 41817785 | 10.1007/s12672-026-04781-z | 2026 Discov Oncol | A lactylation-related gene signature predicts prognosis and immunotherapy response in ccRCC (ML + multi-omics) | **bulk + sc 选基因**；TCGA-KIRC + E-MTAB-1980；SHC1 实验 | 乳酸化相关基因经 bulk 与 **scRNA-seq** 共同筛选；11 基因 LRGS；独立外部队列验证；高危组 Treg 浸润升高、免疫功能障碍评分升高；药敏分析 | **高度重叠**：题目即"乳酸化基因 signature 预测预后 + 免疫治疗响应"，外部队列与 Treg/免疫障碍分析与本设计 §B5/§B7 一致 |
| 43225223 | 10.3389/fphar.2026.1933233 | 2026 Front Pharmacol | POMHEX/ENO2 inhibition in ccRCC: lactylation, ferroptosis resistance and SLC7A11 | **sc + spatial + bulk**；ML + Cox 筛选预后基因；ENO2 体内外验证 | 整合 scRNA、空间转录组、Kla 基因集与 bulk 队列刻画乳酸化活性；ML 算法 + Cox 筛选 Kla 相关预后基因；H3K9la/H3K18la、铁死亡脂质过氧化/SLC7A11-Akt/mTOR 轴；组织芯片 IHC | **流水线重叠**：sc/spatial/bulk 整合 + ML/Cox 预后基因筛选已被复用；切入点为铁死亡耐药与 ENO2 药理，未做免疫 niche/ICB 响应 |
| 41956427 | 10.1016/j.bcp.2026.117950 | 2026 Biochem Pharmacol | NPTX2 drives ccRCC via cell cycle/EMT/glycolysis-driven histone lactylation | **sc + TCGA + 体外/体内实验** | scRNA 定位 NPTX2 高表达恶性上皮亚群（基因组不稳、糖酵解激活）；CDK2/Cyclin D1/E1、EMT、糖酵解 → H3K18la 等多位点组蛋白乳酸化；TCGA 预后关联 | 部分重叠：sc 亚群定位 + Kla 机制；无免疫 signature、无 ICB 分析 |
| 42556016 | 10.1016/j.compbiolchem.2026.109294 | 2026 Comput Biol Chem | Pan-cancer multi-omics ML defines a lactylation-associated immune-excluded tumor state | **bulk 泛癌**（9712 TCGA + 6 GEO + IMvigor210）；ccRCC 仅 DIA-NN 蛋白组佐证 | 泛癌共识聚类出 CS2 糖酵解-间质-免疫排斥态：M2 富集、CD8 耗竭、HDAC4/NSD3/KDM6B 活性升高、ICI 应答差；SHAP 建模 | 部分重叠：乳酸化 ↔ M2/CD8 耗竭免疫排斥态已被泛癌刻画；ccRCC 层面仅蛋白组佐证，未做单细胞 niche |
| 41406083 | 10.1177/00368504251408094 | 2025 Sci Prog | Lactate metabolism orchestrates immune dysregulation in renal cancer: multi-omics + causal inference | **sc + bulk + spatial**（GSE242299 / GSE102101 / GSE175540）；组织芯片免疫荧光 | 乳酸**代谢**基因（非乳酸化 signature）；RCTD、CellChat；巨噬细胞互作最强；ssGSEA 乳酸化评分；孟德尔随机化锁定 C4A/SERPINA1/CD70/FXYD2/SERPINE1/TUBB6 | 部分重叠：sc + spatial 巨噬细胞通讯与本设计 §A6 接近；但锚点是乳酸代谢而非 Kla 修饰，未构建乳酸化免疫 signature |
| 40413354 | 10.1038/s41435-025-00336-4 | 2025 Genes Immun | NSUN2 facilitates glycolysis and histone lactylation-driven immune evasion in renal carcinoma | **bulk + sc**；117 个预测模型；体外/体内 | NSUN2 维持 NEO1 mRNA 稳定性；MYC/POM121/CD274 轴以**乳酸化依赖**方式上调 PD-L1；敲低 NSUN2 增强 CD8 杀伤 | 部分重叠：Kla → 免疫逃逸 / CD8 杀伤机制已有单细胞 + bulk 研究；但为单基因机制研究，非 signature/niche 设计 |
| 43086736 | 10.1186/s12885-026-17141-5 | 2026 BMC Cancer | Lactylation-related prognostic signature, CCNA2 in ccRCC | **bulk** TCGA + E-MTAB-1980；CCNA2 细胞实验 | 45 差异 LRG；15 基因预后模型；高危组免疫抑制、索拉非尼耐药/舒尼替尼敏感；CCNA2 敲低降乳酸化，外源性乳酸钠可逆转 | 纯 bulk 风险模型（按设计书规则不单独判撞车）；机制靶点 CCNA2 已被实验验证 |
| 39035489 | 10.1016/j.heliyon.2024.e33554 | 2024 Heliyon | Histone lactylation-related genes correlate with CAF molecular patterns in ccRCC | **bulk 多组学**；TIMP1 枢纽 | Kla 基因与 CAF 功能/分子标志相关，临床预后关联 | bulk + CAF 关联；无单细胞 niche 定位 |
| 39695839 | 10.1186/s40001-024-02200-z | 2024 Eur J Med Res | Comprehensive analysis of lysine lactylation in ccRCC | **实验**（12 例/6 患者；LC-MS/MS） | 239 个 Kla 蛋白、441 个位点；富集糖酵解、丙酮酸/脂肪酸代谢、TCA 等 | 提供 ccRCC 乳酸化蛋白组背景；无 signature/免疫分析 |
| 37638005 | 10.3389/fimmu.2023.1225023 | 2023 Front Immunol | m6A and lactylation modification-related genes in ccRCC prognosis/TME | **bulk**；HIBCH 实验 | 100 交叉基因；两亚型；11 基因风险模型；高危免疫评分/TMB/MSI 升高 | 纯 bulk 修饰基因风险模型 |
| 35637958 | 10.7150/ijbs.73398 | 2022 Int J Biol Sci | Inactive VHL-triggered histone lactylation ↔ PDGFRβ feedback loop in ccRCC | **实验 + 临床组织** | 失活 VHL 触发组蛋白乳酸化，激活 PDGFRβ 转录；PDGFRβ 信号反向促进乳酸化，形成正反馈；联合抑制 Kla + PDGFRβ 增效 | 机制奠基：VHL → 乳酸化链条在 ccRCC 已被实验建立；与本设计 §1 逻辑链同源 |
| 41371433 | 10.1016/j.canlet.2025.218209 | 2026 Cancer Lett | Lactic acid promotes MDSC-like phenotype via HIF1α in RCC | TCGA + **sc** + 体外 + 3D 共培养 | MCT4（SLC16A3）/CD14 与生存相关；单核细胞摄取乳酸 → HIF1α 稳定 → MDSC 样、HLA-DR 低、检查点/LOX-1/S100A8-9 升高；MCT 抑制可逆转 | 乳酸-髓系免疫抑制轴已有 sc + 共培养证据；非 Kla signature |
| 38463768 | 10.1016/j.heliyon.2024.e27465 | 2024 Heliyon | Pan-cancer multi-omics of lactylation genes and TME | **bulk 泛癌** | ssGSEA Kla 评分；CREBBP/EP300 突变率；KIRC 中高 Kla 评分对应冷 TME、CD8/γδT/NKT/NK 浸润低、免疫治疗差 | 泛癌背景；KIRC 方向为保护性/冷 TME，与假设方向需谨慎核对 |
| 37972232 | 10.1002/tox.24040 | 2024 Environ Toxicol | Prognostic impact of lactylation-associated gene modifications in ccRCC | **bulk TCGA**；风险模型 | 328 LRG → 31 DEG → 风险模型；TIDE/MSI 分析 | **已撤稿**（撤稿说明 PMID 40346995，DOI 10.1002/tox.24530）；不纳入证据链，仅记录 |
| 42201572 | 10.1007/s12672-026-05303-7 | 2026 Discov Oncol | Metabolic heterogeneity and histone lactylation in ccRCC | 综述 | Warburg 效应、代谢异质性与组蛋白乳酸化；HIF-2α 抑制剂/代谢酶/表观调节剂联合免疫治疗 | 背景综述 |
| 42577323 | 10.3389/fcell.2026.1836185 | 2026 Front Cell Dev Biol | Lactylation in kidney diseases: review | 综述 | 肾脏疾病 Kla 调控机制与治疗前景 | 背景综述 |
| 41768991 | 10.3389/fcell.2026.1764134 | 2026 Front Cell Dev Biol | Lactylation in urological malignancies | 综述 | 泌尿系肿瘤 Kla 机制、免疫逃逸、耐药 | 背景综述 |

### 2.2 乳酸化酶学/靶基因（参考基因集出处，机制核验通过）

| PMID | DOI | 年/期刊 | 角色 | 关键结论 |
|---|---|---|---|---|
| 31645732 | 10.1038/s41586-019-1678-1 | 2019 Nature | 奠基 / writer | 首次报道组蛋白赖氨酸乳酸化；p300 催化 Kla；糖酵解-乳酸-Kla 转录轴；巨噬细胞极化背景 |
| 39351192 | 10.1016/j.isci.2024.110911 | 2024 iScience | eraser | SIRT1/SIRT3 为稳健赖氨酸 delactylase；PKM2 为 Kla 底物；并提及 p300、HDAC1/3 |
| 37720100 | 10.1016/j.isci.2023.107757 | 2023 iScience | eraser | SIRT3 对 H4K16la 活性高于其他 sirtuin；文中综述 HDAC1-3 为稳健 Kla eraser |
| 41792243 | 10.1038/s41418-026-01698-6 | 2026 Cell Death Differ | reader | BRD9 溴结构域经保守乙酰赖氨酸口袋识别 H3K18la（NMR/生物物理验证），招募 ncBAF；本参考集内唯一经核验的 Kla reader |
| 42727263 | 10.1016/j.molimm.2026.08.014 | 2026 Mol Immunol | eraser（HDAC1 情境） | HDAC1 介导组蛋白 delactylation 调控启动子转录 |
| 39950833 | 10.1002/advs.202413121 | 2025 Adv Sci | eraser（HDAC2 情境） | HDAC2 介导 METTL3 delactylation |
| 41736683 | 10.1002/advs.202522996 | 2026 Adv Sci | eraser（HDAC3 情境） | SATB2 招募 HDAC3 执行 H3K9 delactylation |
| 41952148 | 10.1186/s12935-026-04288-1 | 2026 Cancer Cell Int | writer（AARS1） | AARS1 为新型非组蛋白 lactyltransferase；失活突变体不能回补功能 |
| 43056280 | 10.1073/pnas.2627324123 | 2026 PNAS | writer（KAT5 情境） | 乳酸富集肿瘤 KAT5-HIF1α 轴调控缺氧通路 |
| 42053209 | 10.1111/bph.70478 | 2026 Br J Pharmacol | writer（KAT8/MOF 情境） | MOF 介导 H4K16 乳酸化；情境依赖 |
| 42806865 | 10.1002/advs.78046 | 2026 Adv Sci | writer/eraser（AARS2-SIRT5 情境） | AARS2-SIRT5 驱动 DLD K445 乳酸化（胶质瘤干细胞；情境依赖） |
| 42819705 | 10.34133/research.1447 | 2026 Research | eraser（SIRT2 情境） | Sirt2 介导 delactylation 限制血脊髓屏障重建；sirtuin Kla 活性弱且情境依赖 |
| 42381569 | 10.1080/15548627.2026.2694660 | 2026 Autophagy | ccRCC 靶基因 | AARS2 介导 ULK1 乳酸化，促进自噬依赖的 ccRCC 进展 |
| 40769364 | 10.1016/j.ijbiomac.2025.146571 | 2025 Int J Biol Macromol | ccRCC 靶基因 | KAT8 介导 MDH2 乳酸化增强肾功能应激抵抗 |
| 42009890 | 10.1038/s41598-026-46158-w | 2026 Sci Rep | ccRCC 靶基因 | LDHA 驱动 ACAA2 K270 乳酸化，重编程脂肪酸代谢 |
| 41857011 | 10.1038/s41420-026-03013-1 | 2026 Cell Death Discov | ccRCC 靶基因 | FUT8 重编程糖酵解促进 PKM2 乳酸化驱动 ccRCC |
| 43015268 | 10.1038/s41419-026-09204-z | 2026 Cell Death Dis | RCC 靶基因 | YAP delactylation 增强治疗耐药 |
| 43179458 | 10.1007/s12032-026-03586-y | 2026 Med Oncol | 综述（TAM） | 乳酸-乳酸化轴调控 TAM 向促瘤 M2 样极化 |

### 2.3 备选锚点查新

#### 锚点① 双硫死亡（disulfidptosis）

| PMID | DOI | 年/期刊 | 数据类型 | 与本设计重叠点 |
|---|---|---|---|---|
| 36747082 | 10.1038/s41556-023-01091-2 | 2023 Nat Cell Biol | 奠基 | 双硫死亡定义：SLC7A11 高表达细胞在葡萄糖饥饿下异常二硫化物累积、肌动蛋白骨架崩塌；WAVE 复合体/Rac 调控 |
| 38292868 | 10.3389/fimmu.2024.1288240 | 2024 Front Immunol | **sc**（7 例 41,784 细胞）+ 公共队列 | NMF 评估 24 个调控因子；Monocle 拟时序、CellChat、SCENIC、scMetabolism；成纤维/巨噬/单核/T/B 分亚群；DSTN+CD4T 亚群具预后与免疫意义 |
| 41985321 | 10.1016/j.tranon.2026.102765 | 2026 Transl Oncol | **spatial + sc**（6 切片 + 4 sc 队列）+ TCGA/KIRP 外部 | 空间定位双硫死亡评分；RCTD 去卷积、CytoTRACE；Epi_C5 亚群；PDLIM1 预后候选并体外验证 |
| 42845728 | 10.3389/fmolb.2026.1912537 | 2026 Front Mol Biosci | bulk（TCGA/E-MTAB-1980/GSE73731）+ IMmotion150 | 氧化应激-双硫死亡整合；4 基因评分；IMmotion150 临床获益关联有限，判别力中等 |
| 40263130 | 10.1007/s12672-025-01994-6 | 2025 Discov Oncol | bulk | 23 DAG 聚类 + 11 基因风险评分 + 列线图；免疫浸润/药敏 |
| 38671348 | 10.1186/s12864-024-10307-0 | 2024 BMC Genomics | bulk + CheckMate 队列 | 双硫死亡亚型 + DR 评分；TIDE、检查点、CheckMate 免疫治疗应答分析 |

#### 锚点② 免疫排斥 niche（APOE+ TAM / POSTN+ CAF）

| PMID | DOI | 年/期刊 | 数据类型 | 与本设计重叠点 |
|---|---|---|---|---|
| 42566529 | 10.1126/sciadv.aed0733 | 2026 Sci Adv | **sc + spatial** + 体内 | 定义 POSTN+ CAF 交织 APOE+ TAM 的瘤周免疫屏障 niche；排斥 CD8；TGF-β1/SMAD 轴；阻断 POSTN 可恢复 CD8 浸润并协同 ICB |
| 41579565 | 10.1016/j.tranon.2026.102682 | 2026 Transl Oncol | **8 sc + 2 spatial + bulk** 队列 | 7 个成纤维亚群；POSTN+ CAF 与 CCL3+ 巨噬细胞侵袭前沿共定位，缺氧纤维化 niche 排斥 CD8；CellChat/NicheNet/SpaGene；TCGA-KIRC + ICB 队列 |
| 40303328 | 10.7150/thno.109097 | 2025 Theranostics | 13 个 sc 区域 + 230 例 ICB 真实世界队列 + 多重免疫荧光 | ICB 耐药 ccRCC 中 APOE+ 巨噬富集；比例高 → 预后差/应答差；SPP1 介导极化 |
| 42481778 | 10.1038/s41698-026-01615-7 | 2026 NPJ Precis Oncol | **sc + spatial** | TAM_APOE–ccRCC_CXCL14–内皮多细胞程序（MCP）驱动 ICB 耐药；空间共定位预测生存/耐药；CXCR4 + PD-1 双阻断可逆转 |
| 42167395 | 10.1016/j.canlet.2026.218605 | 2026 Cancer Lett | 机制实验 | APOE 介导巨噬细胞免疫代谢重编程、向肿瘤细胞脂质递送 |

#### 锚点③ 细胞衰老 / SASP

| PMID | DOI | 年/期刊 | 数据类型 | 与本设计重叠点 |
|---|---|---|---|---|
| 37503331 | 10.3389/fimmu.2023.1199002 | 2023 Front Immunol | **sc + bulk** | 三条衰老通路比较恶性/非恶性表型；分子亚型 + 风险模型；DUSP1 实验验证 |
| 38605343 | 10.1186/s12885-024-12234-5 | 2024 BMC Cancer | bulk（ICGC/GSE29609）+ **sc** | 衰老-代谢 SeMRM 风险评分；PTGER4 靶点 |
| 41770477 | 10.1007/s12672-026-04674-1 | 2026 Discov Oncol | **sc**（GSE222703/GSE210042）+ bulk（TCGA-KIRC/E-MTAB-1980/CPTAC） | SASP 跨细胞类型评分；共识聚类；RSF 风险评分；列线图；免疫浸润分析 |
| 41811638 | 10.1007/s12672-026-04484-5 | 2026 Discov Oncol | bulk + **sc/spatial** | 117 种 ML 组合；9 基因 SRGM；EIF4EBP1 单细胞/空间/轨迹分析 + 细胞实验 |
| 41476960 | 10.3389/fimmu.2025.1727099 | 2025 Front Immunol | **sc 衍生** + 10 种 ML | 9 基因 SRSM；高危 Treg 浸润、免疫抑制 TME；NME2 体外验证 |
| 41999263 | 10.1096/fj.202503291RR | 2026 FASEB J | 多组学 + **sc + spatial** | FLT1 上皮-内皮串扰；衰老抑制免疫微环境；IF/RT-qPCR 验证 |
| 43013560 | 10.1371/journal.pone.0362133 | 2026 PLoS One | **sc + bulk** | ferro-aging 特征与免疫异质性；LOX 功能验证 |
| 41469142 | 10.1136/jitc-2025-011477 | 2025 J Immunother Cancer | 机制实验（肾癌） | MAVS/CMTM6 偶联线粒体稳态与免疫原性衰老，CCL3 招募 T 细胞 |

#### 锚点④ 铜死亡（cuproptosis）

| PMID | DOI | 年/期刊 | 数据类型 | 与本设计重叠点 |
|---|---|---|---|---|
| 35298263 | 10.1126/science.abf0529 | 2022 Science | 奠基 | 铜直接结合脂酰化 TCA 组分 → 蛋白聚集、Fe-S 簇蛋白丢失；铜死亡定义与核心分子 |
| 39044005 | 10.1007/s12672-024-01162-2 | 2024 Discov Oncol | **sc + spatial** | 跨分期 scRNA 刻画 CRG 表达；空间定位 HILPDA+ 缺氧易损亚群；HAVCR2-LGALS9/C3-C3AR1/HLA-CD8A 等互作；未构建 bulk 多队列预后 signature |
| 37350959 | 10.3389/fimmu.2023.1132661 | 2023 Front Immunol | **sc + bulk** | 单一铜死亡调控因子 PDHB；生存/通路/免疫浸润；TMA 与功能实验 |
| 37928426 | 10.7150/jca.88467 | 2023 J Cancer | bulk | 铜死亡相关免疫检查点基因（CD276/HLA-E/LGALS9/TNFRSF18）风险 signature；ICGC/GSE22541 外部验证 |
| 39206152 | 10.3389/fonc.2024.1409620 | 2024 Front Oncol | bulk 泛癌 + KIRC 聚焦 | CRG 评分预后；FDX1 表达与 Elesclomol 诱导铜死亡验证（Caki-1） |
| 37503721 | 10.24920/004223 | 2023 Chin Med Sci J | bulk | 4 基因铜死亡风险模型；预后与免疫治疗药物响应 |
| 37938155 | 10.18632/aging.205181 | 2023 Aging | bulk 多数据库 + 组织/细胞验证 | DLAT 低表达 → 预后差、免疫浸润与抑制性检查点高、TIDE 高 |
| 42111498 | 10.1155/humu/6111105 | 2026 Hum Mutat | bulk（TCGA/CPTAC）+ 体外/体内 | 铜死亡-糖酵解 10 基因评分；AURKA 靶点；免疫浸润/治疗响应 |

### 2.4 数据库 / 图集 / 背景

| PMID | DOI | 用途 |
|---|---|---|
| 36300619 | 10.1093/nar/gkac947 | CellMarker 2.0（人/鼠单细胞标志基因手工 curated） |
| 30289549 | 10.1093/nar/gky900 | CellMarker 原始版本 |
| 30951143 | 10.1093/database/baz046 | PanglaoDB 单细胞标志数据库 |
| 26795250 | 10.1016/j.immuni.2015.12.006 | ImmuneSigDB 免疫信号谱 compendium |
| 34099557 | 10.1073/pnas.2103240118 | RCC scRNA 图集（PNAS 2021，含良性/恶性肾上皮与 TME） |
| 40147702 | 10.1016/j.semcancer.2025.03.006 | Warburg 效应/肿瘤代谢-表观遗传通讯综述 |
| 35746551 | 10.3390/vaccines10060943 | TREM2+ TAM 综述 |

---

## 3. Go / No-Go 判定

### 3.1 判定规则（依设计书 §2、§7）

- 纯 **bulk** 乳酸化风险模型已存在，**不自动判撞车**；
- 仅当 **"ccRCC 单细胞乳酸化 + 免疫 signature"** 已被发表，才判定乳酸化锚点撞车；
- 差异化卖点为：单细胞 + bulk 整合，乳酸化驱动免疫抑制/排斥 niche（VHL → HIF2A → 糖酵解 → 乳酸 → 乳酸化 → TAM M2 / CD8 耗竭）。

### 3.2 判定结论：**NO-GO（原乳酸化框架不建议继续）**

触发撞车条件的证据：

1. **PMID 42625671（2026）**：已明确整合 scRNA 与 bulk 转录组，完成乳酸化基因集评分、WGCNA/DEG、13 基因 ML 预后模型，并分层生存结局、免疫微环境特征与**免疫治疗响应**，核心基因 CDT1 体外/体内验证。与设计书 §A4/§B2/§B5/§B7 的主线高度重合。
2. **PMID 41817785（2026）**：乳酸化相关基因经 **bulk 与 scRNA-seq 共同筛选**，构建 11 基因 LRGS，TCGA + E-MTAB-1980 外部验证，高危组 Treg 浸润与免疫功能障碍评分升高，并分析药敏；题目即"预测预后与免疫治疗响应"。与本设计的队列选择、外部验证、免疫/药敏分析几乎一一对应。

周边佐证（非独立撞车，但压缩剩余空间）：第三条 sc/spatial/bulk + ML/Cox 的 Kla 预后基因流水线（43225223，铁死亡/ENO2 方向）、泛癌乳酸化免疫排斥态（42556016）、RCC sc+spatial 乳酸-巨噬细胞通讯（41406083）、Kla 依赖的 PD-L1 免疫逃逸 + CD8 杀伤（40413354）、乳酸-MCT4 髓系抑制（41371433）、sc 定位的糖酵解-组蛋白 Kla 上皮亚群（41956427）均已发表。

**因此**：若仍以"乳酸化相关免疫 signature + 单细胞/bulk 整合 + 预后与 ICB 响应预测"为主框架，审稿人可直接引用上述两篇 2026 年文献指认增量不足；原设计书 §2 首选题目不再具备可辩护的新颖性。

### 3.3 乳酸化方向尚未被覆盖的窄缝（仅供 salvage，不作为主框架推荐）

- 特定 niche 内（如 TAM 脂滴/脂质代谢、CAF 或内皮）的乳酸化位点定位，且不构建免疫预后 signature；
- 乳酸化 × 其他死亡程序（铁死亡/铜死亡）交叉轴；
- 组蛋白 Kla 位点（H3K18la/H3K27la 等）在 ccRCC 各细胞类型的空间分辨率图谱。
- 注意：即使走窄缝，仍需在引言/讨论中正面引用并区分 42625671、41817785、40413354、41406083。

---

## 4. 备选锚点排序与理由

| 排名 | 锚点 | bulk signature 拥挤度 | sc/spatial 整合工作 | 与本设计（sc 注释 → 程序评分 → bulk LASSO/Cox → 外部队列 → 免疫/药敏 → ICB 验证）的重合度 | 剩余空间判断 |
|---|---|---|---|---|---|
| **1** | **铜死亡 cuproptosis** | 多为单基因/lncRNA/检查点签名（37928426、37503721、39206152、37938155、42111498） | 仅 39044005（2024，sc+spatial，HILPDA+ 亚群刻画，无 bulk 多队列 signature）、37350959（2023，单一调控因子 PDHB） | **未定位到**"scRNA + bulk 整合的铜死亡相关免疫排斥 signature，多外部 bulk 队列 + ICB 队列验证"的完整同类工作 | 相对最宽松；单细胞层面覆盖窄，bulk 签名尚未与高分辨率 niche 机制耦合 |
| **2** | 双硫死亡 disulfidptosis | 一批 lncRNA/基因 bulk 签名（40263130、38671348 等） | 38292868（2024 sc + CellChat/SCENIC/代谢）、41985321（2026 spatial + 4 sc 队列 + 外部）、42845728（bulk + IMmotion150） | 两篇 sc 级先行工作已覆盖调控因子模式与空间定位；免疫排斥 niche（TAM/CAF 串扰）不是其焦点 | 中等偏紧；2026 年已有空间+单细胞图谱，窗口收窄中 |
| **3** | 细胞衰老 / SASP | 41811638、38605343 等 | 37503331（sc+bulk）、41770477（sc+bulk 三队列 RSF 模型）、41476960（sc 衍生 9 基因 + Treg）、41999263（sc+spatial） | 与本设计流水线**最接近**：已有 sc+bulk 衰老风险模型 + 免疫/Treg 刻画；期刊层级偏低但方法学重复度高 | 偏紧；SASP 驱动的免疫排斥 niche 高分辨率图谱尚有少量空间 |
| **4** | APOE+ TAM / POSTN+ CAF niche | — | 42566529（Sci Adv）、41579565（8 sc+2 spatial+bulk）、40303328（13 sc 区域 + 230 例 ICB）、42481778（sc+spatial MCP） | **直接撞车**：目标 niche 细胞组成、空间共定位、配受体串扰、ICB 耐药与体内阻断均已发表，且刊于高 tier 期刊 | 不建议作为锚点 |

### 4.1 排序理由

1. **铜死亡排第一**：铜死亡在 ccRCC 的已发表工作以 bulk 预后签名、单基因机制（FDX1/DLAT/PDHB/ATP7B 等）和材料-纳米治疗为主；单细胞/空间层面只有一篇 2024 年亚群刻画和一篇 2023 年单调控因子整合分析，尚未出现与本设计同构的"scRNA 亚群 → 铜死亡程序评分 → bulk 多队列 signature → 免疫浸润/排斥 → ICB 响应"完整链条。可复用设计书 §3 全部数据集（GSE269826/GSE159115/GSE207493、TCGA-KIRC、E-MTAB-1980、GSE29609、GSE167573、Braun nivolumab 队列）。
2. **双硫死亡第二**：sc 与空间各已有一篇先行工作， bulk 签名多为 lncRNA；剩余角度应避开"调控因子模式/肌动蛋白骨架"，转向免疫 niche 串扰，但需在论文中明确区分 38292868 与 41985321。
3. **衰老/SASP 第三**：方法学上与本设计重合度最高（sc+bulk RSF/ML 风险模型 + Treg/免疫抑制），虽期刊层级较低，但直接同类风险大；仅当以"SASP 基质 niche（衰老 CAF/内皮 × TAM）"而非衰老预后 signature 切入时才有增量。
4. **APOE/POSTN niche 第四（不建议）**：核心生物学结论已被高 tier 论文占据，继续做 signature 层面工作缺乏辩护空间。

### 4.2 铜死亡方向的必要风险提示

- 已发表 ccRCC 铜死亡基因多呈**低表达/肿瘤抑制样**（FDX1、DLAT、PDHB 等），命题不宜写成"铜死亡促进肿瘤"；应框定为**铜死亡能力 / 铜代谢状态（copper homeostasis–lipoylation state）与免疫浸润、排斥及治疗响应的关联**，方向由数据决定。
- 2026 年铜死亡机制论文（FDX1 泛素化、ATP7B 降解、FDX1/DLAT 轴等）在累积，新颖性窗口可能在 12–18 个月内关闭；signature 构建需尽快推进。
- 铜死亡核心基因集以 Tsvetkov 2022 Science（35298263）为准，见参考基因集 `anchor_cuproptosis` 类别；分析时应区分"铜代谢/转运基因"与"脂酰化 TCA 死亡执行基因"。

---

## 5. 最终建议题目与机制锚点

### 5.1 推荐主锚点：铜死亡（cuproptosis）

**建议英文题目（首选）**

> *Integrated single-cell and bulk transcriptomics defines a cuproptosis-related immune signature associated with prognosis and immunotherapy response in clear cell renal cell carcinoma*

**机制锚点（可辩护的科学链条）**

- VHL 失活 → HIF 驱动代谢重编程 → 线粒体呼吸/脂酰化 TCA 与铜稳态紊乱；
- 铜死亡能力状态在肿瘤上皮、TAM、CAF、耗竭 CD8 等亚群间的异质性分布；
- 铜死亡相关程序与免疫浸润/排斥（TAM M2、CD8 耗竭、Treg、CAF）的耦合；
- 跨 bulk 队列稳定的预后 signature，并在 ICB 队列验证响应/生存关联。

**分析路线沿用设计书 §4**：scRNA 注释与铜死亡程序评分 → 免疫抑制亚群再分群 → CellChat/拟时序 → bulk WGCNA 与单细胞候选池取交集 → 单因素 Cox + LASSO + 多因素 Cox → KM/timeROC/列线图 → 外部队列 → CIBERSORT/ssGSEA/ESTIMATE/TIDE → oncoPredict 药敏 → ICB 队列验证 → hub 基因多维佐证。

### 5.2 备选题目（衰老/SASP，次选）

> *Integrated single-cell and bulk transcriptomics characterizes a senescence/SASP-related immune signature predicting prognosis and immunotherapy response in clear cell renal cell carcinoma*

切入时必须避开 41770477、41476960 的衰老预后模型主线，聚焦 SASP 基质 niche 串扰。

### 5.3 不建议保留的题目

- 设计书 §2 首选乳酸化题目（*Integrated single-cell and bulk transcriptomics identifies a lactylation-related immune signature...*）：与 42625671、41817785 直接重合，不建议投稿时使用。

---

## 6. 参考文献与基因出处验证说明

### 6.1 验证方式

1. **PMID→DOI 映射**：全部题录经 NCBI E-utilities `esummary.fcgi` 返回，核对 `articleids[idtype=doi]` 与期刊、年份、标题；映射不一致的条目已更正。
2. **DOI 可解析性**：对 `https://doi.org/<DOI>` 发起请求（Python urllib，浏览器 UA）记录 HTTP 状态：
   - **200**：出版商页面正常解析；
   - **403 / 504**：出版商反爬或网关超时（Wiley/AAAS/PNAS/Frontiers/Oxford 等对数据中心 IP 常见），DOI 字符串本身以 E-utilities 记录为准，视为有效；
   - **404**：初检发现 1 条（PMID 42053209），原推断 DOI `10.1038/s41416-026-70478` 错误，经 eutils 更正为 **`10.1111/bph.70478`**（Br J Pharmacol），更正后不再 404（403 为 Wiley 反爬）。
3. **摘要/结论核验**：撞车敏感文献经 `efetch.fcgi` 拉取摘要，人工判定数据类型、所用队列、是否含单细胞、是否构建 signature、是否分析免疫治疗响应；未仅凭标题判定。
4. **撤稿记录**：PMID 37972232 已被撤稿（撤稿说明 PMID 40346995），不进入任何证据链与基因集出处。

### 6.2 参考基因集交付

- 目录：`D:\KIRC_IJMS\data\reference\`
  - `reference_genes.csv`（列：gene, category, role, source_PMID, source_DOI, evidence_note）
  - `reference_genes.gmt`（按类别分组的 GMT）
  - `reference_genes.gmx`（gene ↔ set 长表）
- 类别覆盖：kla_writer / kla_eraser / kla_reader / kla_target_ccRCC / lactate_glycolysis / tam_m2 / cd8_exhaustion / treg / caf / marker_epithelial_tumor / marker_T_NK / marker_myeloid / marker_B_plasma / marker_endothelial / marker_mast / anchor_cuproptosis / anchor_disulfidptosis / anchor_senescence_sasp。
- 出处规则：每个基因至少对应 1 个已核验 PMID/DOI；无可靠出处的基因已剔除；数据库类标志基因来源标注 CellMarker 2.0（36300619）/ CellMarker（30289549）/ PanglaoDB（30951143）/ ImmuneSigDB（26795250）/ RCC 图集（34099557）。
- 注：reader 类别仅保留经结构/生物物理验证的 BRD9（41792243）；未发现可核验的其他乳酸化赖氨酸 reader，未臆造收录。
