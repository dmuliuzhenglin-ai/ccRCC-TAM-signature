# ccRCC 单细胞+bulk 整合研究 · 执行设计书

- 课题负责人：刘政霖（LZL）
- 目标期刊：International Journal of Molecular Sciences（IJMS；MDPI；2025 IF 5.6，JCR Q1，CiteScore 10，PubMed/MEDLINE 收录）
- 工作目录：`D:\KIRC_IJMS`
- 创建日期：2026-12-24

> 注意：IJMS 为 MDPI 旗下。用户此前有"排斥 MDPI"偏好，本次明确点名 IJMS 并授权全部操作，故按 IJMS 执行；同时准备非 MDPI 备选刊（见文末）。

## 1. 科学问题与假设

肾透明细胞癌（ccRCC）以 VHL 失活、HIF 驱动的糖酵解/乳酸堆积为核心代谢特征，同时是高度免疫浸润、却常呈"免疫排斥/免疫抑制"的肿瘤。乳酸化（lactylation，Kla）是依赖乳酸的新型组蛋白/蛋白翻译后修饰，2019 年首次报道，2023–2026 成为机制热点，可直接重编程巨噬细胞极化、肿瘤免疫与基因表达。

**核心假设**：ccRCC 高糖酵解产生的乳酸驱动关键细胞（肿瘤细胞、肿瘤相关巨噬细胞 TAM、CAF、耗竭 CD8 T）的乳酸化程序，塑造免疫抑制/排斥 niche；据此构建的乳酸化相关免疫 signature 可稳定预测预后与免疫治疗响应。

**生物学逻辑链**：VHL 缺失 → HIF2A 稳定 → 糖酵解/Warburg ↑ → 乳酸 ↑ → 蛋白/组蛋白乳酸化 → 免疫抑制基因程序与 TAM M2/CD8 耗竭 → 进展与免疫治疗耐药。

## 2. 暂定题目（英文，可在查新后微调）

- 首选：*Integrated single-cell and bulk transcriptomics identifies a lactylation-related immune signature predicting prognosis and immunotherapy response in clear cell renal cell carcinoma*
- 备选机制锚点（若查新撞车则切换）：① 双硫死亡 disulfidptosis；② 免疫排斥 niche（APOE+ TAM / POSTN+ CAF）；③ 细胞衰老/SASP；④ 铜死亡 cuproptosis。

## 3. 数据集清单（编号已通过 GEO/eutils 核实）

### 3.1 单细胞（发现 + 独立验证）
| 数据集 | 样本 | 用途 | 备注 |
|---|---|---|---|
| GSE269826 | n=79 | 主力发现队列 | 2024 新，ccRCC 转录失调/异质性/细胞状态，样本量大 |
| GSE159115 | n=14 | 正常对照 + 独立验证 | 含良性肾与肿瘤，~3 万细胞，经典 RCC atlas（PNAS 2021） |
| GSE207493（可选） | n=38 | 第二验证 | scRNA+scATAC 整合 |

### 3.2 Bulk 队列
| 队列 | 样本 | 用途 |
|---|---|---|
| TCGA-KIRC | ~530 例（肿瘤+正常） | 训练队列，UCSC Xena 下载（表达+临床+生存） |
| E-MTAB-1980 | ~101 例 | 外部验证（ArrayExpress/Expression Atlas） |
| GSE29609 | 39 例 | 外部验证 |
| GSE167573 | 较大 | 外部验证（备选） |

### 3.3 免疫治疗验证
- Braun et al. 2020 Nat Med（CheckMate 025，ccRCC，nivolumab）公开表达+响应数据，用于 signature 预测免疫治疗响应；可辅以 IMmotion 系列。
- 若获取受限，改用 GSE210042（ccRCC 免疫治疗响应 scRNA 配套）或可公开下载的免疫治疗 bulk 集。

### 3.4 参考基因集
- 乳酸化调控基因：文献+已发表 Kla 相关基因集（含组蛋白乳酸化 writer/reader/eraser 及已验证靶基因），需逐条标注文献出处，禁止编造。
- 免疫标志：ImmuneSigDB、TAM/M2、CD8 耗竭、Treg、CAF 标志；细胞类型注释参考 CellMarker/PanglaoDB。

## 4. 分析路线图

### A. 单细胞（R/Seurat 为主，Python/scanpy 辅助）
1. 数据载入与 QC（nFeature/nCount/线粒体/双细胞过滤）。
2. harmony 整合、标准化、降维聚类。
3. 手动细胞注释（上皮/肿瘤、T/NK、髓系、B/浆、CAF、内皮、肥大细胞），肿瘤细胞用 infercnv/拷贝数与正常标志区分。
4. 乳酸化程序评分：基于参考基因集的 AddModuleScore/AUCell，比较各亚群与正常。
5. 免疫抑制状态：TAM M2、CD8 耗竭、Treg、CAF 亚群再分群。
6. CellChat 细胞通讯（肿瘤–TAM–CAF–CD8 间，关注 CSF1、TGFβ、SPP1、乳酸相关）。
7. monocle3 拟时序/状态轨迹。
8. 关键亚群 marker 与乳酸化相关差异基因，产出候选基因池。

### B. Bulk（R）
1. TCGA 差异表达 + WGCNA，筛选与乳酸化/免疫模块相关基因。
2. 与单细胞候选基因池取交集，单因素 Cox → LASSO → 多因素 Cox 构建风险 signature。
3. 风险评分分层：KM 生存、timeROC（1/3/5 年）、单/多因素 Cox 独立性、列线图+校准。
4. E-MTAB-1980、GSE29609、GSE167573 外部验证（同公式、同阈值评估）。
5. 免疫：CIBERSORT/ssGSEA/ESTIMATE 浸润、免疫检查点、TIDE/排除评分、TLS。
6. 药敏：GDSC/oncoPredict 药物敏感性、IC50 差异。
7. 免疫治疗队列：signature 高低风险与响应/生存关联、ROC。
8. 核心 hub 基因：表达、生存、甲基化、泛癌、单细胞定位的多维度佐证。

### C. 统计与可复算
- 多重检验校正、随机种子固定、所有阈值预先规定；输出可复现脚本与 sessionInfo。

## 5. 图表清单（投稿级，PDF 矢量 + 300dpi PNG）
- Fig1 单细胞图谱与注释（UMAP、marker、QC）。
- Fig2 乳酸化程序评分与免疫抑制亚群。
- Fig3 CellChat 通讯与拟时序。
- Fig4 signature 构建（LASSO/森林图/KM/ROC）。
- Fig5 列线图与外部验证。
- Fig6 免疫微环境/检查点/TIDE。
- Fig7 药敏与免疫治疗响应预测。
- Fig8 hub 基因多组学与单细胞定位。
- 配套补充图/表（Supplementary Tables 为可编辑 Excel/CSV）。

## 6. 交付与质量标准
1. 全部图为矢量 PDF（+PNG），字体/配色符合 IJMS 作者指南。
2. 英文论文完整（Abstract/Methods/Results/Discussion/References），按资深审稿人标准做 AI 写作痕迹深度消除（≥10 轮）。
3. 参考文献逐条核查真实性（DOI/PubMed），去幻觉，统一 IJMS 引用格式。
4. 投稿材料：Cover Letter、Highlights、Graphical Abstract、作者贡献、AI 使用声明、伦理/数据可用性声明、Response 模板。
5. 代码归档（GitHub 私有/公开）、arXiv 优先权锁定（用户确认后）、专用投稿文件夹打包。
6. 全程本地执行，下载/安装/计算/打包直接推进；仅付费、投稿提交、法律签字等需用户本人。

## 7. 风险与备选
- 乳酸化 ccRCC 撞车 → 切换双硫死亡/免疫排斥 niche/衰老（见 §2）。
- 免疫治疗数据获取受限 → 用可公开下载的替代队列并说明。
- 若最终放弃 MDPI，非 MDPI 备选（IF 4–7、分子方向、对生信友好）：J Transl Med（BMC,~6）、Cell Death Discovery（Springer,~6）、Molecular Oncology（Wiley,~6.6）、Biomed Pharmacother（Elsevier,~6.9）。
