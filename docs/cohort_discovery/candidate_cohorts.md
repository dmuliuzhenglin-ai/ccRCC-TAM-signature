# ccRCC 12 基因预后 signature 外部验证：新队列发现与可行性核验（候选清单）

- 生成日期：2026-12-25
- 任务范围：仅做公开数据库检索与元数据核验，产出候选队列清单；未下载大型表达矩阵、未跑 R、未改动主稿。
- 既有（已使用，本次去重排除）：E-MTAB-1980（101 例 / 23 事件，Agilent 芯片）、GSE29609（39 例 / 17 事件）、GSE167573（TFE3 非 ccRCC，77 例）。
- 待映射 12 个基因：LUCAT1、MT1G、XCL1、AURKB、HJURP、TROAP、TPSB2、DLAT、DPEP1、SLC6A3、ALDOB、LILRA4。

## 一、总体结论（必读）

1. 检索通道：NCBI GEO（eutils `esearch`/`esummary`，db=gds）；ArrayExpress / BioStudies REST API（`/biostudies/api/v1/search`、`/studies/{acc}`、`/studies/{acc}/files`）。
2. **核心发现：在本次检索到的公开 ccRCC bulk 表达记录中，没有一个在 GEO / ArrayExpress 的公开元数据或补充文件里直接附带可直接使用的逐样本 OS 随访时间 + 死亡状态表。** 随访/生存信息均沉淀在配套论文的补充临床表中，公开库通常只保留病种、组织、性别、分级/分期等基础特征。
3. **本会话网络限制（影响可核验性，需如实记录）**：NCBI GEO 网页（acc.cgi）被 reCAPTCHA 浏览器校验拦截；NCBI FTP 的 family soft、series matrix 与较大补充文件多次 TLS 握手超时/连接中断，仅目录索引（小 HTML）可间歇性读取。因此：
   - 队列级事实（登录号、标题、平台、样本量、数据类型、发布年份、PMID、补充文件清单）来自 NCBI eutils esummary 与 EBI BioStudies JSON，可溯源。
   - **逐样本 OS 时间/状态与死亡事件数，未能从可访问的公开临床表核实**；下列各队列的"OS 可评估样本量 / 事件数"一律标注为"待论文补充表核实"，不得在主稿中当作已确认数字引用。
   - 平台基因注释（探针/转录本能否映射到上述 12 个基因符号）未在本会话下载平台注释逐一核验，仅给出基于平台类型的初步判断。
4. 因此，严格满足"公开记录即可获取 OS 时间+状态并可确认事件数"的合格队列，本次**未能确认到 2–3 个**；下文给出的是表达数据公开、病种为 ccRCC、配套论文报告了预后/生存分析的**最接近备选**，并明确标注各自的缺口与取数前必须补做的核验。

---

## 二、推荐的最接近备选

> 排序按"队列规模 × 表达可获取性 × 与 OS 预后的相关性"。主备选 3 个，备选 2 个。

### 备选 1（主）：GSE73731

| 项目 | 内容 |
|---|---|
| 登录号 | GSE73731（GEO；EBI 未镜像到 E-GEOD-73731，BioStudies 404） |
| 标题 | Clear cell renal cell carcinoma (ccRCC) samples |
| 平台 / 技术 | GPL570，[HG-U133_Plus_2] Affymetrix Human Genome U133 Plus 2.0 芯片；bulk mRNA 表达谱 |
| 总样本量 | 265（esummary `n_samples=265`；记录描述为 265 例 ccRCC 样本，Van Andel Research Institute 队列） |
| 组织 / 病种 | ccRCC 手术肿瘤组织 |
| 发布年份 | 2017-08-08 |
| 配套文献 | PMID 28779136（Wei X 等，CLEAR score 研究；265 例为新采集 ccRCC 队列，预后评分在 TCGA n=414 与 EMBL-EBI n=53 上独立验证） |
| 表达矩阵 / 文件 | 补充目录：`GSE73731_RAW.tar`（CEL 原始文件）、`filelist.txt`；未见合并后的处理表达矩阵。目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73731/suppl/`；series matrix 标准路径：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73731/matrix/GSE73731_series_matrix.txt.gz`（本会话未能下载） |
| ccRCC 子集口径 | 记录中 265 例均标注为 ccRCC 肿瘤；取数时仍需按样本标题/特征剔除可能的正常或对照样本。 |
| OS 标注现状 | **公开记录无 OS 时间/状态列，也无独立临床补充表**（仅 RAW.tar）。论文为预后评分队列；265 例是否在论文补充表中提供 OS 随访与死亡事件数，需取数前打开论文补充材料确认。**可评估 OS 样本量、事件数：待核实。** |
| 12 基因覆盖初判 | GPL570 为蛋白编码基因为主的探针芯片；MT1G、XCL1、AURKB、HJURP、TROAP、DLAT、DPEP1、ALDOB、LILRA4 大概率有探针；**LUCAT1（lncRNA）在 U133 Plus 2.0 上很可能无探针**；TPSB2、SLC6A3 低表达基因需用平台注释核对。 |
| 主要风险 / 待办 | 需从论文补充表取得逐样本 OS 时间+状态；需核对探针到基因符号的映射与缺失基因；RAW.tar 需自行标准化。 |

### 备选 2（主）：GSE40435

| 项目 | 内容 |
|---|---|
| 登录号 | GSE40435（GEO；EBI 未镜像到 E-GEOD-40435） |
| 标题 | Integrative genome-wide gene expression profiling of clear cell renal cell carcinoma in Czech Republic |
| 平台 / 技术 | GPL10558，Illumina HumanHT-12 v4 Expression BeadChip 芯片；bulk mRNA 表达谱 |
| 总样本量 | 202（esummary `n_samples=202`；记录描述为 101 对 ccRCC 肿瘤 + 配对癌旁非肿瘤肾组织，捷克 K2 Study） |
| 组织 / 病种 | ccRCC 肿瘤 + 配对癌旁正常肾组织 |
| 发布年份 | 2013-06-03 |
| 配套文献 | PMID 23526956（PLoS One 2013；论文在 89 例 K2 病例与 464 例 TCGA 上做了生存分析，鉴定出 8 个与预后相关的基因） |
| 表达矩阵 / 文件 | 补充目录为逐样本处理表（`GSM*_sample_table.txt`，esummary `supp=TXT`）；目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40435/suppl/`；series matrix 标准路径：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40435/matrix/GSE40435_series_matrix.txt.gz`（本会话未能下载） |
| ccRCC 子集口径 | 仅取 101 例 ccRCC 肿瘤样本；**101 例配对癌旁正常组织必须排除**。论文中带生存随访的 K2 可评估子集为 89 例（来自摘要），与 GEO 肿瘤数 101 不一致，需以论文补充临床表为准。 |
| OS 标注现状 | **公开记录无 OS 时间/状态列**；生存分析在论文侧开展。**可评估 OS 样本量（论文摘要 89 例 K2）、事件数：待论文补充表核实。** |
| 12 基因覆盖初判 | Illumina HT-12 v4 含部分非编码转录本；**LUCAT1 是否有探针需核对注释**；其余蛋白编码基因预计可映射。 |
| 主要风险 / 待办 | 肿瘤/正常需按样本特征严格拆分；OS 随访表来自论文补充材料；注意与 TCGA 分析部分不要混用队列。 |

### 备选 3（主，RNA-seq，基因覆盖预期最好）：GSE254566

| 项目 | 内容 |
|---|---|
| 登录号 | GSE254566（GEO；EBI 未镜像到 E-GEOD-254566） |
| 标题 | Discovery and Validation of a 15-Gene Prognostic Signature for Clear Cell Renal Cell Carcinoma |
| 平台 / 技术 | GPL16791，Illumina NovaSeq RNA-seq；bulk 基因表达谱（原始 counts + logCPM） |
| 总样本量 | 91（esummary `n_samples=91`；记录样本特征仅 `tissue = Clear Cell RCC`；论文摘要：QC 后 50 例复发 + 41 例无复发，入组前发现队列为 110 例） |
| 组织 / 病种 | Clear Cell RCC 肿瘤组织 |
| 发布年份 | 2024-04-01 |
| 配套文献 | PMID 38810179；主要终点为复发/无病生存（DFS），次要终点为疾病特异性生存（DSS）与总生存（OS）；摘要报告 OS HR≈3（95% CI 1.6–5.7） |
| 表达矩阵 / 文件 | 已在补充目录核验到：`GSE254566_raw_counts.txt.gz`、`GSE254566_logCPM.txt.gz`。目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254566/suppl/` |
| ccRCC 子集口径 | 91 例均标注 Clear Cell RCC，无需再按组织学拆分；注意原研究是复发匹配病例对照设计，并非连续未筛选队列。 |
| OS 标注现状 | **GEO 未附带临床/OS 表**（仅 counts 与 logCPM，样本特征只有病种）；OS 为次要终点，逐样本 OS 时间/状态与死亡事件数需从论文补充材料取得。**可评估 OS 样本量、事件数：待核实。** |
| 12 基因覆盖初判 | RNA-seq 基因/转录本水平定量，**预期覆盖全部 12 个基因（含 lncRNA LUCAT1）**；低表达的 SLC6A3、TPSB2、LILRA4 需看 counts 检出率。 |
| 主要风险 / 待办 | 终点以 DFS 为主，OS 为次要；若主稿只用 OS，需确认补充表中 OS 随访完整、事件数足够；病例对照匹配设计会影响预后队列的独立性。 |

### 备选 A（规模大，但为混合再分析队列，去重风险高）：GSE167093

| 项目 | 内容 |
|---|---|
| 登录号 | GSE167093（GEO；EBI 未镜像到 E-GEOD-167093） |
| 标题 | Sexual dimorphism in cancer: insights from transcriptional signatures in kidney tissues and renal cell carcinoma |
| 平台 / 技术 | GPL10558，Illumina HumanHT-12 v4 芯片；标注为"Third-party reanalysis"（第三方再分析汇编） |
| 总样本量 | 656（esummary `n_samples=656`；记录描述为 609 例肾肿瘤 + 256 例非肿瘤肾组织） |
| 组织 / 病种 | 肾肿瘤 + 非肿瘤肾组织；混合人群汇编 |
| 发布年份 | 2021-02-20 |
| 配套文献 | PMID 33527138；论文分析了性别相关 RCC 进展与生存的预后标志 |
| 表达矩阵 / 文件 | 已在补充目录核验到：`GSE167093_Tumor_only_norm_matrix.xlsx`、`GSE167093_Pairs_normalization_matrix.xlsx`、`GSE167093_non_norm_matrix1…13.txt.gz`、`GSE167093_RAW.tar`。目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167093/suppl/` |
| ccRCC 子集口径 | 需先在肿瘤样本中按病种/分型注释筛出 ccRCC；非肿瘤组织与其他肾肿瘤类型需排除。 |
| OS 标注现状 | 公开记录未见独立 OS 表；生存分析在论文侧。**可评估 OS 样本量、事件数：待核实。** |
| 12 基因覆盖初判 | 同 HT-12 v4；LUCAT1 需核对注释。 |
| 主要风险 / 待办 | **第三方汇编队列，很可能已经包含其他公开 ccRCC 队列（含 TCGA 或本项目既有队列）的样本，必须先做样本级去重核对**；在去重完成前不建议作为外部验证队列。 |

### 备选 B（转移性治疗队列，样本量偏小）：GSE25698

| 项目 | 内容 |
|---|---|
| 登录号 | GSE25698（GEO） |
| 标题 | Expression profiling of ccRCC samples treated with anti-VEGF therapies reveals distinct markers |
| 平台 / 技术 | GPL10175，Agilent 寡核苷酸芯片；bulk mRNA 表达谱 |
| 总样本量 | 32（esummary `n_samples=32`；论文方法学纳入 37 例接受抗 VEGF 治疗的转移性 RCC，GEO 样本数与论文例数不一致，以补充表为准） |
| 组织 / 病种 | 转移性 mRCC（抗 VEGF 治疗前肾切除标本） |
| 发布年份 | 2011-01-07 |
| 配套文献 | PMID 20089566；论文用单变量 Cox 分析了 OS 与 PFS 与表达的关联 |
| 表达矩阵 / 文件 | 已在补充目录核验到：`GSE25698_RAW.tar`、`GSE25698_dChip_data.txt.gz`。目录：`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25698/suppl/` |
| ccRCC 子集口径 | 转移性治疗队列，需按记录确认是否全部为透明细胞；混合亚型需剔除。 |
| OS 标注现状 | 公开记录无 OS 时间/状态列；OS 关联在论文侧。**可评估 OS 样本量、事件数：待核实。** |
| 12 基因覆盖初判 | 较早 Agilent 4×44K 类芯片，蛋白编码基因为主；LUCAT1、低表达基因需核对注释。 |
| 主要风险 / 待办 | 转移性、经治疗、样本量小；预后含义与初治原发灶队列不同，作为外部验证的代表性有限。 |

---

## 三、已查但不适用的队列（含排除原因）

| 登录号 | n / 平台·类型 | 排除原因 |
|---|---|---|
| GSE22541 | 68 / GPL570 芯片 | 终点为**无病生存 DFS**（同步/异时转移、休眠期），混合原发灶与肺转移灶；**不是 OS**，不满足 OS 验证要求。 |
| GSE53757 | 144 / GPL570 芯片 | ccRCC 肿瘤 vs 配对正常的诊断性比较；论文（PMID 24962026）为 NPTX2 机制研究，**无生存终点**。 |
| GSE36895 | 76 / GPL570 芯片 | BAP1/PBRM1 分型研究，**含小鼠肿瘤移植物（tumorgrafts）**；无 OS 时间/状态。 |
| GSE293591 | 365 / GPL24676 RNA-seq | 多实体瘤 RNA-seq 与 IHC 相关性研究，**非 ccRCC 专列**；病种混杂，不可直接作为 ccRCC 队列。 |
| GSE212525 | 50 / GPL15520 RNA-seq | 新辅助 sitravatinib + nivolumab II 期试验；终点为 DFS，**OS 尚未成熟**（可评估疗效仅 17 例），PMID 37164948。 |
| GSE251905 | 123 / GPL18573 RNA-seq | 术中 13C 示踪代谢研究；补充表为代谢数据，**无预后表达终点**。 |
| GSE294575 | 121 / GPL24676 RNA-seq | 综合基因组图谱（CGP，突变/CNV/融合）为主，FPKM 表达为辅；**无 OS 标注**。 |
| GSE66272（含子系列 GSE66270、GSE66271） | 54 / GPL570 芯片 | miRNA / 有无转移的原发灶比较；**无 OS 时间/状态**。 |
| GSE85258 | 31 / GPL570 芯片 | 配对原发灶/转移灶差异表达；独立 114 例 ccRCC 队列为另一套 NanoString 面板，不在本 GEO 表达子集内；样本量小、无公开 OS 表。 |
| GSE16449 | 70 / GPL6480 芯片 | 混合肿瘤/正常；论文（PMID 20871783）报告的是**疾病特异性生存（DSS）**亚型分层，并非 OS；样本量偏小。 |
| GSE59264 | 152 / GPL10558;6947 芯片 | 肉瘤样 / 横纹肌样 / 非肉瘤样 RCC 混合组织学；**非纯 ccRCC**，需复杂分型剔除。 |
| GSE40914 / GSE40911 / GSE40912 | — / 非编码 RNA 芯片 | 内含子 lncRNA / 非编码 RNA 谱，不提供 mRNA 水平的 12 基因定量。 |
| GSE74174 / GSE116251 / GSE37119 等 | — / miRNA 测序或芯片 | miRNA 层面，无法映射蛋白编码 signature 基因。 |
| GSE93175 / GSE85699 / GSE32099 等 | — / 血清/血浆外泌体、外周血 | 非肿瘤组织 bulk；样本类型与肿瘤表达谱不一致。 |
| 各类细胞系 / PDX / 异种移植 / 单细胞 / 空间转录组 / 甲基化 / SNP 阵列 | — | 按设计排除：细胞系/动物模型无患者生存；单细胞/空间非 bulk；甲基化/SNP 非 mRNA 表达。 |

---

## 四、12 基因覆盖的初步判断与取数前核验步骤

### 4.1 分平台初步判断（未下载注释逐一核对）

- **RNA-seq（GPL16791，GSE254566）**：基因/转录本水平定量，预期覆盖全部 12 个基因，包括 lncRNA **LUCAT1**；需在 counts 矩阵中核对 SLC6A3、TPSB2、LILRA4、DPEP1 等低表达基因的检出率。
- **Affymetrix GPL570（GSE73731）**：蛋白编码探针为主；**LUCAT1 很可能缺探针**；低表达基因需看探针注释。
- **Illumina GPL10558（GSE40435、GSE167093）**：含部分非编码转录本；LUCAT1 需核对；其余蛋白编码基因预计可映射。
- **Agilent GPL10175（GSE25698）/ GPL6480（GSE16449）**：较早 4×44K 类芯片，蛋白编码导向；LUCAT1 与低表达基因存疑。

### 4.2 取数前必须补做的核验（本会话未执行）

1. 从各队列配套论文补充材料取得**逐样本**随访时间（月/日）与生存/死亡状态；核对可评估 OS 样本量与死亡事件数，并与 GEO 样本一一对应。
2. 下载对应 GPL 平台注释（或用 bioconductor 注释包），把探针/转录本映射到 HGNC 基因符号，列出 12 个基因中实际缺失/低检出的基因；缺失过多的队列不予采用。
3. 对汇编/混合队列（尤其 GSE167093）做样本级去重，排除与既有三队列及 TCGA 的重叠样本。
4. 核对组织学亚型口径，剔除正常组织、乳头状/嫌色细胞/TFE3/肉瘤样等非目标样本。
5. 复核表达矩阵的标准化版本（raw counts / logCPM / dChip / 芯片归一化），统一到与主稿一致的入模口径。

## 五、方法与溯源记录

- GEO 检索：`https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi`（db=gds）+ `esummary.fcgi`；关键词组合：`"clear cell renal cell carcinoma" AND survival/prognosis`、`ccRCC AND expression profiling`、`renal cell carcinoma AND "overall survival" AND Homo sapiens`；筛选 entrytype=GSE、Homo sapiens、bulk array/HTS、n≥25，剔除细胞系/动物/单细胞/空间/甲基化/miRNA。
- ArrayExpress / BioStudies 检索：`https://www.ebi.ac.uk/biostudies/api/v1/search?query=...`，逐研究读取 `/studies/{acc}` 与 `/studies/{acc}/files`，记录样本数、技术、病种特征与文件清单。
- 已实际读取的公开元数据：各候选 GSE 的 esummary（标题、n_samples、GPL、gdstype、pdat、PMID、suppfile）；E-MTAB-1980、E-GEOD-22541、E-GEOD-40435、E-GEOD-39364、E-GEOD-25493、E-GEOD-46699、E-GEOD-68417、E-GEOD-71963、E-MTAB-15015、E-GEOD-55138、E-GEOD-74734、E-GEOD-24455 的 BioStudies JSON；多个候选队列的 FTP 补充目录索引；关键 PMID 的 PubMed 摘要。
- 未执行（按任务边界与网络限制）：大型表达矩阵下载、平台注释映射、逐样本 OS 表读取、R 分析、主稿改动。
