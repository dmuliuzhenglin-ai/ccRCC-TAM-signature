# 项目分析与制图统一规范（所有下游脚本必须遵守）

- 版本：v1.0（2026-12-24 冻结）
- 适用：单细胞（02_scRNA）、bulk（03_bulk）、制图（04_figures）全部脚本
- 目标期刊：IJMS（MDPI）。本文件只规定可复现性与制图标准，不改变设计书科学内容。

## 1. 可复现性
- 全局随机种子：**`SEED <- 20261224`（R）/ `SEED = 20261224`（Python）**。凡涉及随机过程（harmony、聚类、LASSO、bootstrap、抽样、UMAP、permutation 等）必须在调用前显式 `set.seed(SEED)` / `np.random.seed(SEED)` / `random.seed(SEED)`。
- 每个 R 脚本结尾输出 `sessionInfo()` 到 `D:\KIRC_IJMS\results\logs\sessionInfo_<脚本名>.txt`；Python 脚本输出 `sys.version` 与已加载包版本到同目录 `pyenv_<脚本名>.txt`。
- 所有阈值（QC 阈值、logFC、FDR、minModuleSize、Cox/LASSO 参数、cutoff 规则等）在脚本开头以命名常量预先声明，禁止在流程中硬编码魔数。
- 日志统一写入 `D:\KIRC_IJMS\results\logs\`，文件名与脚本同名、`.log` 后缀。
- 路径一律使用绝对路径，工作根常量 `ROOT <- "D:/KIRC_IJMS"`（R 中用正斜杠）。

## 2. 目录与命名
- 中间对象：`results/rds/`（.rds/.h5ad）；结果表：`results/tables/`（.csv；需要多表时用 .xlsx）。
- 图：`figures/`，命名 `Fig<编号>_<短描述>.pdf` 与同名 `.png`；补充图 `SuppFig<编号>_...`、补充表 `SuppTable<编号>_...`。
- 文件名全小写或与上述编号一致，不含空格、中文与特殊字符。

## 3. IJMS 制图标准
- 字体：**Arial（无衬线）**，图内字号 7–8 pt（轴标题/刻度不小于 7 pt，图题不放在图内，由正文图注承担）。
- 版面宽度：单栏 **85 mm**，双栏 **170 mm**；最大高度 225 mm。多面板用 `patchwork` 拼接并标注 (a)/(b)/(c)…（小写、加粗、Arial）。
- 每幅图同时输出：矢量 **PDF**（`device = cairo_pdf`，字体可嵌入）与 **300 dpi PNG**。
- 线宽 0.4–0.8 pt；散点带透明度避免实心块；误差棒/置信区间注明含义；显著性用 `*`/`**`/`***` 并在图注说明阈值，或直接标注 FDR/P 值。
- 配色：使用第 4 节统一调色板，**避免大面积靛蓝/紫色**；高/低风险组固定配色（高=vermillion，低=blue），全项目一致。
- 热图：行/列聚类与注释条统一；色带用 `colorRampPalette` 的连续色（如蓝-白-红仅用于表达 z-score，或 viridis 用于评分），色条标注单位/范围。

## 4. 统一调色板（Okabe-Ito，色觉友好）
| 用途 | 名称 | HEX |
|---|---|---|
| 通用1 | black | #000000 |
| 通用2 | orange | #E69F00 |
| 通用3 | skyblue | #56B4E9 |
| 通用4 | bluishgreen | #009E73 |
| 通用5 | yellow | #F0E442 |
| 低风险/下调 | blue | #0072B2 |
| 高风险/上调 | vermillion | #D55E00 |
| 强调 | reddishpurple | #CC79A7 |

- 细胞类型注释色板在 `scripts/common/theme_ijms.R` 的 `CELL_COLORS` 中固定，跨数据集同一细胞类型必须同色。
- 连续评分（模块评分、风险评分、浸润评分）默认 viridis（`option = "D"`）或蓝-青-黄顺序色，不使用彩虹色。

## 5. 统计与报告
- 差异表达：报告 log2FC、校正后 P（FDR/BH）；显著性默认 `|log2FC| >= 0.5 且 FDR < 0.05`，单细胞 marker 用 presto（Wilcoxon）。
- 生存：KM + log-rank；Cox 报告 HR、95% CI、P；timeROC 报告 1/3/5 年 AUC；列线图配套校准曲线与 DCA。
- 多重检验统一 BH；置换检验次数在脚本开头声明（默认 1000）。
- 所有外部数据来源、下载日期、处理方式写入对应 manifest 与 Methods；基因集每个基因可追溯到 `data/reference/` 的文献出处。

## 6. 共享主题加载方式
- R：`source("D:/KIRC_IJMS/scripts/common/theme_ijms.R")`，使用 `theme_ijms()`、`save_fig()`、`CELL_COLORS`、`OI_*` 常量。
- Python：`sys.path.append("D:/KIRC_IJMS/scripts/common")` 后 `from style_python import setup_style, save_fig, CELL_COLORS`。
