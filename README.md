# Single-cell-anchored immunosuppressive TAM signature retaining a cuproptosis marker (DLAT) in clear cell renal cell carcinoma

A fully computational, reproducible study that integrates public single-cell and bulk transcriptomic data to derive and validate a prognostic signature in clear cell renal cell carcinoma (ccRCC). No wet-laboratory experiment was performed; all mechanistic and treatment-related statements are associative hypotheses requiring future functional validation.

- **Authors:** Zhenglin Liu (ORCID 0009-0009-1964-8337) and Jian Yin (ORCID 0000-0002-5167-9821, corresponding author, jyin@dmu.edu.cn)
- **Target journal:** International Journal of Molecular Sciences (IJMS)
- **Fixed random seed:** 20261224

## 1. Background

ccRCC is a highly vascular, immune-infiltrated tumour usually driven by biallelic inactivation of the **VHL** tumour suppressor with downstream HIF reprogramming. Suppressive tumour-associated macrophages (TAM), exhausted CD8 T cells, regulatory T cells and cancer-associated fibroblasts form an immunosuppressive niche. This study anchors a prognostic panel directly to the single-cell states in which the genes are expressed, rather than deriving it from bulk mixtures alone.

The final 12-gene panel is **not** a cuproptosis module: 11 of 12 genes trace to suppressive-immune, proliferative or epithelial streams, and only **DLAT** (a lipoylated TCA-cycle protein) belongs to the curated cuproptosis reference set.

## 2. Public data sources

| Data | Identifier | Use |
|---|---|---|
| Single-cell atlas | GSE207493 (19 ccRCC tumours) | scRNA integration |
| Single-cell atlas | GSE159115 (7 ccRCC + 6 normal-adjacent; chRCC excluded) | scRNA integration, donor-level checks |
| Bulk training | TCGA-KIRC (532 cases / 175 events) | Model building, KM/ROC, multivariable Cox |
| External validation | E-MTAB-1980 (101 cases / 23 events, Agilent) | Independent survival validation |
| Secondary cohort | GSE29609 (n = 39) | Exploratory (direction reversal reported) |
| Exploratory cohort | GSE167573 (TFE3-translocation RCC, not ccRCC) | Exploratory only |
| Immunotherapy | CheckMate 025 (Braun et al., 311 cases) | Null ICB-response analysis |
| Protein reference | Human Protein Atlas (HPA v26) | IHC cross-resource check |

All datasets are publicly available; no new patient-level data were generated.

## 3. Analysis workflow

1. **Single-cell processing:** QC, Harmony integration, annotation of 12 cell types, re-clustering of suppressive TAM / exhausted-CD8 / Treg / fibroblast states; CellChat intercellular communication; monocle3 pseudotime; 1,385-gene candidate pool.
2. **Bulk modelling:** univariable Cox screening → LASSO Cox → multivariable Cox in TCGA-KIRC, yielding a fixed-coefficient 12-gene signature.
3. **Validation:** Kaplan–Meier, time-dependent ROC, multivariable independence; transfer to E-MTAB-1980; nomogram with calibration and decision-curve analysis.
4. **Rigour add-ons:** donor-level pseudobulk check; B = 500 bootstrap stability and Harrell optimism correction; four-cohort random-effects meta-analysis.
5. **Contexture:** immune/metabolic scoring, checkpoint correlations, drug-target associations, CheckMate 025 ICB response, HPA protein evidence, leave-one-dataset-out single-cell projection.

**The 12-gene panel:** LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, DLAT, DPEP1, SLC6A3, ALDOB, LILRA4.

## 4. Repository structure

```
.
├── scripts/          # R and Python analysis code, ordered by pipeline stage
│   ├── 01_download/  # Public-data download and verification
│   ├── 02_scRNA/     # Single-cell integration, annotation, CellChat, pseudotime
│   ├── 03_bulk/      # Cox/LASSO modelling, validation, immune/drug analyses
│   ├── 04_figures/   # Neurological-relation figure
│   ├── 05_paper/     # Manuscript provenance helpers
│   └── common/       # Shared themes and resource-limit guards
├── results/
│   ├── tables/       # Key result tables (small CSV)
│   └── hpa_source/   # HPA evidence and IHC images
├── figures/          # Main figures (vector PDF + 300 dpi PNG)
└── docs/             # Analysis conventions and documentation
```

Large raw data (`data/`), intermediate `.rds`/`.Rds` objects and long-format score matrices are intentionally excluded via `.gitignore`; they can be regenerated from the public accessions and the download scripts above.

## 5. Reproducibility

- **R 4.4.3** with Seurat, harmony, CellChat, monocle3, WGCNA, limma, edgeR, DESeq2, clusterProfiler, survival, glmnet, timeROC, GSVA, ComplexHeatmap, metafor.
- **Python 3.14** with scanpy, anndata, scikit-learn, statsmodels.
- Run scripts in numeric order under `scripts/`; heavy steps are configured for serial execution with limited threads and a memory guard. All thresholds and the fixed seed are documented in the code and Methods.

## 6. Key results

- TCGA-KIRC: log-rank p = 1.31 × 10⁻¹⁴; 1/3/5-year AUC 0.788 / 0.732 / 0.761; multivariable HR 1.933 (95% CI 1.577–2.369), p = 2.24 × 10⁻¹⁰.
- E-MTAB-1980: C-index 0.745; KM p = 0.00054; AUC 0.826 / 0.738 / 0.749.
- Bootstrap (B = 500): corrected C-index 0.672; corrected calibration slope 0.710.
- CheckMate 025: the signature does **not** discriminate ICB benefit (AUC 0.562) or objective response (AUC 0.486).

## 7. Declarations

- **Funding:** no specific funding.
- **Ethics:** retrospective analysis of public, de-identified data; institutional review board approval was not required and informed consent was not sought.
- **AI use:** Doubao assisted with language polishing, descriptive drafting and response-template formatting only; it did not generate data, run statistics, select genes or produce figures. Authors take full responsibility for the content.
- **Conflicts of interest:** none declared.

## 8. License

Released under the MIT License. See [LICENSE](LICENSE).
