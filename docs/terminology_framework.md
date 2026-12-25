# Terminology and Framework Revision — ccRCC Prognostic Signature (Final Model M2)

- Version: v1.0 (2026-12-25)
- Scope: Unified wording rules and clause-level old → new revision table for the manuscript, abstract, cover letter, reviewer responses, and declarations.
- Status note: The current `manuscript_draft.md` was built on the **superseded 13-gene model** (six cuproptosis genes + seven TAM genes). All downstream writing must now conform to the **final M2 model**: a 12-gene, single-cell-anchored immunosuppressive TAM signature that retains **one** cuproptosis marker, **DLAT**. This file governs wording only; it does not recompute any statistic.
- Language rule: Main text in English; bracketed Chinese notes are provided where a wording decision is easy to misread.

---

## 1. Final model at a glance (source of truth: M2 result tables)

Reference tables:
- `results/tables/bulk_signature_M2_coefficients.csv`
- `results/tables/bulk_M2_gene_provenance.csv`
- `results/tables/bulk_model_comparison.csv`
- `results/tables/bulk_model_selection.csv`
- `results/tables/bulk_signature_M2_formula_notes.txt`

### 1.1 The 12 M2 genes

| Gene | Coefficient sign | Provenance / evidence stream (single-cell anchor) | Cuproptosis status |
|---|---|---|---|
| LUCAT1 | Positive | Suppressive TAM marker (TAM cluster 16) | Non-anchor |
| MT1G | Positive | Epithelial tumour vs normal DEG | Non-anchor |
| XCL1 | Positive | Suppressive CD8 marker (CD8 cluster 0) | Non-anchor |
| AURKB | Positive | Suppressive CD8 + suppressive TAM marker (CD8:5; TAM:17) | Non-anchor |
| HJURP | Positive | Suppressive TAM marker (TAM:17) | Non-anchor |
| TROAP | Positive | Suppressive CD8 + suppressive TAM marker (CD8:5; TAM:17) | Non-anchor |
| TPSB2 | Negative | Suppressive CD8 marker (CD8:14) | Non-anchor |
| **DLAT** | Negative | Lipoylated TCA-cycle execution protein (PDH complex); cuproptosis anchor | **Anchor (only cuproptosis gene in the panel)** |
| DPEP1 | Negative | Suppressive TAM + suppressive CD8 marker (TAM:11; CD8:9) | Non-anchor |
| SLC6A3 | Negative | Suppressive CAF + suppressive TAM marker (CAF:3; TAM:10) | Non-anchor |
| ALDOB | Negative | Epithelial tumour vs normal DEG | Non-anchor |
| LILRA4 | Negative | Suppressive TAM marker (TAM:19) | Non-anchor |

> Translation note: The panel is **not a pure macrophage-marker panel**. It is organized around the single-cell-anchored suppressive TAM program, with additional contributions from exhausted CD8, suppressive CAF, and epithelial tumour DEGs, plus one retained cuproptosis anchor (DLAT). The Results/Methods must state this provenance transparently so the "TAM signature" label in the title does not overclaim a macrophage-only composition.

### 1.2 Approved headline descriptors

- **Approved canonical descriptor (use on first mention in Abstract, Introduction, Discussion, Conclusions):**
  > a **single-cell-anchored immunosuppressive tumor-associated macrophage (TAM) signature retaining one cuproptosis marker, DLAT**

- **Short form (subsequent mentions):**
  > the M2 signature / the single-cell-anchored TAM signature

- **Approved title (polished direction given for this revision):**
  > **Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma**

- **Approved running title:**
  > **A single-cell-anchored TAM signature retaining DLAT in ccRCC**

### 1.3 Verified M2 performance numbers to use when the manuscript is rewritten

These figures are taken from the M2 comparison table; replace every old 13-gene figure listed in §5.

| Setting | M2 figure (verified in `bulk_risk_km.csv`, `bulk_risk_timeroc.csv`, `bulk_risk_cox_multivariable.csv`) |
|---|---|
| TCGA-KIRC OS cohort (KM / time-dependent ROC, unadjusted) | n = 532 tumours with complete OS data, 175 deaths (`bulk_risk_km.csv`, `bulk_risk_timeroc.csv`) |
| TCGA KM log-rank p (OS) | 1.31 × 10⁻¹⁴ |
| TCGA time-dependent AUC (1/3/5 y) | 0.788 / 0.732 / 0.761 |
| TCGA multivariable Cox complete cases | n = 522 tumours, 173 deaths (ten tumours excluded for missing age/sex/stage/grade); risk-score HR 1.933 (95% CI 1.577–2.369), p = 2.24 × 10⁻¹⁰ |
| E-MTAB-1980 external cohort | n = 101 ccRCC tumours, 23 deaths; C-index 0.745; AUC 0.826 / 0.738 / 0.749; KM log-rank p = 0.000542 |
| GSE29609 (secondary, underpowered) | n = 39; direction inverted in all models; AUC3 0.351; KM p = 0.246; report only as event-limited, non-significant |
| GSE167573 | TFE3-translocation RCC, **not ccRCC**; exploratory only; must not support ccRCC conclusions |
| CheckMate 025 (Braun) ICB analysis | Benefit AUC 0.562 (p = 0.078); ORR AUC 0.486 (p = 0.860); **null — the signature does not predict ICB response** |

---

## 2. Wording rules (binding)

1. **Identity of the signature.** The signature is an immunosuppressive TAM-oriented, single-cell-anchored prognostic model. Cuproptosis is represented by a single retained anchor gene (DLAT); it is **not** the defining program of the panel.
2. **One anchor gene only.** Never write that the signature "contains six cuproptosis genes", "combines cuproptosis machinery with TAM genes", or list FDX1, DLD, DLST, SLC31A1, ATP7B, LIAS, LIPT1, PDHA1, PDHB, ATP7A, or ATOX1 as signature members. Those genes belong to the curated reference program and the candidate universe, not to the final 12-gene panel.
3. **Association, not causation.** All statements about DLAT, copper metabolism, lipoylation, or the suppressive TAM state are observational associations. Do not write that cuproptosis/DLAT "drives", "causes", "induces", "promotes", or "is required for" TAM polarisation, immune suppression, or prognosis. Approved verbs: *associated with*, *retained in*, *co-varies with*, *marks*, *is linked to*.
4. **ICB prediction must remain negative.** The manuscript must not claim predictive value for immune-checkpoint inhibitor response. Checkpoint-expression correlation is an immune-contexture observation, not a predictive result; the Braun/CheckMate 025 null finding must be reported explicitly.
5. **Retrospective, fully computational.** State that no wet-laboratory experiment was performed; all mechanistic and drug-related inferences are correlational hypotheses requiring future functional validation.
6. **No overstatement of small cohorts.** GSE29609 is underpowered and non-significant; GSE167573 is non-ccRCC. Neither may be presented as successful external validation. The primary external validation is E-MTAB-1980 only.
7. **Mixed coefficient signs are conditional.** Individual positive/negative coefficients reflect adjusted associations conditional on the other signature members; the risk score as a whole, not any single gene, is the prognostic unit.
8. **DLAT direction in this model.** In M2, DLAT carries a negative coefficient (HR 0.905 per the M2 coefficient table); do not describe DLAT as a high-risk gene. Its protective-direction association in this model should be reported as an adjusted, cohort-specific association, consistent with published ccRCC observations that low DLAT expression tracks poorer prognosis and a suppressive infiltrate (see reviewer-response file, R2).

---

## 3. Prohibited / avoided wording → approved substitutes

| # | Avoid (old framing) | Approved substitute | Rationale |
|---|---|---|---|
| W1 | "cuproptosis-dominated signature" | "single-cell-anchored immunosuppressive TAM signature retaining DLAT" | Only one cuproptosis gene survives selection |
| W2 | "cuproptosis-driven signature" | "signature associated with an immunosuppressive microenvironment" | No causal evidence; avoid drive/cause verbs |
| W3 | "cuproptosis–TAM signature" / "cuproptosis-associated TAM signature" | "single-cell-anchored TAM signature retaining the cuproptosis marker DLAT" | Cuproptosis is a retained marker, not the axis |
| W4 | "cuproptosis-related immune signature" | "immunosuppressive TAM prognostic signature" | New headline identity is the TAM/immune axis |
| W5 | "copper-death signature" | "signature retaining the lipoylated TCA protein DLAT" | Avoid program-level claim |
| W6 | "six cuproptosis genes" | "one cuproptosis anchor gene, DLAT" | Panel membership per M2 provenance |
| W7 | "predicts/stratifies immunotherapy response" | "stratifies prognosis and reflects immune contexture; does not predict ICB response" | Braun analysis is null |
| W8 | "DLAT promotes tumour progression" | "DLAT expression carries an adjusted negative coefficient in this model" | Conditional coefficient, not a causal effect |
| W9 | "we validated in three independent cohorts" | "we validated externally in E-MTAB-1980; GSE29609 and GSE167573 are secondary/exploratory" | Honest cohort accounting |
| W10 | "functional cuproptosis program in TAMs" | "a modest cuproptosis-related expression background in tumour macrophages" | ScRNA cuproptosis score does not co-vary with macrophage pseudotime (ρ = 0.052, p = 0.393) |
| W11 | "mechanistic cuproptosis signature" | "prognostic and biological-contexture signature" | No wet-lab or causal mechanistic data |
| W12 | "the signature comprises macrophage genes" | "the signature is anchored in suppressive TAM markers and also includes exhausted-CD8, CAF, and epithelial DEGs" | Transparent panel composition |

---

## 4. Section-by-section old → new clause mapping

> Each row quotes the old clause from `manuscript_draft.md` (superseded 13-gene model) and gives the approved replacement. Where a clause carries model-specific statistics, see §5 for the number swap.

### 4.1 Title and running title

| Location | Old wording | New wording |
|---|---|---|
| Title | "Integrated single-cell and bulk transcriptomics identifies a cuproptosis-associated immunosuppressive tumor-associated macrophage signature for prognosis in clear cell renal cell carcinoma" | "Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma" |
| Running title | "A cuproptosis-associated TAM signature in ccRCC" | "A single-cell-anchored TAM signature retaining DLAT in ccRCC" |

### 4.2 Abstract

| # | Old wording | New wording |
|---|---|---|
| A1 (Background) | "…immunosuppressive tumour-associated macrophages (TAMs) and altered copper metabolism are increasingly implicated. Cuproptosis, a copper-dependent form of regulated cell death coupled to mitochondrial lipoylated tricarboxylic acid (TCA) cycle proteins, has not been integrated with the single-cell landscape of immunosuppressive myeloid cells for prognostic modelling in ccRCC." | "…immunosuppressive tumour-associated macrophages (TAMs) and the suppressive microenvironment they build are increasingly implicated in ccRCC prognosis. Whether single-cell-anchored suppressive myeloid programs can be translated into a reproducible bulk prognostic signature — while retaining a single cuproptosis-related marker, DLAT — has not been systematically evaluated in ccRCC." |
| A2 (Methods) | "…Cell–cell communication (CellChat) and monocle3 trajectory analysis were used to define suppressive TAM states and build a 242-gene candidate pool. In 532 TCGA-KIRC tumours…" | Keep the single-cell workflow: program scores are the sparse column mean of log-normalized expression per gene set (Matrix::colMeans; AddModuleScore was avoided because it stalled on the large v5 object; UCell was not used), two public atlases, 32 samples, 77,623 cells; CellChat; monocle3; 1,385-gene candidate pool. State that the bulk Cox/LASSO/multivariable pipeline yielded the fixed-coefficient 12-gene M2 signature; cohort sizes per §1.3. |
| A3 (Results — panel composition) | "A 13-gene signature comprising six cuproptosis genes (FDX1, DLAT, DLD, DLST, SLC31A1, ATP7B) and seven suppressive TAM genes (C1QA, C1QB, MRC1, VSIG4, MARCO, LGMN, IL2RA) was derived." | "A 12-gene signature was derived, anchored in single-cell-identified suppressive TAM markers and supplemented by exhausted-CD8, suppressive-CAF, and epithelial tumour DEGs; among the curated cuproptosis reference genes, only DLAT was retained (LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, DLAT, DPEP1, SLC6A3, ALDOB, LILRA4)." |
| A4 (Results — performance) | "High risk predicted adverse overall survival (OS; log-rank p = 4.2 × 10⁻¹⁴)… AUCs 0.766, 0.742, 0.743… HR 1.96, 95% CI 1.57–2.45… reproduced in E-MTAB-1980 (p = 0.005; C-index 0.688)." | Replace with M2 figures from §1.3: unadjusted KM/ROC on 532/175 (p = 1.31 × 10⁻¹⁴; AUC 0.788/0.732/0.761); multivariable complete-case HR 1.933 (95% CI 1.577–2.369, p = 2.24 × 10⁻¹⁰); E-MTAB-1980 p = 0.000542, C-index 0.745. |
| A5 (Results — ICB) | "Risk correlated positively with checkpoint expression, whereas the signature did not discriminate immune-checkpoint-inhibitor response in CheckMate 025." | Retain this sentence unchanged in substance: high risk correlated positively with checkpoint expression, but the signature did not discriminate ICB benefit or objective response in CheckMate 025 (AUC ≈ 0.5). |
| A6 (Conclusions) | "A reproducible cuproptosis-associated immunosuppressive TAM signature stratifies ccRCC prognosis and reflects an immune-suppressive microenvironment, but does not by itself predict checkpoint-inhibitor response." | "A reproducible, single-cell-anchored immunosuppressive TAM signature retaining the cuproptosis marker DLAT stratifies ccRCC prognosis and reflects an immune-suppressive microenvironment, but does not by itself predict checkpoint-inhibitor response." |
| A7 (Keywords) | "clear cell renal cell carcinoma; cuproptosis; copper; tumor-associated macrophage; single-cell RNA sequencing; prognostic signature; immune microenvironment" | "clear cell renal cell carcinoma; tumor-associated macrophage; immunosuppressive microenvironment; single-cell RNA sequencing; prognostic signature; DLAT; cuproptosis marker" |

### 4.3 Introduction

| # | Old wording | New wording |
|---|---|---|
| I1 | "Parallel work has refocused attention on trace-metal metabolism in copper… Cuproptosis, a regulated, copper-triggered cell-death mechanism…" | Keep a brief, factual paragraph on cuproptosis biology (Tsvetkov et al.) as background, but frame it as one metabolic contexture among several; do not set up cuproptosis as the study's primary mechanism. |
| I2 | "Because ccRCC is characterised by profound metabolic and mitochondrial reprogramming, cuproptosis-related genes are plausible, yet largely unexplored, components of its biology." | "Because ccRCC is characterised by profound immune and metabolic reprogramming, suppressive myeloid states and their niche interactions are plausible targets for transcriptomic prognostic modelling." |
| I3 | "…we first map cell-state programs—including a curated cuproptosis program—across more than one hundred thousand ccRCC single cells…" | "We first map cell-state programs—including a curated cuproptosis program as one metabolic background—across more than one hundred thousand ccRCC single cells, resolve suppressive TAM subpopulations… and assemble a candidate gene pool." |
| I4 | Study-aim sentence ending: "…we explicitly test its relationship to checkpoint expression and ICI response." | Retain; add that the final panel was selected as a transparent, reproducible model whose claims are matched to the evidence, including explicit reporting of null ICB findings. |

### 4.4 Results

| # | Location | Old wording | New wording |
|---|---|---|---|
| R1 | 2.5 candidate pool | "…the 12 curated cuproptosis genes, and the 16-gene TAM-M2 program." | Keep the pool construction; describe the 12 cuproptosis genes as the reference program screened within the universe, not as retained panel members. |
| R2 | 2.6 WGCNA | "These network-level relationships independently support a link between cuproptosis-related transcriptional structure and aggressive ccRCC." | Re-label as an interpretive, hypothesis-generating network; module eigengene associations with a cuproptosis score are descriptive, and WGCNA did not dictate panel membership. |
| R3 | 2.7 panel title | "A 13-gene signature derived by Cox and LASSO regression" | "A 12-gene, single-cell-anchored signature derived by univariable Cox screening, LASSO Cox, and multivariable Cox regression" |
| R4 | 2.7 composition | "The final signature balanced six cuproptosis genes (FDX1, DLAT, DLD, DLST, SLC31A1, ATP7B) and seven suppressive-TAM genes (C1QA, C1QB, MRC1, VSIG4, MARCO, LGMN, IL2RA)." | "The final 12-gene panel traces to four evidence streams: suppressive TAM markers, exhausted-CD8 markers, suppressive-CAF markers, and epithelial tumour DEGs; only DLAT belongs to the curated cuproptosis reference set. Per-gene provenance and coefficients are given in Table X / Supp Table X." |
| R5 | 2.7 per-gene HRs | "IL2RA (HR 1.84), VSIG4 (HR 1.72), and DLST (HR 1.31)… DLAT (HR 0.65), MRC1 (HR 0.70), and LGMN (HR 0.74)…" | Replace with the M2 per-gene HRs from `bulk_signature_M2_coefficients.csv`; retain the explanation that mixed signs are conditional adjusted associations. |
| R6 | 2.8 TCGA performance | All old 13-gene numbers (532/175; p = 4.2 × 10⁻¹⁴; DSS/PFI p-values; AUC 0.766/0.742/0.743; HR 1.96, 1.57–2.45) | Replace with M2 TCGA figures per §1.3; DSS/PFI associations and nomogram details to be re-generated from the M2 model before submission. |
| R7 | 2.9 E-MTAB | "The concordance index was 0.688, and time-dependent AUCs were 0.826, 0.707, 0.682…" | "C-index 0.745; AUCs 0.826, 0.738, 0.749; KM p = 0.000542" (M2). |
| R8 | 2.9 small cohorts | Keep the honest description of GSE29609 as underpowered/non-significant and GSE167573 as non-ccRCC; update their M2 metrics (AUC3 0.351, p = 0.246) and do not reclassify either as validation. |

### 4.5 Discussion

| # | Location | Old wording | New wording |
|---|---|---|---|
| D1 | Opening | "…derive a compact 13-gene signature that combines cuproptosis machinery with immunosuppressive tumour-associated macrophage genes." | "…derive a compact 12-gene, single-cell-anchored immunosuppressive TAM signature that retains one cuproptosis marker, DLAT, alongside suppressive-CD8, CAF, and epithelial DEGs." |
| D2 | 3.1 title | "Single-cell anchoring distinguishes the model from existing cuproptosis signatures" | "Single-cell anchoring distinguishes the model from existing bulk-derived prognostic signatures" |
| D3 | 3.2 title | "Biological interpretation of the 13 genes" | "Biological interpretation of the 12 genes and their provenance" |
| D4 | 3.2 cuproptosis paragraph | "The six cuproptosis genes span both the copper-delivery and the lipoylated-TCA execution arms… SLC31A1… ATP7B… FDX1… DLAT, DLD, and DLST…" | "Only DLAT, a lipoylated component of the pyruvate dehydrogenase complex, was retained from the curated cuproptosis set; the remaining panel genes trace to suppressive TAM, exhausted-CD8, suppressive-CAF, or epithelial DEG streams. DLAT should be discussed as a retained metabolic marker, not as a representative of a six-gene copper-death module." |
| D5 | 3.2 myeloid paragraph | "The seven myeloid genes are canonical markers and effectors of suppressive macrophages… C1QA/C1QB, MRC1, VSIG4, MARCO, LGMN, IL2RA." | Describe the actual M2 markers by stream (TAM: LUCAT1, HJURP, DPEP1, LILRA4, and shared CD8/TAM genes AURKB, TROAP; CD8: XCL1, TPSB2; CAF: SLC6A3; epithelial: MT1G, ALDOB), and note that several genes are shared across suppressive states rather than macrophage-exclusive. |
| D6 | 3.2 causal caution | "…cuproptosis-related transcription is an associated metabolic background… our data do not establish that cuproptosis causes that polarisation." | Retain and strengthen: the single-cell cuproptosis score does not co-vary with macrophage pseudotime (ρ = 0.052, p = 0.393), so no causal role for copper biology in TAM polarisation is claimed; DLAT's cohort-specific negative coefficient is likewise an adjusted association. |
| D7 | 3.3 | Keep the prognosis-vs-prediction argument in full; this is a core honest-claim section. | Ensure the null Braun result is presented as an explicit boundary, not a limitation to be explained away. |
| D8 | 3.4 Limitations | Keep the five limitation families; update the gene-model wording; add that panel membership was selected on a biology-constrained single-cell universe, which limits discovery of genes outside that universe. |
| D9 | 3.5 Conclusions | "A reproducible, single-cell-anchored 13-gene cuproptosis–TAM signature…" | "A reproducible, single-cell-anchored 12-gene TAM signature retaining DLAT identifies ccRCC patients at high risk of adverse outcomes…" |

### 4.6 Conclusions (standalone section)

| Old wording | New wording |
|---|---|
| "…we derived a reproducible 13-gene cuproptosis-associated immunosuppressive TAM signature that strongly stratifies prognosis, remains independent of standard clinicopathological factors, and is validated on an independent platform…" | "By anchoring bulk prognostic modelling in the single-cell biology of ccRCC, we derived a reproducible 12-gene, single-cell-anchored immunosuppressive TAM signature retaining the cuproptosis marker DLAT. It stratifies prognosis in TCGA-KIRC, remains associated after adjustment for standard clinicopathological factors, and reproduces on the independent E-MTAB-1980 platform, while characterising a checkpoint-rich, immune-suppressive microenvironment." |
| "The signature does not predict checkpoint-inhibitor response…" | Retain verbatim in substance; add that its appropriate role is risk stratification and biological characterisation, not treatment selection. |

### 4.7 Methods

| # | Old wording | New wording |
|---|---|---|
| M1 | 4.7 / 4.12 candidate pool and signature gene counts | Update the number of retained non-zero genes from 13 to 12; state the M2 universe (biology-focused candidate pool intersected with DEG/immune/Cox evidence) and that DLAT was the sole retained anchor from the curated cuproptosis set. |
| M2 | 4.12 "the model at lambda.min retained 13 non-zero genes" | "the model at lambda.min retained 12 non-zero genes; a multivariable Cox model on these 12 standardised genes provided the fixed coefficients." |
| M3 | Methods wording about cuproptosis anchor genes | Keep the reference-set description (copper transport vs lipoylated TCA execution, per Tsvetkov et al.), but clarify that reference-set genes define the screened program, and only DLAT entered the final panel. |
| M4 | Single-cell program scoring | Describe scores as the sparse column mean of log-normalized expression (scale factor 10,000) across genes present in each set (Matrix::colMeans); state that Seurat's AddModuleScore was avoided because it stalled on the large v5 object. Do not name UCell, rank-based scoring, or AddModuleScore as a scoring method actually used; note that mean scores are sensitive to dropout and gene-set composition. |

---

## 5. Statistic swap checklist (old 13-gene → M2)

### 5.1 Numbers to verify before manuscript rewrite

| Item | Old 13-gene figure (`manuscript_draft.md`) | M2 source figure | Action |
|---|---|---|---|
| Training cohort n / events | 532 tumours / 175 events | Unadjusted KM/ROC: 532 / 175 (`bulk_risk_km.csv`, `bulk_risk_timeroc.csv`); multivariable complete cases: 522 / 173 (ten excluded for missing age/sex/stage/grade; `bulk_risk_cox_multivariable.csv`) | Present both cohorts transparently; do not average the two, and do not pair the 522/173 complete-case model with the KM/ROC statistics. |
| TCGA OS KM p | 4.2 × 10⁻¹⁴ | 1.31 × 10⁻¹⁴ | Replace on the 532/175 OS cohort |
| TCGA AUC 1/3/5 y | 0.766 / 0.742 / 0.743 | 0.788 / 0.732 / 0.761 | Replace on the 532/175 OS cohort |
| Multivariable risk-score HR | 1.96 (95% CI 1.57–2.45), p = 2.3 × 10⁻⁹ | HR 1.933 (95% CI 1.577–2.369), p = 2.24 × 10⁻¹⁰, on 522 complete cases | Do not reuse the old CI; the M2 CI is fixed from the multivariable Cox object. |
| DSS / PFI KM p | 5.3 × 10⁻¹⁴ / 5.9 × 10⁻⁹ | Re-run/extract from the M2 object | Report only values present in the final M2 audit |
| E-MTAB n / events | 101 / 23 | 101 / 23 | Keep |
| E-MTAB KM p | 0.0050 | 0.000542 | Replace |
| E-MTAB C-index | 0.688 | 0.745 | Replace |
| E-MTAB AUC 1/3/5 y | 0.826 / 0.707 / 0.682 | 0.826 / 0.738 / 0.749 | Replace |
| GSE29609 | C-index 0.61, p = 0.62, CI 0.45–0.76 | AUC3 0.351, KM p = 0.246; inverted direction | Replace with M2 metrics; keep underpowered framing |
| GSE167573 | p = 0.011, exploratory | Non-ccRCC, exploratory only | Keep exploratory framing; replace AUC3 with 0.512 if reported |
| Braun Benefit / ORR AUC | 0.518 / 0.498 | 0.562 (p = 0.078) / 0.486 (p = 0.860) | Replace; retain null conclusion |
| Braun PFS Cox HRs | Nivo 1.07 (p = 0.41); EVE 1.05 (p = 0.70); all 1.07 (p = 0.33) | Extract M2 arm-level Cox results from the final M2 Braun object | Replace only after extraction; null conclusion unchanged |

### 5.2 Gene-list hygiene checklist

- [ ] Remove every old 13-gene panel member that is not in M2: C1QA, C1QB, MRC1, VSIG4, MARCO, LGMN, IL2RA, FDX1, DLD, DLST, SLC31A1, ATP7B.
- [ ] Add the M2-only members wherever panel composition is listed: LUCAT1, MT1G, XCL1, AURKB, HJURP, TROAP, TPSB2, DPEP1, SLC6A3, ALDOB, LILRA4.
- [ ] Keep DLAT in the panel list and mark it as the sole cuproptosis anchor.
- [ ] Per-gene HR/CI/p/FDR must come from `bulk_signature_M2_coefficients.csv`, not from the old 13-gene coefficient table.

---

## 6. Preserved honest-claims constraints (do not soften in any document)

1. **No wet-lab validation.** The study is retrospective and computational; functional effects of the signature genes and any causal role of copper biology in TAM polarisation remain to be tested experimentally.
2. **Correlation ≠ causation.** No mechanistic claim beyond association is supported; CellChat, pseudotime, and co-expression analyses are descriptive/exploratory.
3. **ICB null result.** The signature does not discriminate benefit or objective response under nivolumab/everolimus and does not associate with PFS in CheckMate 025; it is not presented as a predictive biomarker.
4. **Small-cohort boundaries.** GSE29609 is event-limited and non-significant; GSE167573 is TFE3-translocation RCC, not ccRCC.
5. **Proxy immune scores.** TIDE-like dysfunction/exclusion scores are reference-based ssGSEA proxies, not the official TIDE score; no deconvolution-based immune estimate was run offline.
6. **Drug sensitivity.** Any drug-target expression association is descriptive only; no IC50 imputation was performed because the required training data were unavailable.
7. **Generalisation.** The fixed formula should be recalibrated before application to assay platforms substantially different from those evaluated here.
8. **Reference traceability.** Every in-text citation must have a confirmed PMID/DOI; no reference may be added without individual verification.

---

## 7. Quick reference: approved one-line descriptors

- Title: *Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma*
- Running title: *A single-cell-anchored TAM signature retaining DLAT in ccRCC*
- Abstract descriptor: *a 12-gene, single-cell-anchored immunosuppressive TAM signature retaining the cuproptosis marker DLAT*
- Methods descriptor: *a fixed-coefficient 12-gene Cox/LASSO signature selected from a single-cell-anchored candidate pool; only DLAT derives from the curated cuproptosis reference set*
- Limitations descriptor: *retrospective, fully computational, with no functional validation; prognostic and contexture marker only, not an ICB predictive biomarker*
