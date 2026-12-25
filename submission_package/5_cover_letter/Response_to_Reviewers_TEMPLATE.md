# Response to Reviewers — Template

**Manuscript:** [Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma]
**Journal:** [IJMS / other]
**Round:** [Initial submission / Revision 1]
**Date:** [YYYY-MM-DD]

> How to use this file
> - Bracketed items `[ ]` are placeholders to complete before submission; do not leave brackets in the final letter.
> - Numerical statements must be matched to the final M2 model outputs (see `docs/terminology_framework.md` §1.3 and §5). Any M2 95% CI or arm-level Cox result that has not yet been extracted must be inserted from the final M2 audit before responding.
> - Tone: professional, restrained, evidence-matched. We thank the reviewer, answer the specific point, separate what our data show from what remains a hypothesis, and avoid defending claims the evidence does not support.
> - Each issue below lists: (i) typical reviewer concern; (ii) proposed response; (iii) evidence already in the study; (iv) alternative molecular evidence or light-touch re-analysis that could be added; (v) what this study cannot provide, and the evidence-based boundary; (vi) the corresponding open problem to record in the Discussion.

---

## R1. Wet-laboratory / functional validation is missing

### R1.1 Typical reviewer comment

> *The authors derive a prognostic signature from public transcriptomic data but provide no experimental validation (cell lines, organoids, knockdown/overexpression, protein measurement, or tissue staining). Functional relevance of the panel genes and of the proposed macrophage/copper axis is therefore unproven. Why should the results be accepted without wet-lab confirmation?*

### R1.2 Proposed response

We thank the reviewer for this comment. We agree that functional perturbation is the decisive test of mechanism, and we have not performed any wet-laboratory experiment in this study. The present work is a **retrospective, fully computational prognostic and immune-contexture analysis** built exclusively on public single-cell and bulk transcriptomic cohorts; its claims are deliberately restricted to reproducible prognostic association and descriptive microenvironment characterisation. The manuscript now states this scope explicitly in the Abstract, Methods, and Limitations, and every mechanistic or drug-related inference is framed as a hypothesis requiring future experimental validation, not as an established effect.

We would respectfully note that computational signature studies in ccRCC and other tumours are routinely evaluated on the strength of their transparent design, internal discrimination, and independent-platform validation; wet-lab validation is typically reported in a separate, follow-up experimental study. Our contribution provides the reproducible substrate for such experiments: a fixed-coefficient, publicly traceable 12-gene model with an explicit candidate universe, fixed seed, versioned public data, and a documented analysis pipeline.

### R1.3 Evidence already in our data

- The panel was selected from a biology-constrained, single-cell-anchored candidate pool rather than an unconstrained genome-wide association screen; each gene traces to an identifiable single-cell state or a tumour-vs-normal DEG stream (provenance table, M2).
- Prognostic association is reproduced on an independent, differently platformed cohort (E-MTAB-1980, Agilent microarray), reducing the likelihood that the signal is a training-cohort or platform artefact.
- The single-cell component independently identifies suppressive TAM subclusters, an expanded communication network, and a late-pseudotime suppressive trajectory, which converge with the bulk checkpoint-expression associations.

### R1.4 Alternative molecular evidence / light-touch checks already performed or available

- **Protein-level cross-resource check:** We compared panel-gene detection against the Human Protein Atlas (HPA v26.0). Of the eleven protein-coding panel genes, ten had at least one validated immunohistochemistry antibody; MT1G lacked a validated antibody, and LUCAT1 is a lncRNA without protein annotation. This is descriptive cross-resource consistency only, not functional proof.
- **Independent single-cell projection:** The suppressive TAM program was projected in a leave-one-dataset-out design across GSE207493 and GSE159115, without joint integration. Suppressive TAM enrichment in ccRCC was reproduced in both directions (OR 64.5 and 49.4). The single-cell 12-gene mean score was higher in normal-adjacent cells in both projections; this cannot be equated with the bulk high-risk score.
- **Multi-omics concordance:** Where public ccRCC proteomic or phosphoproteomic cohorts are available, checking whether the panel genes' transcriptomic ordering agrees with protein abundance remains an optional, descriptive cross-omics check.

### R1.5 What this study cannot provide (boundary)

We cannot report knockdown/knockout, rescue, co-culture, organoid, in vivo, or drug-sensitivity experiments, and we do not claim that any panel gene drives tumour growth, macrophage polarisation, or treatment response. These remain open experimental questions.

### R1.6 Open problem to annotate in the Discussion

> *Future work should test experimentally whether perturbing individual panel genes (or their upstream regulators) alters suppressive macrophage state, tumour cell viability, or immune co-culture behaviour, and whether protein-level measurements in independent tumour tissue agree with the transcriptomic ordering reported here.*

---

## R2. Mechanistic causality: does cuproptosis / DLAT drive TAM polarisation or prognosis?

### R2.1 Typical reviewer comment

> *The manuscript appears to link copper metabolism / cuproptosis to an immunosuppressive macrophage phenotype and to adverse outcome. Is this an established causal relationship? Does DLAT mechanistically drive the suppressive state? The trajectory and communication analyses cannot establish causality.*

### R2.2 Proposed response

We thank the reviewer for pressing on this distinction, and we agree that our data do not establish causation. The study identifies **associations** between the risk score, checkpoint expression, and the suppressive TAM microenvironment; it does not show that cuproptosis, DLAT, or copper transport causes macrophage polarisation, immune suppression, or adverse survival. The wording has been revised throughout to use association language ("associated with", "retained in", "co-varies with") and to remove drive/cause/induce/promote verbs.

Two observations bound the mechanistic claim in our own data:

1. In the single-cell trajectory analysis, the suppressive TAM-M2 program rises along pseudotime (Spearman ρ = 0.703, p = 2.18 × 10⁻⁴²), whereas the cuproptosis score does not co-vary with macrophage pseudotime (ρ = 0.052, p = 0.393). This indicates that copper-related expression is a modest background signal in these macrophages, not the program tracking the polarisation trajectory.
2. In the final panel, only **DLAT** was retained from the curated 12-gene cuproptosis reference set; the remaining eleven genes trace to suppressive TAM, exhausted-CD8, suppressive-CAF, or epithelial DEG streams. The signature is therefore an immunosuppressive TAM-oriented model, not a copper-death module.

DLAT itself carries a negative (protective-direction) adjusted coefficient in the M2 multivariable model; this is a conditional association among co-expressed genes, not evidence that DLAT is protective or harmful in isolation. Published ccRCC reports have associated lower DLAT expression with poorer prognosis and a suppressive infiltrate, which is consistent in direction with our adjusted result, but this cross-reference does not constitute a mechanistic demonstration.

### R2.3 Evidence already in our data

- Pseudotime and program-correlation results described above; CellChat network expansion as a descriptive interaction summary; checkpoint–risk correlations in bulk tumours.
- Explicit reporting of the null ICB result (R3), which further argues against reading the risk score as a treatment-perturbation biomarker.

### R2.4 Alternative evidence / light-touch checks that could be added

- Correlation of DLAT expression with individual suppressive-macrophage markers and copper-homeostasis genes in bulk and scRNA data, reported as descriptive co-expression patterns.
- Cross-check of DLAT abundance in public protein-level resources (HPA), again descriptive only.

### R2.5 What this study cannot provide (boundary)

No perturbation experiment, copper-chelation or lipoylation assay, rescue experiment, or causal inference design (e.g., treatment-by-biomarker interaction) is available here. Monocle3 trajectories, CellChat interactions, and co-expression modules are observational and do not establish direction or mechanism.

### R2.6 Open problem to annotate in the Discussion

> *Whether DLAT and broader copper homeostasis/lipoylation state participate functionally in suppressive TAM programming in ccRCC remains unresolved; targeted perturbation and metabolic-labelling experiments would be required to test any causal model.*

---

## R3. Sample size, external validation, and cohort generalisability

### R3.1 Typical reviewer comment

> *The training cohort is modest, the main external validation cohort is small (101 patients, 23 events), and additional cohorts were non-significant or non-ccRCC. How generalisable is the signature? Can the authors claim robust external validation?*

### R3.2 Proposed response

We thank the reviewer for this careful reading, and we have revised the manuscript to report each cohort's contribution honestly rather than grouping all datasets as "validation".

- **Internal cohort:** TCGA-KIRC (532 tumours with complete OS data, 175 deaths; KM log-rank p = 1.31 × 10⁻¹⁴; 1-, 3- and 5-year AUC 0.788, 0.732, 0.761). The multivariable Cox model was fitted on 522 complete cases with age, sex, stage and grade available (173 deaths; ten tumours excluded for missing covariates); on these cases the risk score remained associated after adjustment for age, sex, stage, and grade (adjusted HR 1.933, 95% CI 1.577–2.369, p = 2.24 × 10⁻¹⁰). The model was fitted with prespecified thresholds, a fixed seed, and LASSO shrinkage.
- **Primary external validation:** E-MTAB-1980, an independent ccRCC cohort profiled on a different Agilent microarray platform, with 101 tumours and 23 deaths. The identical fixed formula, with within-cohort standardisation, reproduced the adverse-prognosis direction and reached significance (C-index 0.745; KM p = 0.000542; AUC 0.826/0.738/0.749 at 1/3/5 years). Successful transfer to an independent platform is the strongest generalisation check available in this study.
- **Secondary cohorts:** GSE29609 (39 ccRCC tumours, 17 events) is event-limited; its point estimate is underpowered and the KM comparison did not reach significance, and the direction was inverted across all fitted models. GSE167573 (55 tumours, 10 events) is a TFE3-translocation RCC cohort, not ccRCC, and is reported as exploratory only; it cannot be used to support ccRCC conclusions.

We do not claim that the signature has been validated in a large, prospectively followed, multi-centre setting. The small external cohort and the event-limited secondary dataset are acknowledged limitations; confidence in generalisability would benefit from larger independent cohorts and standardised assays, and the fixed formula should be recalibrated before use on substantially different measurement platforms.

### R3.3 Evidence already in our data

- Independent-platform reproduction in E-MTAB-1980; transparent reporting of non-significant and non-ccRCC cohorts; prespecified analysis thresholds and public cohort provenance.

### R3.4 Alternative validation steps that could be added (light-touch, public-data only)

- Projection of the risk score onto any additional public ccRCC bulk cohort with survival annotations available at submission time, reported with its own event count and confidence interval.
- Robustness check against alternative normalisation or cutpoint rules (e.g., continuous-score Cox versus median split), provided the M2 model outputs support it.

### R3.5 What this study cannot provide (boundary)

No prospective cohort, multi-centre recruitment, clinical assay calibration, or decision-curve analysis in an independent clinical setting is available. The model is not proposed for clinical deployment on the basis of this study alone.

### R3.6 Open problem to annotate in the Discussion

> *The signature requires testing in larger, prospectively recruited, multi-centre ccRCC cohorts with standardised expression assays before any clinical use; the present external evidence is limited to one independent-platform cohort and small secondary datasets.*

---

## R4. Statistics, model selection, and overfitting

### R4.1 Typical reviewer comment

> *With a relatively small number of events and a multi-gene panel, there is a risk of overfitting. How were candidate genes selected, was the model optimised on the same data used for validation, and were optimism correction and stability assessed?*

### R4.2 Proposed response

We appreciate the opportunity to detail the modelling pipeline. Candidate selection was deliberately constrained to reduce genome-wide multiple testing and overfitting:

1. **Biology-constrained universe:** The bulk modelling input was a 1,385-gene pool assembled from single-cell-identified suppressive TAM, exhausted-CD8, Treg and CAF markers, inflammatory-state markers, the curated 12-gene cuproptosis reference set, and the TAM-M2 program, rather than an unrestricted genome-wide screen.
2. **Screening steps:** Intersection with tumour-vs-normal DEG evidence and the Cox universe; univariable Cox screening at FDR < 0.05 (documented relaxation to raw p < 0.05 where the FDR filter was empty); LASSO Cox regression (alpha = 1) with five-fold cross-validation and a fixed random seed; the model at lambda.min was retained, and the non-zero genes entered a multivariable Cox model from which fixed coefficients were obtained.
3. **Fixed coefficients and external transfer:** The per-gene training reference means and standard deviations were stored; the same fixed formula was applied to external cohorts with within-cohort standardisation. The external cohort was not used for feature selection or tuning.
4. **Adjusted association:** Multivariable Cox analysis adjusted for age, sex, stage, and grade; the risk score's coefficient is reported as an adjusted association, alongside stage and age where these were significant.

We acknowledge the residual overfitting risk: the number of events relative to panel size, correlated co-expression among suppressive-state markers, and the single training cohort mean that coefficient stability and optimism were not fully characterised. The LASSO shrinkage and independent-platform validation mitigate but do not eliminate this concern. Per-gene coefficient signs are conditional on the other signature members and should not be read as marginal effects.

### R4.3 Evidence already in our data

- Prespecified thresholds, fixed seed, versioned code and intermediate tables; independent-platform external validation; mixed-sign coefficients interpreted as conditional; negative ICB result reported without post-hoc reframing.

### R4.4 Alternative checks that could be added (light-touch, public-data only)

- Bootstrap or permutation-based stability of panel membership and coefficient signs, if the M2 audit environment supports it; optimism-corrected calibration of any nomogram.
- Sensitivity analysis: panel performance with DLAT removed, to show how much prognostic information the retained anchor contributes versus the remaining state markers.
- Comparison against a null or unrestricted candidate universe, if the reviewer considers it necessary.

### R4.5 What this study cannot provide (boundary)

No independent validation dataset was used for model tuning; no prospective calibration or clinical utility analysis (e.g., decision-curve net benefit) was performed; and the study does not claim the panel is parsimonious relative to clinical variables alone.

### R4.6 Open problem to annotate in the Discussion

> *Coefficient stability and optimism should be assessed by bootstrap resampling and in additional independent cohorts; the contribution of DLAT relative to the suppressive-state markers can be quantified by leave-one-gene-out sensitivity analysis.*

---

## R5. Cuproptosis naming and panel identity ("why call this a TAM signature if only one cuproptosis gene remains?")

### R5.1 Typical reviewer comment

> *The title and abstract appear to frame the model around cuproptosis, but only one panel gene (DLAT) belongs to the cuproptosis reference set. Is this a cuproptosis signature, a macrophage signature, or something else? Is the title overclaimed?*

### R5.2 Proposed response

We thank the reviewer for this clarification, and we have revised the framing so the panel's identity matches its actual composition. The study's organising biological program is the **single-cell-identified suppressive TAM niche**: the candidate pool was built from suppressive macrophage subclusters and their neighbouring states, and the bulk panel was selected within that pool. The retained genes span four evidence streams—suppressive TAM markers, exhausted-CD8 markers, suppressive-CAF markers, and epithelial tumour DEGs—so it is not a macrophage-exclusive panel either.

Of the curated 12-gene cuproptosis reference set (copper transport and lipoylated TCA-cycle execution machinery), **only DLAT** was retained in the final 12-gene model. Cuproptosis is therefore described as a single retained marker, not as the defining axis of the signature. The revised title and running title reflect this:

- **Title:** *Single-cell-anchored immunosuppressive tumor-associated macrophage signature retaining a cuproptosis marker (DLAT) predicts prognosis in clear cell renal cell carcinoma*
- **Running title:** *A single-cell-anchored TAM signature retaining DLAT in ccRCC*

The Results and Methods list each gene's provenance explicitly, so the reader can verify the panel's composition; the Discussion avoids grouping the eleven non-anchor genes into a copper-death module. If the Editor prefers a strictly neutral title, an alternative without the cuproptosis mention would be: *Single-cell-anchored immunosuppressive tumor-associated macrophage signature for prognosis in clear cell renal cell carcinoma*.

### R5.3 Evidence already in our data

- M2 provenance table mapping every panel gene to its single-cell cluster / DEG stream and anchor status; coefficient table; pseudotime result showing the cuproptosis score does not track the suppressive trajectory.

### R5.4 Alternative checks that could be added

- A short Results subsection or supplementary table showing panel genes by evidence stream and their overlap with the curated cuproptosis, TAM-M2, CD8-exhaustion, Treg, and CAF reference sets.
- Reporting of DLAT's expression direction in tumour vs normal and its correlation with suppressive markers, as descriptive context.

### R5.5 What this study cannot provide (boundary)

The study does not support describing the panel as a "cuproptosis signature", a "copper-death signature", or a "copper-dominated" model; those labels would overstate the one retained anchor.

### R5.6 Open problem to annotate in the Discussion

> *The contribution of the retained metabolic marker DLAT to the suppressive TAM niche, relative to the immune-state markers that dominate the panel, warrants dedicated experimental and independent-cohort examination.*

---

## R6. Cross-cutting notes for the response letter

1. **Negative findings are assets.** The null CheckMate 025 result and the non-significant GSE29609 result are reported explicitly; we should present this transparency as a strength of the study design, not as a weakness to be minimised.
2. **No reference without verification.** Any citation introduced in the response (including existing ccRCC signature studies and the Tsvetkov 2022 cuproptosis definition) must be checked for a confirmed PMID/DOI before it appears in the reference list.
3. **Match claim strength to evidence.** In every reply, distinguish: (a) observed in our public-data analysis; (b) consistent with prior literature; (c) hypothesis for future experimental work.
4. **Numbers aligned to the final M2 audit; remaining checks before sending.** The unadjusted KM/ROC analysis uses the 532 tumours with complete OS data (175 deaths; KM p = 1.31 × 10⁻¹⁴; AUC 0.788/0.732/0.761); the multivariable complete-case model uses 522 tumours (173 deaths; HR 1.933, 95% CI 1.577–2.369, p = 2.24 × 10⁻¹⁰). The Braun arm-level Cox results are extracted from the final Braun Cox table. DSS/PFI associations are reported qualitatively only, and the GSE167573 sample count should be reconciled against the final audit before submission; do not reuse the superseded 13-gene figures from the earlier draft.
