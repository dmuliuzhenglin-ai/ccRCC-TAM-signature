# HPA IHC evidence notes — ccRCC M2 gene set

- **Prepared:** 2026-12-25
- **Source database:** Human Protein Atlas (HPA), version **v26.0** (https://www.proteinatlas.org)
- **Scope:** protein-level immunohistochemistry (IHC) orthogonal support for the M2 risk signature in clear cell renal cell carcinoma (ccRCC/KIRC).
- **Assay considered:** HPA tissue atlas (normal kidney) and pathology atlas (renal cancer); no RNA-seq or proteomics abundance used as IHC evidence.

## 1. Gene set and coverage

- The M2 model contains 12 genes. **LUCAT1** is a long non-coding RNA with no protein product; it has no HPA protein/IHC entry and was **skipped** by design.
- Protein-coding genes checked: **11**. Of these, **10** have ≥1 HPA-validated IHC antibody; the remaining gene(s) are listed under §4 as not available.
- Antibody-level records collected: **17** antibodies; normal-kidney IHC annotations: **17**; renal-cancer IHC panels: **17**.

## 2. Method

1. For each protein-coding symbol, the HPA search endpoint was queried and the exact symbol match was resolved to its Ensembl gene ID (`ENSG…`) and HPA gene page slug.
2. The normal-kidney subpage (`/tissue/kidney`) was parsed for the per-antibody HPA IHC annotation across kidney structures (Bowman's capsule, glomeruli, tubules, collecting/distal/proximal tubules, microvilli).
3. The renal-cancer subpage (`/cancer/renal+cancer`) was parsed panel by panel. Each IHC micrograph carries an HPA annotation (High / Medium / Low / Not detected), intensity, quantity, location and diagnosis in its image metadata. Counts were tallied twice: (a) adenocarcinoma tumor panels only, and (b) all HPA panels (including adjacent-normal / inflammation sections where present).
4. Antibody identifiers were taken from HPA's own assay listing (`HPA…` / `CAB…`); the image host folder suffix was cross-checked against the antibody list. No antibody number, staining tier or URL was inferred outside the HPA page content.
5. Representative micrographs were downloaded from the HPA image host for the figure; original files and the source URL map are retained in `results/hpa_source/`.
6. All pages and images were reachable at the time of collection (HTTP 200). Where HPA lacks an antibody, kidney IHC or renal-cancer panels, the field is recorded as **not available** rather than imputed.

## 3. Per-gene evidence

| Gene | Ensembl ID | Antibody | Normal kidney IHC (HPA structures) | Renal cancer IHC (tumor / all panels) | Reliability | HPA gene page |
|---|---|---|---|---|---|---|
| DLAT | ENSG00000150768 | CAB003782 | Bowman's capsule: Medium; Cells in glomeruli: Medium; Cells in tubules: not annotated; Collecting ducts: Medium; Distal tubules: High; Proximal tubules (cell body): Medium; Proximal tubules (microvilli): Not detected | adenocarcinoma tumor n=15 — High 2, Medium 11, Low 2, Not detected 0; all panels n=20 — High 2, Medium 14, Low 4, Not detected 0 | Supported | https://www.proteinatlas.org/ENSG00000150768-DLAT |
| DLAT | ENSG00000150768 | HPA040786 | Bowman's capsule: not annotated; Cells in glomeruli: Low; Cells in tubules: High; Collecting ducts: not annotated; Distal tubules: not annotated; Proximal tubules (cell body): not annotated; Proximal tubules (microvilli): not annotated | adenocarcinoma tumor n=21 — High 4, Medium 13, Low 0, Not detected 4; all panels n=21 — High 4, Medium 13, Low 0, Not detected 4 | Supported | https://www.proteinatlas.org/ENSG00000150768-DLAT |
| XCL1 | ENSG00000143184 | HPA057725 | Cells in glomeruli: Not detected; Cells in tubules: Medium | adenocarcinoma tumor n=18 — High 0, Medium 1, Low 0, Not detected 17; all panels n=18 — High 0, Medium 1, Low 0, Not detected 17 | Approved | https://www.proteinatlas.org/ENSG00000143184-XCL1 |
| AURKB | ENSG00000178999 | CAB005862 | Cells in glomeruli: Not detected; Cells in tubules: Low | adenocarcinoma tumor n=16 — High 0, Medium 0, Low 8, Not detected 8; all panels n=21 — High 0, Medium 3, Low 8, Not detected 10 | Enhanced | https://www.proteinatlas.org/ENSG00000178999-AURKB |
| HJURP | ENSG00000123485 | HPA008436 | Cells in glomeruli: Not detected; Cells in tubules: Medium | adenocarcinoma tumor n=18 — High 0, Medium 0, Low 6, Not detected 12; all panels n=24 — High 0, Medium 0, Low 6, Not detected 18 | Uncertain | https://www.proteinatlas.org/ENSG00000123485-HJURP |
| TROAP | ENSG00000135451 | HPA044102 | Cells in glomeruli: Low; Cells in tubules: Medium | adenocarcinoma tumor n=22 — High 0, Medium 0, Low 2, Not detected 20; all panels n=22 — High 0, Medium 0, Low 2, Not detected 20 | Uncertain | https://www.proteinatlas.org/ENSG00000135451-TROAP |
| TPSB2 | ENSG00000197253 | HPA049153 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=20 — High 0, Medium 0, Low 0, Not detected 20; all panels n=21 — High 0, Medium 0, Low 0, Not detected 21 | Supported | https://www.proteinatlas.org/ENSG00000197253-TPSB2 |
| TPSB2 | ENSG00000197253 | HPA049554 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=19 — High 0, Medium 0, Low 0, Not detected 19; all panels n=20 — High 0, Medium 0, Low 0, Not detected 20 | Supported | https://www.proteinatlas.org/ENSG00000197253-TPSB2 |
| DPEP1 | ENSG00000015413 | HPA009426 | Bowman's capsule: not annotated; Cells in glomeruli: Not detected; Cells in tubules: High; Collecting ducts: not annotated; Distal tubules: not annotated; Proximal tubules (cell body): not annotated; Proximal tubules (microvilli): not annotated | adenocarcinoma tumor n=24 — High 0, Medium 0, Low 0, Not detected 24; all panels n=24 — High 0, Medium 0, Low 0, Not detected 24 | Enhanced | https://www.proteinatlas.org/ENSG00000015413-DPEP1 |
| DPEP1 | ENSG00000015413 | HPA012783 | Bowman's capsule: Not detected; Cells in glomeruli: Not detected; Cells in tubules: not annotated; Collecting ducts: Not detected; Distal tubules: Not detected; Proximal tubules (cell body): Medium; Proximal tubules (microvilli): High | adenocarcinoma tumor n=17 — High 0, Medium 0, Low 0, Not detected 17; all panels n=23 — High 0, Medium 0, Low 0, Not detected 23 | Enhanced | https://www.proteinatlas.org/ENSG00000015413-DPEP1 |
| SLC6A3 | ENSG00000142319 | CAB016249 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=23 — High 0, Medium 0, Low 0, Not detected 23; all panels n=23 — High 0, Medium 0, Low 0, Not detected 23 | Enhanced | https://www.proteinatlas.org/ENSG00000142319-SLC6A3 |
| SLC6A3 | ENSG00000142319 | CAB078172 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=22 — High 0, Medium 2, Low 0, Not detected 20; all panels n=22 — High 0, Medium 2, Low 0, Not detected 20 | Enhanced | https://www.proteinatlas.org/ENSG00000142319-SLC6A3 |
| SLC6A3 | ENSG00000142319 | HPA012763 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=22 — High 0, Medium 0, Low 0, Not detected 22; all panels n=22 — High 0, Medium 0, Low 0, Not detected 22 | Enhanced | https://www.proteinatlas.org/ENSG00000142319-SLC6A3 |
| ALDOB | ENSG00000136872 | CAB020827 | Cells in glomeruli: Not detected; Cells in tubules: High | adenocarcinoma tumor n=22 — High 0, Medium 16, Low 6, Not detected 0; all panels n=24 — High 0, Medium 18, Low 6, Not detected 0 | Enhanced | https://www.proteinatlas.org/ENSG00000136872-ALDOB |
| ALDOB | ENSG00000136872 | HPA002198 | Cells in glomeruli: Not detected; Cells in tubules: High | adenocarcinoma tumor n=24 — High 0, Medium 0, Low 0, Not detected 24; all panels n=24 — High 0, Medium 0, Low 0, Not detected 24 | Enhanced | https://www.proteinatlas.org/ENSG00000136872-ALDOB |
| ALDOB | ENSG00000136872 | HPA073201 | Cells in glomeruli: Not detected; Cells in tubules: High | adenocarcinoma tumor n=21 — High 0, Medium 8, Low 0, Not detected 13; all panels n=21 — High 0, Medium 8, Low 0, Not detected 13 | Enhanced | https://www.proteinatlas.org/ENSG00000136872-ALDOB |
| LILRA4 | ENSG00000239961 | HPA049418 | Cells in glomeruli: Not detected; Cells in tubules: Not detected | adenocarcinoma tumor n=23 — High 0, Medium 2, Low 0, Not detected 21; all panels n=23 — High 0, Medium 2, Low 0, Not detected 21 | Approved | https://www.proteinatlas.org/ENSG00000239961-LILRA4 |

## 4. Not available / excluded

- **MT1G** (ENSG00000125144): HPA lists no validated IHC antibody and no protein-level IHC micrographs for this gene; only RNA/proteomics-level data are present. Normal-kidney and renal-cancer IHC are recorded as not available.
- **LUCAT1**: lncRNA, no translated protein; excluded from protein IHC review by design (not an HPA data gap).

## 5. Interpretation caveats

- HPA staining tiers are knowledge-based expert annotations of TMA/core micrographs; they are not quantitative DAB scores and may vary between antibodies and tissue structures.
- A gene detected in normal kidney tubules may be lost in tumor; conversely weak/absent tumor staining does not by itself establish absence of expression.
- Multiple antibodies per gene may show discordant staining; all antibodies are retained in the CSV, and the figure uses one representative antibody per gene (best-tier tumor panel, HPA antibody preferred).
- Renal-cancer panels in HPA pathology atlas are kidney adenocarcinoma; adjacent-normal and inflammation cores are included in the all-panel tally and are flagged separately from tumor counts.
- This collection is descriptive orthogonal context only; it does not constitute wet-lab validation of the signature.

## 6. License and citation

- HPA IHC micrographs are © Human Protein Atlas and licensed under **Creative Commons Attribution 3.0 (CC BY 3.0)**: https://creativecommons.org/licenses/by/3.0/
- Atlas citation: Uhlén M, Fagerberg L, Hallström BM, et al. **Tissue-based map of the human proteome.** *Science.* 2015;347(6220):1260419. doi:10.1126/science.1260419.
- Website: Human Protein Atlas, v26.0, https://www.proteinatlas.org (accessed 2026-12-25).
- When reusing any micrograph in a publication, retain the HPA attribution and CC BY 3.0 notice as shown in the figure footer.

## 7. Deliverable files

- `results/tables/HPA_IHC_evidence.csv` — gene/antibody-level evidence table (normal kidney, renal cancer, URLs, notes).
- `figures/Fig_HPA_IHC.pdf` — multi-panel figure, vector PDF (cairo backend).
- `figures/Fig_HPA_IHC.png` — same figure, 300 dpi raster.
- `results/hpa_source/evidence_raw.json` — raw parsed evidence (tallies, image metadata, URLs).
- `results/hpa_source/source_map.csv` — source URL ↔ downloaded local image mapping.
- `results/hpa_source/<GENE>/` — downloaded original IHC micrographs.