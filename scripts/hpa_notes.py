# -*- coding: utf-8 -*-
"""Generate hpa_evidence_notes.md from evidence_raw.json."""
import json, os, csv

SRC = r"D:\KIRC_IJMS\results\hpa_source"
NOTES = r"D:\KIRC_IJMS\docs\hpa_evidence_notes.md"
ev = json.load(open(os.path.join(SRC, "evidence_raw.json"), encoding="utf-8"))

TIER = ["High", "Medium", "Low", "Not detected"]

def nk_short(d):
    if not d: return "not available"
    parts = []
    for k, v in d.items():
        vv = "not annotated" if v == "-" else v
        parts.append(f"{k}: {vv}")
    return "; ".join(parts)

def rc_str(r, ab):
    rc = r["renal_cancer"]
    if not rc["available"]: return "not available"
    t = rc["tally_tumor"][ab]; a = rc["tally"][ab]; n = sum(t.values())
    return (f"adenocarcinoma tumor n={n} — High {t['High']}, Medium {t['Medium']}, Low {t['Low']}, "
            f"Not detected {t['Not detected']}; all panels n={sum(a.values())} — High {a['High']}, "
            f"Medium {a['Medium']}, Low {a['Low']}, Not detected {a['Not detected']}")

rows = []
n_ab = n_nk = n_rc = 0
genes_with_ab = 0
for g, r in ev.items():
    abls = r.get("antibodies", [])
    if abls: genes_with_ab += 1
    for ab in abls:
        n_ab += 1
        if r.get("normal_kidney", {}).get(ab): n_nk += 1
        if r["renal_cancer"]["available"]: n_rc += 1
        rows.append((g, r["ensg"], ab, nk_short(r["normal_kidney"].get(ab, {})),
                      rc_str(r, ab), r["hpa_url"], r["summary"].get("Reliability score", ""),
                      r["summary"].get("Gene description", "")))

lines = []
A = lines.append
A("# HPA IHC evidence notes — ccRCC M2 gene set\n")
A("- **Prepared:** 2026-12-25")
A("- **Source database:** Human Protein Atlas (HPA), version **v26.0** (https://www.proteinatlas.org)")
A("- **Scope:** protein-level immunohistochemistry (IHC) orthogonal support for the M2 risk signature in clear cell renal cell carcinoma (ccRCC/KIRC).")
A("- **Assay considered:** HPA tissue atlas (normal kidney) and pathology atlas (renal cancer); no RNA-seq or proteomics abundance used as IHC evidence.\n")

## 1. Gene set
A("## 1. Gene set and coverage\n")
A("- The M2 model contains 12 genes. **LUCAT1** is a long non-coding RNA with no protein product; it has no HPA protein/IHC entry and was **skipped** by design.")
A(f"- Protein-coding genes checked: **11**. Of these, **{genes_with_ab}** have ≥1 HPA-validated IHC antibody; the remaining gene(s) are listed under §4 as not available.")
A(f"- Antibody-level records collected: **{n_ab}** antibodies; normal-kidney IHC annotations: **{n_nk}**; renal-cancer IHC panels: **{n_rc}**.\n")

## 2. Method
A("## 2. Method\n")
A("1. For each protein-coding symbol, the HPA search endpoint was queried and the exact symbol match was resolved to its Ensembl gene ID (`ENSG…`) and HPA gene page slug.")
A("2. The normal-kidney subpage (`/tissue/kidney`) was parsed for the per-antibody HPA IHC annotation across kidney structures (Bowman's capsule, glomeruli, tubules, collecting/distal/proximal tubules, microvilli).")
A("3. The renal-cancer subpage (`/cancer/renal+cancer`) was parsed panel by panel. Each IHC micrograph carries an HPA annotation (High / Medium / Low / Not detected), intensity, quantity, location and diagnosis in its image metadata. Counts were tallied twice: (a) adenocarcinoma tumor panels only, and (b) all HPA panels (including adjacent-normal / inflammation sections where present).")
A("4. Antibody identifiers were taken from HPA's own assay listing (`HPA…` / `CAB…`); the image host folder suffix was cross-checked against the antibody list. No antibody number, staining tier or URL was inferred outside the HPA page content.")
A("5. Representative micrographs were downloaded from the HPA image host for the figure; original files and the source URL map are retained in `results/hpa_source/`.")
A("6. All pages and images were reachable at the time of collection (HTTP 200). Where HPA lacks an antibody, kidney IHC or renal-cancer panels, the field is recorded as **not available** rather than imputed.\n")

## 3. Per-gene evidence
A("## 3. Per-gene evidence\n")
A("| Gene | Ensembl ID | Antibody | Normal kidney IHC (HPA structures) | Renal cancer IHC (tumor / all panels) | Reliability | HPA gene page |")
A("|---|---|---|---|---|---|---|")
for g, ensg, ab, nk, rc, url, rel, desc in rows:
    A(f"| {g} | {ensg} | {ab} | {nk} | {rc} | {rel} | {url} |")
A("")

## 4. Not available
A("## 4. Not available / excluded\n")
A("- **MT1G** (ENSG00000125144): HPA lists no validated IHC antibody and no protein-level IHC micrographs for this gene; only RNA/proteomics-level data are present. Normal-kidney and renal-cancer IHC are recorded as not available.")
A("- **LUCAT1**: lncRNA, no translated protein; excluded from protein IHC review by design (not an HPA data gap).\n")

## 5. Interpretation caveats
A("## 5. Interpretation caveats\n")
A("- HPA staining tiers are knowledge-based expert annotations of TMA/core micrographs; they are not quantitative DAB scores and may vary between antibodies and tissue structures.")
A("- A gene detected in normal kidney tubules may be lost in tumor; conversely weak/absent tumor staining does not by itself establish absence of expression.")
A("- Multiple antibodies per gene may show discordant staining; all antibodies are retained in the CSV, and the figure uses one representative antibody per gene (best-tier tumor panel, HPA antibody preferred).")
A("- Renal-cancer panels in HPA pathology atlas are kidney adenocarcinoma; adjacent-normal and inflammation cores are included in the all-panel tally and are flagged separately from tumor counts.")
A("- This collection is descriptive orthogonal context only; it does not constitute wet-lab validation of the signature.\n")

## 6. License and citation
A("## 6. License and citation\n")
A("- HPA IHC micrographs are © Human Protein Atlas and licensed under **Creative Commons Attribution 3.0 (CC BY 3.0)**: https://creativecommons.org/licenses/by/3.0/")
A("- Atlas citation: Uhlén M, Fagerberg L, Hallström BM, et al. **Tissue-based map of the human proteome.** *Science.* 2015;347(6220):1260419. doi:10.1126/science.1260419.")
A("- Website: Human Protein Atlas, v26.0, https://www.proteinatlas.org (accessed 2026-12-25).")
A("- When reusing any micrograph in a publication, retain the HPA attribution and CC BY 3.0 notice as shown in the figure footer.\n")

## 7. File inventory
A("## 7. Deliverable files\n")
A("- `results/tables/HPA_IHC_evidence.csv` — gene/antibody-level evidence table (normal kidney, renal cancer, URLs, notes).")
A("- `figures/Fig_HPA_IHC.pdf` — multi-panel figure, vector PDF (cairo backend).")
A("- `figures/Fig_HPA_IHC.png` — same figure, 300 dpi raster.")
A("- `results/hpa_source/evidence_raw.json` — raw parsed evidence (tallies, image metadata, URLs).")
A("- `results/hpa_source/source_map.csv` — source URL ↔ downloaded local image mapping.")
A("- `results/hpa_source/<GENE>/` — downloaded original IHC micrographs.")

os.makedirs(os.path.dirname(NOTES), exist_ok=True)
open(NOTES, "w", encoding="utf-8").write("\n".join(lines))
print("written", NOTES, os.path.getsize(NOTES), "bytes")
