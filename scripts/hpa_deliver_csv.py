# -*- coding: utf-8 -*-
"""Build HPA_IHC_evidence.csv from evidence_raw.json."""
import json, os, csv

SRC = r"D:\KIRC_IJMS\results\hpa_source"
OUT_CSV = r"D:\KIRC_IJMS\results\tables\HPA_IHC_evidence.csv"
TIER = ["High", "Medium", "Low", "Not detected"]

ev = json.load(open(os.path.join(SRC, "evidence_raw.json"), encoding="utf-8"))

def fmt_normal(d):
    if not d: return "not available"
    parts = []
    for struct, v in d.items():
        vv = "not annotated" if v == "-" else v
        parts.append(f"{struct}: {vv}")
    return "; ".join(parts)

def fmt_rc(tally, tally_tumor):
    if not tally: return "not available"
    def line(t, prefix):
        return prefix + ", ".join(f"{k} n={t.get(k,0)}" for k in TIER)
    n_tumor = sum(tally_tumor.values())
    n_all = sum(tally.values())
    rep = max(TIER, key=lambda k: tally_tumor.get(k, 0))
    rep_n = tally_tumor.get(rep, 0)
    return (f"Tumor (adenocarcinoma, n={n_tumor}): High n={tally_tumor['High']}, "
            f"Medium n={tally_tumor['Medium']}, Low n={tally_tumor['Low']}, "
            f"Not detected n={tally_tumor['Not detected']}; majority tier: {rep} (n={rep_n}); "
            f"all HPA panels (n={n_all}): High n={tally['High']}, Medium n={tally['Medium']}, "
            f"Low n={tally['Low']}, Not detected n={tally['Not detected']}")

rows = []
for g, r in ev.items():
    abls = r.get("antibodies", [])
    desc = r.get("summary", {}).get("Gene description", "")
    reliab = r.get("summary", {}).get("Reliability score", "")
    if not abls:
        rows.append({
            "gene": g, "Ensembl_ID": r["ensg"], "antibody_ID": "not available",
            "normal_kidney_staining": "not available",
            "renal_cancer_staining": "not available",
            "tissue_type": "Normal kidney; Renal cancer (pathology atlas)",
            "HPA_url": r["hpa_url"] or "not available",
            "availability_note": f"HPA lists no validated IHC antibody for this gene; protein-level IHC assay not available. "
                                 f"Gene description: {desc}. Reliability: {reliab}. Ensembl: {r['ensembl_url']}"
        })
        continue
    for ab in abls:
        nk = r.get("normal_kidney", {}).get(ab, {})
        rc = r["renal_cancer"]
        note = (f"Reliability: {reliab}; Description: {desc}. "
                f"Normal kidney page: {r.get('normal_kidney_url','')}; "
                f"Renal cancer page: {rc['url']}; Ensembl: {r['ensembl_url']}")
        if not rc["available"]:
            rc_stain = "not available"
            note += "; No renal cancer IHC panel on HPA"
        else:
            rc_stain = fmt_rc(rc["tally"][ab], rc["tally_tumor"][ab])
        rows.append({
            "gene": g, "Ensembl_ID": r["ensg"], "antibody_ID": ab,
            "normal_kidney_staining": fmt_normal(nk),
            "renal_cancer_staining": rc_stain,
            "tissue_type": "Normal kidney; Renal cancer (pathology atlas)",
            "HPA_url": r["hpa_url"],
            "availability_note": note
        })

os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
with open(OUT_CSV, "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["gene", "Ensembl_ID", "antibody_ID",
        "normal_kidney_staining", "renal_cancer_staining", "tissue_type",
        "HPA_url", "availability_note"])
    w.writeheader(); w.writerows(rows)
print("rows:", len(rows), "->", OUT_CSV)
for row in rows:
    print(row["gene"], row["antibody_ID"], "| NK:", row["normal_kidney_staining"][:50],
          "| RC:", row["renal_cancer_staining"][:60])
