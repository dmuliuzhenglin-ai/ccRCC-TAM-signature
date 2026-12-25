#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M2 final-model provenance: trace each of the 12 M2 genes to the scRNA candidate pool."""
import csv, os, sys

POOL = r"D:\KIRC_IJMS\results\tables\scrna_candidate_gene_pool.csv"
M2   = r"D:\KIRC_IJMS\results\tables\bulk_signature_M2_coefficients.csv"
OUT  = r"D:\KIRC_IJMS\results\tables\bulk_M2_gene_provenance.csv"

def read_csv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

pool_rows = read_csv(POOL)
pool = {r["gene"].strip().upper(): r for r in pool_rows}
m2_rows = read_csv(M2)

ANCHORS = {"SLC31A1","ATP7A","ATP7B","ATOX1","FDX1","LIAS","LIPT1",
           "DLAT","DLD","DLST","PDHA1","PDHB"}

out_rows = []
missing = []
for r in m2_rows:
    g = r["gene"].strip().upper()
    p = pool.get(g)
    if p is None:
        missing.append(g)
        out_rows.append({
            "gene": g, "in_candidate_pool": "NO", "evidence": "",
            "source_cluster": "", "cuproptosis_relation": "",
            "is_anchor": "YES" if g in ANCHORS else "NO",
            "M2_coef": r.get("coef",""), "M2_HR": r.get("HR","")})
    else:
        out_rows.append({
            "gene": g, "in_candidate_pool": "YES",
            "evidence": p.get("evidence",""),
            "source_cluster": p.get("source_cluster",""),
            "cuproptosis_relation": p.get("cuproptosis_relation",""),
            "is_anchor": "YES" if g in ANCHORS else "NO",
            "M2_coef": r.get("coef",""), "M2_HR": r.get("HR","")})

fields = ["gene","in_candidate_pool","is_anchor","cuproptosis_relation",
          "evidence","source_cluster","M2_coef","M2_HR"]
with open(OUT, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for row in out_rows:
        w.writerow(row)

print("candidate_pool_size =", len(pool))
print("M2_n_genes =", len(m2_rows))
print("traceable =", len(m2_rows)-len(missing), " missing =", missing)
print("anchors_in_M2 =", [r["gene"] for r in out_rows if r["is_anchor"]=="YES"])
print("-"*100)
for r in out_rows:
    print(f'{r["gene"]:8s} pool={r["in_candidate_pool"]:3s} anchor={r["is_anchor"]:3s} '
          f'rel={r["cuproptosis_relation"]:28s} '
          f'evidence={r["evidence"][:60]}')
print("OUT:", OUT)
