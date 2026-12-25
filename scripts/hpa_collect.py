# -*- coding: utf-8 -*-
"""Collect HPA IHC evidence for the ccRCC M2 gene set (lightweight: requests + lxml)."""
import requests, re, json, time, sys, os
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
BASE = "https://www.proteinatlas.org"
GENES = ["DLAT", "MT1G", "XCL1", "AURKB", "HJURP", "TROAP",
         "TPSB2", "DPEP1", "SLC6A3", "ALDOB", "LILRA4"]

def session():
    s = requests.Session(); s.headers.update(H); return s

def resolve(s, gene):
    """Return (ensg_slug, ensg_id, hpa_gene_url) or (None, None, None)."""
    r = s.get(f"{BASE}/search/{gene}", timeout=30)
    tree = lh.fromstring(r.text)
    links = tree.xpath("//a[contains(@href,'/ENSG')]/@href")
    for l in links:
        m = re.match(r"/(ENSG\d+)-([^/]+)", l)
        if m and m.group(2).upper() == gene.upper():
            slug = m.group(1) + "-" + m.group(2)
            return slug, m.group(1), f"{BASE}/{slug}"
    # fallback: first ENSG link
    for l in links:
        m = re.match(r"/(ENSG\d+)-([^/]+)", l)
        if m:
            slug = m.group(1) + "-" + m.group(2)
            return slug, m.group(1), f"{BASE}/{slug}"
    return None, None, None

if __name__ == "__main__":
    s = session()
    out = {}
    for g in GENES:
        slug, ensg, url = resolve(s, g)
        out[g] = {"slug": slug, "ensg": ensg, "url": url}
        print(g, "->", slug, ensg)
        time.sleep(0.5)
    print(json.dumps(out, indent=1))
