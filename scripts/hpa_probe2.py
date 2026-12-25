import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]  # ENSG00000150768-DLAT

for sub in ["tissue", "cancer"]:
    url = f"https://www.proteinatlas.org/{ensg}/{sub}"
    r = s.get(url, timeout=30)
    print("="*80)
    print(sub, r.status_code, r.url, len(r.text))
    tree = lh.fromstring(r.text)
    # antibody ids
    abs_ = sorted(set(tree.xpath("//*[contains(@id,'HPA') or contains(@id,'CAB')]/@id") +
                      tree.xpath("//a[contains(@href,'antibody')]/@href")))
    print("antibody-ish:", abs_[:20])
    # dump text occurrences around kidney/renal
    txt = r.text
    for kw in ["Kidney", "kidney", "Renal", "renal", "Kidney cancer", "renal cancer"]:
        idx = txt.find(kw)
        print(f"  {kw!r} first idx {idx}")
