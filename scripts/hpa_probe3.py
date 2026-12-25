import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]

for sub in ["tissue", "cancer"]:
    r = s.get(f"https://www.proteinatlas.org/{ensg}/{sub}", timeout=30)
    tree = lh.fromstring(r.text)
    print("#"*90)
    print(sub)
    tables = tree.xpath("//table")
    print("num tables", len(tables))
    for ti, t in enumerate(tables):
        rows = t.xpath(".//tr")
        head = " | ".join(x.strip() for x in t.xpath(".//th//text()") if x.strip())
        blob = " ".join(t.xpath(".//text()"))
        if re.search(r"kidney|renal", blob, re.I):
            print(f"\n-- table {ti} head: {head[:120]} rows={len(rows)}")
            for row in rows:
                rtext = " | ".join(x.strip() for x in row.xpath(".//text()") if x.strip())
                if re.search(r"kidney|renal", rtext, re.I):
                    print("   ROW:", rtext[:300])
