import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]

r = s.get(f"https://www.proteinatlas.org/{ensg}/cancer", timeout=30)
tree = lh.fromstring(r.text)
t = tree.xpath("//table[contains(.,'PROTEIN STAINING')]")
print("staining tables", len(t))
if t:
    tb = t[0]
    rows = tb.xpath(".//tr")
    for ri, row in enumerate(rows):
        cells = row.xpath("./th|./td")
        out = []
        for c in cells:
            txt = " ".join(x.strip() for x in c.xpath(".//text()") if x.strip())
            out.append(txt[:60])
        print(f"R{ri} ({len(cells)} cells):", " || ".join(out))
        # image srcs
        imgs = c.xpath(".//img/@src") if False else row.xpath(".//img/@src")
        if imgs: print("   IMG:", imgs[:5])
