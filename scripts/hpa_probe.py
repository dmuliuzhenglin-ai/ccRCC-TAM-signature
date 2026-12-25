import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session()
s.headers.update(H)

gene = sys.argv[1] if len(sys.argv) > 1 else "DLAT"
r = s.get(f"https://www.proteinatlas.org/search/{gene}", timeout=30)
print("status", r.status_code, "url", r.url, "len", len(r.text))
tree = lh.fromstring(r.text)
# find ENSG links
links = tree.xpath("//a[contains(@href,'/ENSG')]/@href")
seen = []
for l in links:
    if l not in seen:
        seen.append(l)
for l in seen[:20]:
    print("LINK", l)
# title
title = tree.xpath("//title/text()")
print("TITLE", title[:2])
