import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]
url = f"https://www.proteinatlas.org/{ensg}/tissue/kidney"
r = s.get(url, timeout=30)
tree = lh.fromstring(r.text)
for im in tree.xpath("//img"):
    a = dict(im.attrib)
    if "images.proteinatlas.org" in a.get("src","") and "multiplex" not in a.get("src",""):
        print("SRC:", a.get("src"))
        print("   alt:", a.get("alt"), "| title:", (a.get("title") or "")[:200])
        # parent text
        par = im.getparent()
        for _ in range(3):
            if par is not None:
                pt = " ".join(x.strip() for x in par.xpath(".//text()") if x.strip())
                if pt:
                    print("   PARENT:", pt[:160]); break
                par = par.getparent()
