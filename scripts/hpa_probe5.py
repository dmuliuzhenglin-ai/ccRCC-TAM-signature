import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]

for sub, loc in [("tissue","kidney"),("cancer","renal+cancer")]:
    url = f"https://www.proteinatlas.org/{ensg}/{sub}/{loc}"
    r = s.get(url, timeout=30)
    print("#"*90); print(url, r.status_code, len(r.text), "final", r.url)
    tree = lh.fromstring(r.text)
    # antibodies in page
    ab = sorted(set(re.findall(r"\b(?:HPA|CAB)\d{6}\b", r.text)))
    print("antibodies:", ab)
    # images
    imgs = [i for i in tree.xpath("//img/@src") if re.search(r"HPA|antibody|tissue|cancer|ihc", i, re.I)]
    print("img count", len(imgs))
    for i in imgs[:15]: print("  IMG", i)
    # headings / annotation text
    for t in tree.xpath("//h1//text()|//h2//text()|//h3//text()")[:10]:
        if t.strip(): print("  H:", t.strip()[:80])
    txt = " ".join(x.strip() for x in tree.xpath("//text()") if x.strip())
    for kw in ["High","Medium","Low","Not detected","Not relevant","Moderate","Strong","Weak","Positivity","positivity"]:
        if kw in txt: print("  KW:", kw)
