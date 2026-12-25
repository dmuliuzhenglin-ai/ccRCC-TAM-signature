import requests, re, sys
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
s = requests.Session(); s.headers.update(H)
ensg = sys.argv[1]

for sub, loc in [("tissue","kidney"),("cancer","renal+cancer")]:
    url = f"https://www.proteinatlas.org/{ensg}/{sub}/{loc}"
    r = s.get(url, timeout=30)
    print("#"*90); print(sub, loc)
    imgs = sorted(set(re.findall(r"(/images_data/[^\"' )]+\.(?:jpg|jpeg|png))", r.text)))
    print("images_data count", len(imgs))
    for i in imgs[:20]: print("  ", i)
    # all img tags
    tree = lh.fromstring(r.text)
    for im in tree.xpath("//img"):
        attrs = dict(im.attrib)
        if "static" not in attrs.get("src",""):
            print("  IMG TAG:", attrs)
