import requests, re
from lxml import html as lh
H={"User-Agent":"Mozilla/5.0"}
s=requests.Session(); s.headers.update(H)
for sub in ["tissue","cancer"]:
    r=s.get("https://www.proteinatlas.org/ENSG00000125144-MT1G/"+sub, timeout=30)
    print(sub, r.status_code, len(r.text))
    ids=sorted(set(re.findall(r"\b(?:HPA|CAB)\d{6}\b", r.text)))
    print("  ab full:", ids)
    print("  any images.proteinatlas:", r.text.count("images.proteinatlas.org"))
    t=lh.fromstring(r.text)
    for row in t.xpath("//tr"):
        tx=" ".join(x.strip() for x in row.xpath(".//text()") if x.strip())
        if "Antibody" in tx or "Protein expression" in tx or "Reliability" in tx:
            print("  ROW:", tx[:160])
