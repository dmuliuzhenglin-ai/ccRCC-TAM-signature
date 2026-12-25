import requests, re
from lxml import html as lh
H={"User-Agent":"Mozilla/5.0"}
for slug in ["ENSG00000150768-DLAT","ENSG00000125144-MT1G"]:
    r=requests.get(f"https://www.proteinatlas.org/{slug}/tissue", headers=H, timeout=30)
    t=lh.fromstring(r.text)
    ext=t.xpath("//a[contains(@href,'ensembl')]/@href")
    print(slug, "ensembl links:", ext[:3])
    # protein expression summary rows
    for row in t.xpath("//tr"):
        tx=" ".join(x.strip() for x in row.xpath(".//text()") if x.strip())
        if re.search(r"Protein expression|Reliability score|Antibodies|Gene description", tx):
            print("   ", tx[:170])
