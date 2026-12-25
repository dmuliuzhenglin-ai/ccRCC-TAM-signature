import requests, re
H={"User-Agent":"Mozilla/5.0"}
r=requests.get("https://www.proteinatlas.org/ENSG00000150768-DLAT/tissue", headers=H, timeout=30)
for m in re.finditer(r"(v\d{2}\.\d|20\d{2}-\d{2}-\d{2}|Release[^<]{0,30}|version[^<]{0,20})", r.text, re.I):
    print(m.group(0))
# general info rows
from lxml import html as lh
t=lh.fromstring(r.text)
for row in t.xpath("//tr"):
    tx=" ".join(x.strip() for x in row.xpath("./th//text()|./td//text()") if x.strip())
    if re.search(r"Gene description|Protein expression|Reliability|Antibodies|Gene name", tx):
        print("ROW:", tx[:180])
