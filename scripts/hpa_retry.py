# -*- coding: utf-8 -*-
import requests, csv, os, io, time
from PIL import Image
H = {"User-Agent": "Mozilla/5.0", "Referer": "https://www.proteinatlas.org/"}
SRC = r"D:\KIRC_IJMS\results\hpa_source"
rows = list(csv.DictReader(open(os.path.join(SRC, "source_map.csv"), encoding="utf-8-sig")))
s = requests.Session(); s.headers.update(H)
for r in rows:
    if not r["local_file"] or os.path.exists(r["local_file"]): continue
    u = r["source_url"]; local = r["local_file"]
    for attempt in range(4):
        try:
            resp = s.get(u, timeout=30)
            im = Image.open(io.BytesIO(resp.content)); im.verify()
            open(local, "wb").write(resp.content)
            print("OK", r["gene"], r["antibody"], r["tissue"], len(resp.content)); break
        except Exception as e:
            print("retry", attempt+1, u, e); time.sleep(2.0)
    else:
        print("FAILED", u)
