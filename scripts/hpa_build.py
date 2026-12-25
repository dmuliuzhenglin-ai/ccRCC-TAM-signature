# -*- coding: utf-8 -*-
"""Full HPA IHC collector for ccRCC M2 set. Writes evidence JSON + image map."""
import requests, re, json, time, os
from lxml import html as lh

H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
BASE = "https://www.proteinatlas.org"
GENES = ["DLAT", "MT1G", "XCL1", "AURKB", "HJURP", "TROAP",
         "TPSB2", "DPEP1", "SLC6A3", "ALDOB", "LILRA4"]
OUT_DIR = r"D:\KIRC_IJMS\results\hpa_source"
os.makedirs(OUT_DIR, exist_ok=True)

AB_RE = re.compile(r"\b(?:HPA|CAB)\d{6}\b")
STAIN_ORDER = ["High", "Medium", "Low", "Not detected"]

def folder_to_ab(folder, ablist):
    for ab in ablist:
        digits = ab[3:].lstrip("0")
        if folder == digits or digits.endswith(folder) or folder.endswith(digits):
            return ab
    return None

def clean(t):
    return re.sub(r"\s+", " ", t).strip()

def get(s, url):
    try:
        return s.get(url, timeout=30)
    except Exception:
        return None

def row_map(tree, labels):
    """Info rows: label in first th, value in last td."""
    out = {}
    for row in tree.xpath("//tr"):
        ths = row.xpath("./th")
        tds = row.xpath("./td")
        if not ths or not tds:
            continue
        label = clean(ths[0].text_content()).split(" i ")[0]
        val = clean(tds[-1].text_content())
        for lab in labels:
            if label.lower() == lab.lower() or label.lower().startswith(lab.lower()):
                if val and "Cluster" not in val:
                    out[lab] = val
    return out

def parse_normal_kidney(tree, ablist):
    res = {ab: {} for ab in ablist}
    for table in tree.xpath("//table"):
        col_ab = []
        for row in table.xpath(".//tr"):
            cells = row.xpath("./th|./td")
            texts = [clean(c.text_content()) for c in cells]
            heads = [t for t in texts if t.startswith("Antibody")]
            if heads:
                col_ab = []
                for h in heads:
                    m = AB_RE.search(h)
                    if m: col_ab.append(m.group(0))
                continue
            if not col_ab:
                continue
            struct, vals = "", []
            for c in cells:
                t = clean(c.text_content())
                if c.tag == "th" and t and t != "-" and not struct:
                    struct = t
                elif c.tag == "td":
                    vals.append(t)
            if struct and len(vals) == len(col_ab):
                if re.search(r"nTPM|Tags Per Million|Median intensity|Average|Max subtype|RNA|intensity", struct, re.I):
                    continue
                for ab, v in zip(col_ab, vals):
                    res.setdefault(ab, {})[struct] = v
    return res

def parse_renal_cancer(s, slug, ablist):
    url = f"{BASE}/{slug}/cancer/renal+cancer"
    r = get(s, url)
    tally = {ab: {k: 0 for k in STAIN_ORDER} for ab in ablist}
    tally_tumor = {ab: {k: 0 for k in STAIN_ORDER} for ab in ablist}
    imgs = {ab: [] for ab in ablist}
    diag_mix = set()
    if r is None:
        return {"url": url, "available": False, "tally": tally, "tally_tumor": tally_tumor,
                "imgs": imgs, "diag": [], "status": None}
    tree = lh.fromstring(r.text)
    found = False
    for im in tree.xpath("//img"):
        src = im.get("src", "")
        title = im.get("title", "") or ""
        if "images.proteinatlas.org" not in src or "multiplex" in src:
            continue
        m = re.search(r"images\.proteinatlas\.org/(\d+)/", src)
        if not m: continue
        ab = folder_to_ab(m.group(1), ablist)
        if not ab: continue
        ms = re.search(r"Antibody staining:</b>\s*([^<]+)", title)
        staining = clean(ms.group(1)) if ms else ""
        # b[0]=sex/age, b[1]=Patient id:, b[2]=organ, b[3]=diagnosis
        b = re.findall(r"<b>([^<]+)</b>", title)
        if len(b) >= 4:
            diag = clean(b[3])
        elif len(b) >= 3:
            diag = clean(b[2])
        elif b:
            diag = clean(b[0])
        else:
            diag = ""
        if diag: diag_mix.add(diag)
        is_tumor = "Adenocarcinoma" in diag
        if staining in tally[ab]:
            tally[ab][staining] += 1
            if is_tumor: tally_tumor[ab][staining] += 1
            found = True
        imgs[ab].append({"src": "https:" + src if src.startswith("//") else src,
                         "staining": staining, "diagnosis": diag,
                         "title": clean(re.sub(r"<[^>]+>", " ", title))})
    return {"url": url, "available": found, "tally": tally, "tally_tumor": tally_tumor,
            "imgs": imgs, "diag": sorted(diag_mix), "status": r.status_code}

def main():
    s = requests.Session(); s.headers.update(H)
    evidence = {}
    for g in GENES:
        slug, ensg = None, None
        rs = get(s, f"{BASE}/search/{g}")
        if rs is not None:
            tr = lh.fromstring(rs.text)
            for l in tr.xpath("//a[contains(@href,'/ENSG')]/@href"):
                m = re.match(r"/(ENSG\d+)-([^/]+)", l)
                if m and m.group(2).upper() == g.upper():
                    slug, ensg = m.group(1) + "-" + m.group(2), m.group(1); break
        rec = {"gene": g, "ensg": ensg, "slug": slug,
               "hpa_url": f"{BASE}/{slug}" if slug else None,
               "ensembl_url": f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={ensg}" if ensg else None}
        if not slug:
            rec["note"] = "No HPA gene page found"; evidence[g] = rec; continue
        main_p = get(s, f"{BASE}/{slug}/tissue")
        ablist, summary = [], {}
        if main_p is not None:
            ablist = sorted(set(AB_RE.findall(main_p.text)))
            mt = lh.fromstring(main_p.text)
            summary = row_map(mt, ["Gene description", "Protein expression", "Reliability score"])
        rec["antibodies"] = ablist
        rec["summary"] = summary
        kurl = f"{BASE}/{slug}/tissue/kidney"
        kr = get(s, kurl)
        normal, kimgs = {}, {ab: [] for ab in ablist}
        if kr is not None and kr.status_code == 200:
            kt = lh.fromstring(kr.text)
            normal = parse_normal_kidney(kt, ablist)
            for im in kt.xpath("//img"):
                src = im.get("src", "")
                if "images.proteinatlas.org" in src and "multiplex" not in src and "_medium" in src:
                    m = re.search(r"images\.proteinatlas\.org/(\d+)/", src)
                    ab = folder_to_ab(m.group(1), ablist) if m else None
                    if ab: kimgs[ab].append("https:" + src if src.startswith("//") else src)
        rec["normal_kidney_url"] = kurl
        rec["normal_kidney"] = normal
        rec["normal_kidney_imgs"] = kimgs
        rec["normal_kidney_status"] = kr.status_code if kr is not None else None
        rec["renal_cancer"] = parse_renal_cancer(s, slug, ablist)
        evidence[g] = rec
        print(g, ensg, "AB=", ablist,
              "RC=", rec["renal_cancer"]["available"],
              {k: v for k, v in rec["renal_cancer"]["tally"].items()})
        time.sleep(0.6)
    with open(os.path.join(OUT_DIR, "evidence_raw.json"), "w", encoding="utf-8") as f:
        json.dump(evidence, f, ensure_ascii=False, indent=1)
    print("saved", os.path.join(OUT_DIR, "evidence_raw.json"))

if __name__ == "__main__":
    main()
