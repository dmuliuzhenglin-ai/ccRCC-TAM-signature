# -*- coding: utf-8 -*-
"""Download representative HPA IHC source images and write source mapping."""
import requests, json, os, re, csv, time
from PIL import Image
import io

H = {"User-Agent": "Mozilla/5.0", "Referer": "https://www.proteinatlas.org/"}
SRC = r"D:\KIRC_IJMS\results\hpa_source"
EVID = os.path.join(SRC, "evidence_raw.json")
TIER = {"High": 0, "Medium": 1, "Low": 2, "Not detected": 3}

def fullsize(u):
    if "_medium.jpg" in u:
        return u.replace("_medium.jpg", ".jpg")
    if "_thumb.jpg" in u:
        return u.replace("_thumb.jpg", ".jpg")
    return u

def pick_rc(imgs):
    """Prefer tumor case, strongest staining tier first."""
    tumor = [x for x in imgs if "Adenocarcinoma" in x.get("diagnosis", "")]
    pool = tumor or imgs
    if not pool: return None
    pool.sort(key=lambda x: TIER.get(x["staining"], 9))
    return pool[0]

def main():
    ev = json.load(open(EVID, encoding="utf-8"))
    s = requests.Session(); s.headers.update(H)
    rows = []
    for g, r in ev.items():
        abls = r.get("antibodies", [])
        if not abls:
            rows.append({"gene": g, "ensg": r["ensg"], "antibody": "not available",
                         "tissue": "normal kidney", "staining": "not available",
                         "source_url": "", "local_file": "", "note": "No HPA IHC antibody / protein assay"})
            continue
        gdir = os.path.join(SRC, g); os.makedirs(gdir, exist_ok=True)
        for ab in abls:
            # normal kidney representative
            nk = r.get("normal_kidney_imgs", {}).get(ab, [])
            if nk:
                u = fullsize(nk[0])
                local = os.path.join(gdir, f"{ab}_normal_kidney.jpg")
                ok = download(s, u, local)
                struct = r.get("normal_kidney", {}).get(ab, {})
                stain = "; ".join(f"{k}: {v}" for k, v in struct.items()) if struct else "not available"
                rows.append({"gene": g, "ensg": r["ensg"], "antibody": ab,
                             "tissue": "normal kidney", "staining": stain,
                             "source_url": u, "local_file": local, "note": "Normal kidney IHC" if ok else "download failed"})
            else:
                rows.append({"gene": g, "ensg": r["ensg"], "antibody": ab,
                             "tissue": "normal kidney", "staining": "not available",
                             "source_url": "", "local_file": "", "note": "No kidney IHC image"})
            # renal cancer representative
            rc = r["renal_cancer"]
            imgs = rc.get("imgs", {}).get(ab, [])
            pick = pick_rc(imgs)
            if pick:
                u = fullsize(pick["src"])
                local = os.path.join(gdir, f"{ab}_renal_cancer.jpg")
                ok = download(s, u, local)
                rows.append({"gene": g, "ensg": r["ensg"], "antibody": ab,
                             "tissue": "renal cancer", "staining": pick["staining"],
                             "source_url": u, "local_file": local,
                             "note": f"{pick['diagnosis']}; {pick['title'][:80]}" if ok else "download failed"})
            else:
                rows.append({"gene": g, "ensg": r["ensg"], "antibody": ab,
                             "tissue": "renal cancer", "staining": "not available",
                             "source_url": "", "local_file": "", "note": "No renal cancer IHC"})
            time.sleep(0.3)
    with open(os.path.join(SRC, "source_map.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["gene", "ensg", "antibody", "tissue", "staining", "source_url", "local_file", "note"])
        w.writeheader(); w.writerows(rows)
    print("mapping rows:", len(rows))
    for row in rows:
        print(row["gene"], row["antibody"], row["tissue"], "->", os.path.basename(row["local_file"]) if row["local_file"] else "NA")

def download(s, u, local):
    try:
        resp = s.get(u, timeout=30)
        if resp.status_code != 200: return False
        im = Image.open(io.BytesIO(resp.content)); im.verify()
        with open(local, "wb") as f: f.write(resp.content)
        return True
    except Exception as e:
        print("  DL fail", u, e); return False

if __name__ == "__main__":
    main()
