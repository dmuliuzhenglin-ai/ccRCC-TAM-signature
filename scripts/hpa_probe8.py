import requests, re, sys
H = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
r = requests.Session().get(f"https://www.proteinatlas.org/{sys.argv[1]}/tissue/kidney", headers=H, timeout=30)
t = r.text
idx = t.find("125165_A_8_5")
print("idx", idx)
chunk = t[max(0,idx-1500):idx+400]
chunk = re.sub(r"\s+", " ", chunk)
print(chunk)
