import urllib.request, re, pathlib, urllib.parse
K = pathlib.Path(__file__).parent
def al(u, s=60):
    with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem (github.com/alperenkirkil/turkiye-deprem)"}), timeout=s) as y:
        return y.read()
out = []
for u in ("http://neotec.ginras.ru/index/english/database_eng.html", "http://neotec.ginras.ru/index/english/download.html",
          "https://essd.copernicus.org/articles/14/4489/2022/", "https://zenodo.org/api/records?q=AFEAD%20active%20faults%20Eurasia&size=10",
          "https://api.github.com/search/repositories?q=AFEAD+faults"):
    try:
        t = al(u).decode("utf-8", "replace")
        out.append(f"== {u} {len(t)}")
        out += [urllib.parse.urljoin(u, x) for x in re.findall(r'href="([^"]+)"', t)][:150] if "essd" not in u and "api" not in u else []
        if "essd" in u:
            i = t.find("ata availability"); out.append(re.sub(r"<[^>]+>", " ", t[i-50:i+3500]))
        if "api" in u:
            out.append(t[:6000])
    except Exception as h:
        out.append(f"== {u} HATA {h}")
(K / "dene_afead.txt").write_text("\n".join(out), encoding="utf-8")
