# Tek seferlik: ABD volkanlarının koordinat kaynağı var mı?
import urllib.request
for u in ("https://volcanoes.usgs.gov/hans-public/api/volcano/getUSVolcanoes", "https://volcanoes.usgs.gov/hans-public/api/volcano/getVolcano/311120"):
    try:
        with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem-olasilik/8.2"}), timeout=60) as y: m = y.read().decode()
    except Exception as h: m = str(h)
    print("KAYNAK", u, len(m), m[:900].replace("\n", " "), flush=True)
