"""Bir kez çalışan veri hazırlığı: küçük deprem kataloğu (EMSC; AFAD denemesi) ve yayımlanmış InSAR gerinim haritası."""
import csv, json, time, urllib.parse, urllib.request
from datetime import date

def al(url, sure=90, deneme=3):
    for k in range(deneme):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "turkiye-deprem-olasilik"}), timeout=sure) as y:
                return y.read()
        except Exception as h:
            print("  deneme", k + 1, h, flush=True); time.sleep(4 * (k + 1))

for ad in ("strain_2_2.rar", "strain_3_10.rar"):
    b = al(f"https://zenodo.org/records/7835465/files/{ad}?download=1", 300)
    print(ad, len(b) if b else None, flush=True)
    if b: open("hazirlik/" + ad, "wb").write(b)
for bas, son in (("2012-01-01", "2012-02-01"), ("2018-06-01", "2018-07-01"), ("2024-01-01", "2024-02-01"), ("2026-11-01", "2026-12-01")):
    b = al(f"https://deprem.afad.gov.tr/apiv2/event/filter?start={bas}T00:00:00&end={son}T00:00:00&minmag=3&format=json", 40, 1)
    try: print("AFAD", bas, len(json.loads(b)) if b else None, flush=True)
    except ValueError: print("AFAD", bas, b[:200])
sat = []
for yil in range(2004, 2027):
    for a in (1, 4, 7, 10):
        son = date(yil + (a == 10), 1 if a == 10 else a + 3, 1)
        q = urllib.parse.urlencode(dict(format="json", minlat=35.5, maxlat=42.5, minlon=25.5, maxlon=45, minmag=3, start=f"{yil}-{a:02d}-01", end=son, limit=20000))
        b = al("https://www.seismicportal.eu/fdsnws/event/1/query?" + q)
        try: f = json.loads(b)["features"] if b else []
        except ValueError: f = []
        for e in f:
            p = e["properties"]; sat.append([p["time"], p["lat"], p["lon"], p["depth"], p["mag"], p.get("magtype"), p.get("unid")])
        print(yil, a, len(f), flush=True); time.sleep(1)
with open("hazirlik/emsc_m3.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow("time,latitude,longitude,depth_km,magnitude,magnitude_type,id".split(",")); w.writerows(sat)
print("EMSC", len(sat))
