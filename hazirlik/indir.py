# Tek seferlik: EMSC'nin Türkiye çevresindeki M2,0-2,9 kayıtları (2004-2026), yalnızca sınama için
import csv, gzip, io, time, urllib.parse, urllib.request
import datetime as dt
U = "https://www.seismicportal.eu/fdsnws/event/1/query"
sat, hata = {}, []
def al(a, b, derin=0):
    q = urllib.parse.urlencode(dict(format="text", start=a.isoformat(), end=b.isoformat(), minlat=35.5, maxlat=42.5, minlon=25.5, maxlon=45, minmag=2.0, maxmag=2.99, limit=20000))
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(f"{U}?{q}", headers={"User-Agent": "turkiye-deprem-olasilik/8.1"}), timeout=120) as y:
                return y.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as h:
            if h.code == 204:
                return ""
            e = h
        except OSError as h:
            e = h
        time.sleep(5 * 2 ** i)
    hata.append((a.isoformat(), str(e)))
    return ""
a = dt.date(2004, 1, 1)
while a < dt.date(2027, 1, 2):
    b = (a.replace(day=1) + dt.timedelta(days=32)).replace(day=1)
    n = 0
    for s in al(a, b).splitlines():
        if s.startswith("#"):
            bas = s.lstrip("#").split("|")
            continue
        r = dict(zip(bas, s.split("|")))
        try:
            sat[r["EventID"]] = (r["Time"], r["Latitude"], r["Longitude"], r["Depth/km"], r["Magnitude"], r["MagType"])
            n += 1
        except KeyError:
            pass
    print(a, n, flush=True)
    a = b
    time.sleep(1)
with gzip.open("hazirlik/emsc_m2.csv.gz", "wt", newline="") as f:
    y = csv.writer(f); y.writerow(["time", "latitude", "longitude", "depth_km", "magnitude", "magnitude_type"]); y.writerows(sorted(sat.values()))
print(len(sat), "kayıt; hata:", hata)
