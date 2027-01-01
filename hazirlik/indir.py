# Tek seferlik: dünya köşesi için kaynak denemesi ve M5+ dünya kataloğu (USGS, 1990-)
import csv, gzip, io, time, urllib.request
def al(u, n=1):
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem-olasilik/8.2 (github.com/alperenkirkil/turkiye-deprem)"}), timeout=90) as y:
                return y.read().decode("utf-8", "replace")
        except Exception as h:
            e = h; time.sleep(4)
    return f"HATA {e}"
for u in ("https://eonet.gsfc.nasa.gov/api/v3/events?category=volcanoes&status=open", "https://eonet.gsfc.nasa.gov/api/v3/events?category=volcanoes&status=all&days=60",
          "https://volcanoes.usgs.gov/hans-public/api/volcano/getElevatedVolcanoes", "https://volcano.si.edu/news/WeeklyVolcanoRSS.xml"):
    m = al(u); print("KAYNAK", u, len(m)); open("hazirlik/dene_" + str(abs(hash(u)) % 10**6) + ".txt", "w").write(u + "\n" + m)
sat, bas = {}, None
for y in range(1990, 2028):
    for a, b in (("01-01", "07-01"), ("07-01", "12-31T23:59:59")):
        m = al(f"https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime={y}-{a}&endtime={y}-{b}&minmagnitude=5&orderby=time-asc")
        r = list(csv.DictReader(io.StringIO(m))) if m.startswith("time,") else []
        for q in r: sat[q["id"]] = [q[k] for k in ("time", "latitude", "longitude", "depth", "mag", "id", "place")]
        print(y, a, len(r), "" if r else m[:80], flush=True)
with gzip.open("hazirlik/dunya_m5.csv.gz", "wt", newline="") as f:
    w = csv.writer(f); w.writerow(["time", "latitude", "longitude", "depth_km", "magnitude", "id", "place"]); w.writerows(sorted(sat.values()))
print(len(sat))
