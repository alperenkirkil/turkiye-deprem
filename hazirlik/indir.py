"""EFSM20 (Avrupa Fay Kaynak Modeli 2020, CC BY 4.0, doi:10.13127/efsm20) kabuk fayları, Türkiye çevresi."""
import re, json, urllib.parse, urllib.request
K = "https://services.seismofaults.eu/EFSM20/ows?"
def al(q):
    with urllib.request.urlopen(urllib.request.Request(K + urllib.parse.urlencode(q), headers={"User-Agent": "turkiye-deprem-olasilik"}), timeout=180) as y:
        return y.read().decode("utf-8", "replace")
c = al(dict(service="WFS", version="2.0.0", request="GetCapabilities"))
ad = re.findall(r"<(?:wfs:)?Name>([^<]+)</", c); print("KATMAN", ad)
for a in ad:
    try:
        t = al(dict(service="WFS", version="2.0.0", request="GetFeature", typeNames=a, outputFormat="application/json", srsName="EPSG:4326"))
        f = json.loads(t)["features"]
        def kutu(g):
            n = []
            def gez(q):
                if isinstance(q[0], (int, float)): n.append(q)
                else: [gez(z) for z in q]
            gez(g["coordinates"]); return any(25 < z[0] < 45.5 and 35 < z[1] < 43 for z in n)
        s = [e for e in f if e.get("geometry") and kutu(e["geometry"])]
        print("KATMAN", a, len(f), len(s), (s or f)[0]["properties"] if f else None, (s or f)[0]["geometry"]["type"] if f else None, flush=True)
        if s: open("hazirlik/efsm20_" + re.sub(r"\W+", "_", a) + ".json", "w").write(json.dumps(s))
    except Exception as h:
        print("KATMAN", a, "hata", h, flush=True)
