"""
Dünya köşesi: ülke ülke son büyük deprem ve etkin volkanlar. Türkiye dışında olasılık hesaplanmaz.

Sınırlar: Natural Earth (kamu malı), sadeleştirilmiş. Depremler: USGS. Volkanlar: NASA EONET (Smithsonian GVP kayıtları) ve USGS HANS.
"""
import json
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

KLASOR = Path(__file__).resolve().parent
SINIR = KLASOR / "kose" / "ulkeler.json"
TABLO = KLASOR / "ulke_deprem.json"        # ülke -> son M5+, son M6+, 1990'dan beri en büyük, M6+ sayısı
VOLKAN = KLASOR / "volkan_son.json"
ACIK = 200.0                               # km; kıyıdan en çok bu kadar açıktaki deprem en yakın ülkeye yazılır
YER = 6371.0
EONET = "https://eonet.gsfc.nasa.gov/api/v3/events?category=volcanoes&status=open"
HANS = "https://volcanoes.usgs.gov/hans-public/api/volcano/"


def _birim(enlem, boylam):
    e, b = np.radians(np.asarray(enlem, float)), np.radians(np.asarray(boylam, float))
    return np.c_[np.cos(e) * np.cos(b), np.cos(e) * np.sin(b), np.sin(e)]


class Ulkeler:
    """TopoJSON sınırlarından nokta -> ülke."""

    def __init__(self, yol=SINIR):
        t = json.loads(Path(yol).read_text(encoding="utf-8"))
        (ox, oy), (kx, ky) = t["transform"]["scale"], t["transform"]["translate"]
        yay = [np.cumsum(np.array(a, float), 0) * [ox, oy] + [kx, ky] for a in t["arcs"]]

        def halka(no):
            p = [(yay[i] if i >= 0 else yay[~i][::-1]) for i in no]
            return np.concatenate([p[0]] + [q[1:] for q in p[1:]])

        self.ad, self.halkalar, nokta, kod = {}, [], [], []
        for g in next(iter(t["objects"].values()))["geometries"]:
            k = g["properties"]["k"]
            self.ad[k] = g["properties"]["n"]
            for c in ([g["arcs"]] if g["type"] == "Polygon" else g["arcs"]):
                H = [halka(r) for r in c]
                self.halkalar.append((k, H, H[0].min(0), H[0].max(0)))
                for r in H:                  # kenarları en çok 0,2 derece aralıkla doldur
                    n = np.maximum(1, np.ceil(np.abs(np.diff(r, axis=0)).max(1) / 0.2)).astype(int)
                    for a, b, m in zip(r[:-1], r[1:], n):
                        nokta.append(a + (b - a) * (np.arange(m) / m)[:, None])
                        kod += [k] * m
        nokta = np.concatenate(nokta)
        self.kod, self.agac = np.array(kod), cKDTree(_birim(nokta[:, 1], nokta[:, 0]))

    @staticmethod
    def _icinde(x, y, r):
        x0, y0, x1, y1 = r[:-1, 0], r[:-1, 1], r[1:, 0], r[1:, 1]
        s = (y0 > y[:, None]) != (y1 > y[:, None])
        with np.errstate(divide="ignore", invalid="ignore"):
            k = x[:, None] < (x1 - x0) * (y[:, None] - y0) / (y1 - y0) + x0
        return (s & k).sum(1) % 2 == 1

    def bul(self, enlem, boylam, acik=ACIK):
        """Karada içinde bulunduğu ülke; denizde en çok 'acik' km uzaktaki en yakın ülke; yoksa boş."""
        y, x = np.asarray(enlem, float), (np.asarray(boylam, float) + 180) % 360 - 180
        sonuc = np.full(len(x), "", dtype=object)
        for k, H, a, b in self.halkalar:
            i = np.nonzero((sonuc == "") & (x >= a[0]) & (x <= b[0]) & (y >= a[1]) & (y <= b[1]))[0]
            if len(i):
                ic = self._icinde(x[i], y[i], H[0])
                for d in H[1:]:
                    ic &= ~self._icinde(x[i], y[i], d)
                sonuc[i[ic]] = k
        i = np.nonzero(sonuc == "")[0]
        if len(i):
            u, j = self.agac.query(_birim(y[i], x[i]))
            yakin = 2 * np.arcsin(np.minimum(u / 2, 1)) * YER <= acik
            sonuc[i[yakin]] = self.kod[j[yakin]]
        return sonuc


def tablo_guncelle(g, sifirla=False):
    """g: time, latitude, longitude, depth_km, magnitude, id, place sütunlu M5+ depremler."""
    T = {} if sifirla or not TABLO.exists() else json.loads(TABLO.read_text(encoding="utf-8"))
    U = T.setdefault("ulke", {})
    g = g[g.magnitude >= 5].assign(zaman=pd.to_datetime(g.time, utc=True, format="ISO8601")).sort_values("zaman")
    g = g.assign(k=Ulkeler().bul(g.latitude, g.longitude))
    for r in g[g.k != ""].itertuples():
        o = U.setdefault(r.k, {"n6": 0})
        s = [r.zaman.isoformat()[:16] + "Z", round(float(r.magnitude), 1), round(float(r.latitude), 2), round(float(r.longitude), 2), round(float(r.depth_km)), str(r.place), str(r.id)]
        for ad, kosul in (("son5", True), ("son6", r.magnitude >= 6)):
            if kosul and (ad not in o or s[0] > o[ad][0] or s[6] == o[ad][6]):
                if ad == "son6" and ("son6" not in o or s[6] != o[ad][6]):
                    o["n6"] += 1
                o[ad] = s
        if "enb" not in o or s[1] > o["enb"][1]:
            o["enb"] = s
    T["son"] = max(T.get("son", ""), g.zaman.max().isoformat())
    gecici = TABLO.with_suffix(".tmp")
    gecici.write_text(json.dumps(T, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    gecici.replace(TABLO)
    return T


def _al(u):
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem"}), timeout=40) as y:
                return json.loads(y.read())
        except Exception as h:
            hata = h
            time.sleep(3 * (k + 1))
    raise OSError(hata)


def volkan_guncelle():
    """NASA EONET'te açık (süren) volkan olayları + USGS'in yükseltilmiş alarm düzeyi verdiği ABD volkanları."""
    L = []
    for e in _al(EONET)["events"]:
        n = [q for q in e["geometry"] if q["type"] == "Point"]
        if not n:
            continue
        ad = e["title"].split(" Volcano")[0]
        kaynak = next((q["url"] for q in e["sources"] if q["id"] == "SIVolcano"), e["link"])
        L.append(dict(ad=ad, boylam=n[-1]["coordinates"][0], enlem=n[-1]["coordinates"][1], bas=n[0]["date"][:10], kaynak=kaynak, alarm=None))
    if not L:
        raise ValueError("boş yanıt")
    try:
        for v in _al(HANS + "getElevatedVolcanoes"):
            es = [q for q in L if q["ad"].lower() == v["volcano_name"].lower()]
            if not es:
                b = _al(HANS + "getVolcano/" + v["vnum"])
                es = [dict(ad=v["volcano_name"], boylam=b["longitude"], enlem=b["latitude"], bas=None, kaynak=v["notice_url"], alarm=None)]
                L += es
            es[0]["alarm"] = v["color_code"]
    except Exception as h:
        print(f"USGS volkan alarmları alınamadı: {h}")
    for q, k in zip(L, Ulkeler().bul([q["enlem"] for q in L], [q["boylam"] for q in L], 400)):
        q["ulke"] = k
    VOLKAN.write_text(json.dumps(dict(alindi=datetime.now(timezone.utc).isoformat(), liste=L), ensure_ascii=False), encoding="utf-8")
    print(f"Volkan: {len(L)} etkin kayıt")


def turkiye_hucreleri(td):
    """Yakınlaşınca olasılığı gösterilecek hücreler: Türkiye toprağı ve en çok 40 km açığı."""
    cx, cy = np.meshgrid(td.BOYLAM[0] + (np.arange(td.NX) + 0.5) * td.HUCRE, td.ENLEM[0] + (np.arange(td.NY) + 0.5) * td.HUCRE)
    return np.nonzero(Ulkeler().bul(cy.ravel(), cx.ravel(), 40) == "TUR")[0].tolist()
