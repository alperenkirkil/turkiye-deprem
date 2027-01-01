"""
Canlı deprem listeleri: AFAD (asıl), Kandilli (1. yedek), EMSC (2. yedek).

AFAD servisinde saatler UTC, Kandilli listesinde Türkiye saatidir (UTC+3); burada hepsi UTC'ye çevrilir.
"""
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

KLASOR = Path(__file__).resolve().parent
ARSIV = KLASOR / "afad_arsiv.csv"        # küçük depremler dahil, her çalıştırmada büyür
AFAD = "https://deprem.afad.gov.tr/apiv2/event/filter"
KANDILLI = "http://www.koeri.boun.edu.tr/scripts/lst0.asp"
EMSC = "https://www.seismicportal.eu/fdsnws/event/1/query"
SUTUN = ["time", "latitude", "longitude", "depth_km", "magnitude", "magnitude_type", "id", "yer", "kaynak"]


def _oku(url):
    istek = urllib.request.Request(url, headers={"User-Agent": "turkiye-deprem-olasilik/4.0"})
    with urllib.request.urlopen(istek, timeout=60) as y:
        return y.read()


def afad_coz(metin):
    """AFAD JSON yanıtını tabloya çevirir."""
    sat = []
    for e in json.loads(metin):
        try:
            sat.append([pd.Timestamp(e["date"], tz="UTC"), float(e["latitude"]), float(e["longitude"]), float(e["depth"]),
                        float(e["magnitude"]), str(e["type"]).lower(), f"afad{e['eventID']}", e.get("location") or "", "AFAD"])
        except (KeyError, TypeError, ValueError):
            continue      # eksik kaydı atla
    return pd.DataFrame(sat, columns=SUTUN)


def kandilli_coz(metin):
    """Kandilli'nin sabit sütunlu listesini tabloya çevirir. Büyüklük önceliği: Mw, ML, MD."""
    sat = []
    desen = re.compile(r"^(\d{4}\.\d\d\.\d\d) (\d\d:\d\d:\d\d)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(.*?)\s{2,}")
    for s in metin.splitlines():
        e = desen.match(s.strip())
        if not e:
            continue
        md, ml, mw = (None if v == "-.-" else float(v) for v in e.group(6, 7, 8))
        m, tip = next(((v, t) for v, t in ((mw, "mw"), (ml, "ml"), (md, "md")) if v is not None), (None, None))
        if m is None:
            continue
        z = pd.Timestamp(e.group(1).replace(".", "-") + " " + e.group(2), tz="Europe/Istanbul").tz_convert("UTC")
        sat.append([z, float(e.group(3)), float(e.group(4)), float(e.group(5)), m, tip,
                    f"koeri{z:%Y%m%d%H%M%S}", e.group(9).strip(), "Kandilli"])
    return pd.DataFrame(sat, columns=SUTUN)


def emsc_coz(metin):
    """EMSC (Avrupa-Akdeniz Sismoloji Merkezi) GeoJSON yanıtını tabloya çevirir."""
    sat = []
    for e in json.loads(metin)["features"]:
        p = e["properties"]
        try:
            z = pd.Timestamp(p["time"])
            z = z.tz_localize("UTC") if z.tzinfo is None else z.tz_convert("UTC")
            sat.append([z, float(p["lat"]), float(p["lon"]), abs(float(p["depth"])), float(p["mag"]), str(p.get("magtype") or "").lower(),
                        f"emsc{p['unid']}", str(p.get("flynn_region") or "").title(), "EMSC"])
        except (KeyError, TypeError, ValueError):
            continue
    return pd.DataFrame(sat, columns=SUTUN)


def emsc_indir(bas, son, en_az):
    """Verilen aralıkta Türkiye çevresindeki EMSC depremleri."""
    q = urllib.parse.urlencode({"format": "json", "start": f"{bas:%Y-%m-%dT%H:%M:%S}", "end": f"{son:%Y-%m-%dT%H:%M:%S}", "minlat": 35.5,
                                "maxlat": 42.5, "minlon": 25.3, "maxlon": 45, "minmag": en_az, "limit": 20000})
    return emsc_coz(_oku(f"{EMSC}?{q}").decode("utf-8", errors="replace"))


def son_depremler(gun=7):
    """Son depremler, yeniden eskiye. Sırayla AFAD, Kandilli, EMSC; yanıt vermeyen ya da boş dönen atlanır."""
    simdi = pd.Timestamp.now(tz="UTC")
    bas, son = f"{simdi - pd.Timedelta(days=gun):%Y-%m-%dT%H:%M:%S}", f"{simdi:%Y-%m-%dT%H:%M:%S}"
    afad = urllib.parse.urlencode({"start": bas, "end": son, "minmag": 0, "format": "json"})
    emsc = urllib.parse.urlencode({"format": "json", "start": bas, "end": son, "minlat": 35.5, "maxlat": 42.5,
                                   "minlon": 25.5, "maxlon": 45, "limit": 5000})
    for ad, url, coz, kod in (("AFAD", f"{AFAD}?{afad}", afad_coz, "utf-8"), ("Kandilli", KANDILLI, kandilli_coz, "windows-1254"),
                              ("EMSC", f"{EMSC}?{emsc}", emsc_coz, "utf-8")):
        try:
            d = coz(_oku(url).decode(kod, errors="replace"))
            if len(d):
                return d.sort_values("time", ascending=False).reset_index(drop=True)
            print(f"{ad} boş döndü; sıradaki kaynak deneniyor")
        except (OSError, ValueError, KeyError) as h:
            print(f"{ad} okunamadı ({h}); sıradaki kaynak deneniyor")
    return pd.DataFrame(columns=SUTUN)


def arsivle(d):
    """Küçük depremleri biriktirir. Aynı kayıt yeniden gelirse son hâli kalır."""
    if d.empty:
        return 0
    d = d.assign(time=d.time.map(lambda z: z.isoformat()))
    if ARSIV.exists():
        d = pd.concat([pd.read_csv(ARSIV), d])
    d = d.drop_duplicates("id", keep="last").sort_values("time")
    gecici = ARSIV.with_suffix(".tmp")
    d.to_csv(gecici, index=False)
    gecici.replace(ARSIV)
    return len(d)


def eksik_olanlar(canli, katalog, en_az, saniye=90, km=80):
    """Ana katalogda (USGS) henüz bulunmayan, en_az ve üstü canlı depremler."""
    c = canli[canli.magnitude.round(1) >= en_az]
    if c.empty:
        return c
    t = pd.to_datetime(katalog.time, utc=True, format="ISO8601")
    yok = []
    for i, e in c.iterrows():
        k = katalog[(abs(t - e.time) < pd.Timedelta(seconds=saniye)).to_numpy()]
        u = np.hypot((k.longitude - e.longitude) * 86, (k.latitude - e.latitude) * 111)
        if not (u < km).any():
            yok.append(i)
    return c.loc[yok]
