"""
Canlı deprem listeleri: AFAD (asıl), Kandilli (yedek).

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


def son_depremler(gun=7):
    """Son depremler, yeniden eskiye. AFAD yanıt vermez ya da boş dönerse Kandilli."""
    simdi = pd.Timestamp.now(tz="UTC")
    sorgu = urllib.parse.urlencode({"start": f"{simdi - pd.Timedelta(days=gun):%Y-%m-%dT%H:%M:%S}",
                                    "end": f"{simdi:%Y-%m-%dT%H:%M:%S}", "minmag": 0, "format": "json"})
    try:
        d = afad_coz(_oku(f"{AFAD}?{sorgu}").decode("utf-8"))
    except (OSError, ValueError) as h:
        print(f"AFAD okunamadı ({h}); Kandilli deneniyor")
        d = pd.DataFrame(columns=SUTUN)
    if d.empty:
        d = kandilli_coz(_oku(KANDILLI).decode("windows-1254", errors="replace"))
    return d.sort_values("time", ascending=False).reset_index(drop=True)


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
