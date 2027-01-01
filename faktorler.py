"""
Dış etkenler: manyetik etkinlik, gelgit, mevsim, Dünya'nın dönüş hızı.

Her etken için tek soru sorulur: ETAS'ın beklediği deprem sayısını bu etkene göre artırıp azaltmak tahmini iyileştiriyor mu?
Deprem hızı, exp(beta * z) ile çarpılır; z etkenin standartlaştırılmış değeridir. beta = 0 ise etkisi yoktur.
Her gün yalnızca o günden önce bilinen değerler kullanılır.
"""
import json
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

KLASOR = Path(__file__).resolve().parent
MANYETIK = KLASOR / "manyetik_ap.csv"
KP_API = "https://kp.gfz.de/app/json/?start={a}T00:00:00Z&end={b}T23:59:59Z&index=Ap"
NOAA = "https://services.swpc.noaa.gov/text/daily-geomagnetic-indices.txt"
EPOK = pd.Timestamp("1990-01-01", tz="UTC")


def _indir(url, sure=25):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "turkiye-deprem"}), timeout=sure) as y:
        return y.read().decode("utf-8", errors="replace")


def noaa_coz(metin, bugun):
    """NOAA günlük jeomanyetik tablosundan gezegensel A değeri. Bitmemiş gün ve eksik (-1) değer alınmaz."""
    sat = []
    for s in metin.splitlines():
        e = re.match(r"(\d{4}) (\d\d) (\d\d)\s+(.*)", s)
        if not e:
            continue
        v = re.findall(r"-?\d+(?:\.\d+)?", e.group(4))      # üç istasyon grubu: her biri A + sekiz K
        tarih = "-".join(e.group(1, 2, 3))
        if len(v) == 27 and float(v[18]) >= 0 and tarih < bugun:
            sat.append((tarih, float(v[18])))
    return pd.DataFrame(sat, columns=["tarih", "ap"])


def manyetik_guncelle():
    """Günlük Ap indeksi: GFZ Potsdam; yanıt vermezse eksik günler NOAA'nın tahminî değeriyle dolar, GFZ dönünce yenilenir."""
    d = pd.read_csv(MANYETIK)
    simdi = pd.Timestamp.now(tz="UTC")
    bas = pd.Timestamp(d.tarih.iloc[-1]) - pd.Timedelta(days=45)      # ön değerler sonradan kesinleşir
    try:
        j = json.loads(_indir(KP_API.format(a=bas.date(), b=simdi.date())))
        yeni = pd.DataFrame({"tarih": [str(t)[:10] for t in j["datetime"]], "ap": j["Ap"]})
        yeni = yeni[pd.to_numeric(yeni.ap, errors="coerce") >= 0].groupby("tarih", as_index=False).ap.mean()
        kaynak = "GFZ"
    except (OSError, ValueError, KeyError) as h:
        print(f"GFZ okunamadı ({h}); NOAA deneniyor")
        yeni = noaa_coz(_indir(NOAA), str(simdi.date()))
        ortak = d.merge(yeni, on="tarih")
        if len(ortak):
            print(f"NOAA ile eldeki değerlerin ortalama farkı: {(ortak.ap_y - ortak.ap_x).abs().mean():.1f} ({len(ortak)} gün)")
        yeni = yeni[~yeni.tarih.isin(d.tarih)]
        kaynak = "NOAA"
    if len(yeni):
        d = pd.concat([d[~d.tarih.isin(yeni.tarih)], yeni]).sort_values("tarih")
        gecici = MANYETIK.with_suffix(".tmp")
        d.to_csv(gecici, index=False)
        gecici.replace(MANYETIK)
    print(f"Manyetik ({kaynak}): son gün {d.tarih.iloc[-1]}")


def gunluk(seri_gun, seri_deger, gunler):
    """Her güne değer; eksik günler NaN."""
    s = pd.Series(np.asarray(seri_deger, float), index=np.asarray(seri_gun, int))
    return s[~s.index.duplicated(keep="last")].reindex(gunler).to_numpy()


def onceki_ortalama(v, n):
    """Her gün için ÖNCEKİ n günün ortalaması (o gün dahil değil)."""
    return pd.Series(v).rolling(n, min_periods=max(1, n // 2)).mean().shift(1).to_numpy()


def manyetik_z(gunler):
    """Son 7 günün manyetik etkinliği (log), 1990-2019 ortalamasına göre standart."""
    d = pd.read_csv(MANYETIK)
    g = (pd.to_datetime(d.tarih, utc=True) - EPOK).dt.days
    hepsi = np.arange(0, int(max(gunler)) + 1)
    z = np.log1p(onceki_ortalama(gunluk(g, d.ap, hepsi), 7))
    egitim = z[:10957]
    z = (z - np.nanmean(egitim)) / np.nanstd(egitim)
    return z[np.asarray(gunler, int)]


def ay_evresi(gunler):
    """Yeni ay ve dolunaya yakınlık (+1: gelgit en güçlü, -1: en zayıf)."""
    evre = ((np.asarray(gunler, float) + 0.5) - 25.8) / 29.530588   # 26 Ocak 1990 19:20 UTC yeni ay
    return np.cos(4 * np.pi * evre)


def mevsim(gunler, tepe_gun):
    """Yıllık dalga; tepe_gun yılın günü."""
    return np.cos(2 * np.pi * (np.asarray(gunler, float) % 365.2425 - tepe_gun) / 365.2425)


def beta_bul(z, lam, say, std=0.3):
    """En çok olabilirlik beta; zayıf önsel N(0, 0.3)."""
    iyi = np.isfinite(z)
    z, lam, say = z[iyi], lam[iyi], say[iyi]

    def kayip(b):
        return -(b * (say * z).sum() - (lam * (np.exp(b * z) - 1)).sum()) + 0.5 * (b / std) ** 2

    b = minimize_scalar(kayip, bounds=(-1.5, 1.5), method="bounded").x
    hess = (lam * z ** 2 * np.exp(b * z)).sum() + 1 / std ** 2
    return float(b), float(1 / np.sqrt(hess))


def kazanc(b, z, lam, say, blok_gun=28, nb=4000):
    """Deprem başına bilgi kazancı ve blok bootstrap %95 aralığı."""
    iyi = np.isfinite(z)
    z, lam, say = z[iyi], lam[iyi], say[iyi]
    g = b * say * z - lam * (np.exp(b * z) - 1)
    blok = np.arange(len(z)) // blok_gun
    G, N = np.bincount(blok, g), np.bincount(blok, say)
    i = np.random.default_rng(4).integers(0, len(G), (nb, len(G)))
    q = G[i].sum(1) / np.maximum(N[i].sum(1), 1)
    return float(g.sum() / say.sum()), float(np.quantile(q, 0.025)), float(np.quantile(q, 0.975))
