"""
Gelgit katsayısını öğrenir ve konum hesabını bağımsız bir kütüphaneyle (ephem) karşılaştırır. Siteyi üretmek için gerekmez.

  python gelgit_ogren.py dunya_m5.csv.gz [yillik]      (USGS, 1990'dan beri M5+; depodaki veri-hazirlik dalında, hazirlik/ klasöründe)

Türkiye: bütün M4,5+ depremler, beklenen sayı ETAS'tan. Dünya: 70 km'den sığ M5,5+ depremler; 100 km ve 90 gün içinde
öncesi olanlar çıkarılır (artçılar), Türkiye alanı hariç. Bağımsız depremlerde beklenen z ortalaması 0'dır; beta bundan gelir.
İki kestirim, belirsizliklerinin tersiyle ağırlıklandırılıp birleştirilir.
"""
import json
import math
import sys

import ephem
import numpy as np
import pandas as pd

import faktorler as fk
import gelgit as gg
import turkiye_deprem as td


def dogrula():
    gun = np.sort(np.random.default_rng(1).uniform(365, 20000, 1500))
    kon, S = gg.konum(gun), []
    for x in gun:
        j, r = ephem.Date("1990/1/1") + x, []
        yildiz = math.radians((280.46061837 + 360.98564736629 * (x + gg.JD1990 - 2451545)) % 360)
        for c in (ephem.Moon(), ephem.Sun()):
            c.compute(j, epoch=j)
            r += [float(c.g_dec), (float(c.g_ra) - yildiz + math.pi) % (2 * math.pi) - math.pi, c.earth_distance * gg.AB]
        S.append(r)
    S = np.array(S)
    h = gg.yukseklik(gun, kon=[(S[:, 0], S[:, 1], S[:, 2]), (S[:, 3], S[:, 4], S[:, 5])])
    fark = np.rad2deg(np.abs((kon[0][1] - S[:, 1] + np.pi) % (2 * np.pi) - np.pi)).max()
    print(f"Ay boylamında en büyük fark {fark:.3f} derece; gelgit yüksekliğinde {np.abs(gg.yukseklik(gun) - h).max() * 100:.3f} cm")


def turkiye():
    d = td.katalog_oku()
    g0, gt, g1 = int(td.gun(td.OGRENME)), int(td.gun("2020-01-01")), int(td.gun(td.veri_sonu()))
    d, gun = d[d.t < g1], np.arange(g0, g1)
    say, z = np.bincount((d.t.to_numpy()[d.t >= g0] - g0).astype(int), minlength=len(gun)), gg.z_degeri(gun)
    model = td.egit(d, g1, belirsizlik=False, gerinim=td.arka_katmanlar(g1))
    return (*fk.beta_bul(z, td.gunluk_beklenen(model, d, g0, g1), say, std=10), int(say.sum()))


def dunya(yol):
    w = pd.read_csv(yol)
    w = w[(w.depth_km < 70) & (w.magnitude >= 5.45) & ~(w.latitude.between(35.5, 42.5) & w.longitude.between(25.5, 45))].copy()
    w["t"] = (pd.to_datetime(w.time, utc=True, format="mixed") - fk.EPOK).dt.total_seconds() / 86400
    w = w.sort_values("t").reset_index(drop=True)
    e, b, t = np.deg2rad(w.latitude.to_numpy()), np.deg2rad(w.longitude.to_numpy()), w.t.to_numpy()
    X, ilk = np.c_[np.cos(e) * np.cos(b), np.cos(e) * np.sin(b), np.sin(e)], np.ones(len(w), bool)
    for i in range(len(w)):
        j = np.searchsorted(t, t[i] - 90)
        ilk[i] = not (i > j and (X[j:i] @ X[i] > math.cos(100 / 6371)).any())
    w = w[ilk]
    gun = np.arange(-200, int(t.max()) + 1)
    saat = (gun[:, None] + np.arange(24) / 24).ravel()
    K, z = gg.konum(saat), np.empty(len(w))
    for (a, c), ix in w.groupby([np.round(w.latitude / 2) * 2, np.round(w.longitude / 45) * 45]).indices.items():
        q = pd.Series(np.ptp(gg.yukseklik(saat, a, c, K).reshape(-1, 24), axis=1))
        o = q.rolling(365, center=True, min_periods=180)
        z[ix] = ((q - o.mean()) / o.std()).to_numpy()[np.floor(w.t.to_numpy()[ix]).astype(int) + 200]
    bul = lambda v: (float(v.mean() / v.var()), float(1 / np.sqrt(len(v) * v.var())), len(v))
    # CSEP geçmiş sınavı için: her yılın başında yalnızca o güne kadarki dünya depremleriyle
    yillik = {y: bul(z[w.t.to_numpy() < td.gun(f"{y}-01-01")]) for y in range(2020, pd.Timestamp.now().year + 1)}
    (gg.KLASOR / "gelgit_yillik.json").write_text(json.dumps(yillik), encoding="utf-8")
    return bul(z), [[m, n, round(x, 4), round(s, 4)] for m in (6.0, 6.5, 7.0) for x, s, n in [bul(z[w.magnitude.to_numpy() >= m - .05])]]


if __name__ == "__main__":
    if sys.argv[2:] == ["yillik"]:        # yalnızca yıllık dünya katsayıları (gelgit_yillik.json)
        sys.exit(print(dunya(sys.argv[1])))
    dogrula()
    (b1, s1, n1), ((b2, s2, n2), buyuk) = turkiye(), dunya(sys.argv[1])
    a = 1 / s1 ** 2 + 1 / s2 ** 2
    o = dict(beta=round((b1 / s1 ** 2 + b2 / s2 ** 2) / a, 5), se=round(a ** -.5, 5), turkiye=[round(b1, 4), round(s1, 4), n1],
             dunya=[round(b2, 4), round(s2, 4), n2], buyuk=buyuk)
    gg.OGRENIM.write_text(json.dumps(o, ensure_ascii=False, indent=1), encoding="utf-8")
    print(o)
