"""
Magma göstergesi.

Magmanın akışını dünya ölçeğinde günlük ölçen bir ağ yoktur. Burada dolaylı bir gösterge kullanılır: genç volkanların
40 km çevresinde son 30 günde olan M3+ deprem sayısı, son 10 yılın ortalamasının kaç katı? Magma yükselirken çevresinde
deprem fırtınası yapabilir (örnek: 2025 Santorini–Amorgos). Gösterge tek başına magma olduğunu kanıtlamaz.
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

KLASOR = Path(__file__).resolve().parent
VOLKAN = KLASOR / "volkanlar.json"
DEPREM = KLASOR / "volkan_depremleri.csv"      # EMSC M3+, volkanların 40 km çevresi: t, enlem, boylam, m
OGRENIM = KLASOR / "magma_ogrenimi.json"
YARICAP, PENCERE, GECMIS = 40.0, 30.0, 3650.0


def volkanlar():
    return json.loads(VOLKAN.read_text(encoding="utf-8"))["volkanlar"]


def yakin_mi(enlem, boylam):
    """Her deprem için volkanlara uzaklık matrisi (volkan x deprem), km."""
    return np.array([np.hypot((np.asarray(boylam) - b) * 111.19 * math.cos(math.radians(e)), (np.asarray(enlem) - e) * 111.19)
                     for _, e, b in volkanlar()])


def durum(t0, q=None):
    """Her volkan için son 30 gündeki sayı, beklenen ortalama ve z = log oranı."""
    import turkiye_deprem as td
    q = pd.read_csv(DEPREM) if q is None else q
    bas = td.gun("2004-01-01")
    R, t = yakin_mi(q.enlem, q.boylam), q.t.to_numpy()
    sonuc = []
    for (ad, e, b), r in zip(volkanlar(), R):
        s = np.sort(t[r < YARICAP])
        n30 = int(np.searchsorted(s, t0) - np.searchsorted(s, t0 - PENCERE))
        b0 = max(bas, t0 - GECMIS)
        ort = float((np.searchsorted(s, t0) - np.searchsorted(s, b0)) * PENCERE / max(t0 - b0, PENCERE))
        sonuc.append(dict(ad=ad, enlem=e, boylam=b, son30=n30, ortalama=ort, z=math.log((n30 + 0.5) / (ort + 0.5))))
    return sonuc


def hucre_z(liste):
    """Hücre başına en yüksek z; volkan çevresi dışında NaN."""
    import turkiye_deprem as td
    cx, cy = np.meshgrid(td.BOYLAM[0] + (np.arange(td.NX) + 0.5) * td.HUCRE, td.ENLEM[0] + (np.arange(td.NY) + 0.5) * td.HUCRE)
    R = yakin_mi(cy.ravel(), cx.ravel()).reshape(len(liste), td.NY, td.NX)
    Z = np.where(R < YARICAP, np.array([v["z"] for v in liste])[:, None, None], -np.inf).max(0)
    return np.where(np.isfinite(Z), Z, np.nan)


def ogren(n=100_000):
    """Katsayı 2010-2019 haftalarından öğrenilir, 2020'den sonra sınanır: volkan çevresinde hız x exp(beta z)."""
    import turkiye_deprem as td
    from scipy.optimize import minimize_scalar
    egitim, sinav = [], []
    td.sina(ilk="2010-01-01", son="2020-01-01", n=n, yaz=False, harita_sakla=egitim)
    w, _ = td.sina(n=n, yaz=False, harita_sakla=sinav)
    q = pd.read_csv(DEPREM)

    def ayikla(h):
        L = []
        for t0, oran, say in h:
            z = hucre_z(durum(t0, q))
            i = np.isfinite(z)
            L.append((oran[i], say[i], z[i]))
        return L

    def ll(b, L):
        return np.array([float((s * b * z - o * (np.exp(b * z) - 1)).sum()) for o, s, z in L])

    E, S = ayikla(egitim), ayikla(sinav)
    amac = lambda b: -(ll(b, E).sum() - 0.5 * (b / 0.3) ** 2)
    b, h = float(minimize_scalar(amac, bounds=(-2, 2), method="bounded").x), 1e-2
    se = 1 / math.sqrt((amac(b + h) - 2 * amac(b) + amac(b - h)) / h ** 2)
    x, N = ll(b, S), sum(int(s.sum()) for _, _, s in sinav)
    F = np.bincount(np.arange(len(x)) // 4, x)
    i = np.random.default_rng(1).integers(0, len(F), (5000, len(F)))
    dis = ~((w.hafta >= "2025-01-15") & (w.hafta < "2025-04-01")).to_numpy()
    sonuc = dict(beta=b, se=se, egitim_deprem=int(sum(s.sum() for _, s, _ in E)), sinav_deprem=int(sum(s.sum() for _, s, _ in S)),
                 test=[float(x.sum() / N), *map(float, np.quantile(F[i].sum(1) / N, [0.025, 0.975]))], santorini_disi=float(x[dis].sum() / N))
    OGRENIM.write_text(json.dumps(sonuc), encoding="utf-8")
    return sonuc


def bugun(t0):
    """Panel ve kayıt için: volkanların durumu ve hücre çarpanları (yalnızca volkan çevresindeki hücreler)."""
    o = json.loads(OGRENIM.read_text(encoding="utf-8"))
    liste = durum(t0)
    z = hucre_z(liste).ravel()
    i = np.nonzero(np.isfinite(z))[0]
    for v in liste:
        v["kat"] = math.exp(o["beta"] * v["z"])
    return dict(o, volkan=liste, hucre=[[int(k), round(math.exp(o["beta"] * z[k]), 4)] for k in i], etki_gun=PENCERE)
