"""
Ay ve Güneş gelgiti: katı yerin gelgitle yükselip alçalması ve bunun deprem hızına etkisi.

Konumlar Meeus'un (Astronomical Algorithms, 25. ve 47. bölüm) kısaltılmış serilerinden gelir; internete gerek yoktur.
Etken: günlük gelgit aralığının (o gün zeminin en yüksek ve en alçak hâli arasındaki fark) uzun dönem ortalamasına göre
standart değeri z. Deprem hızı exp(beta * z) ile çarpılır. beta, Türkiye'nin ve dünyanın depremlerinden birlikte öğrenilir
(gelgit_ogren.py) ve gelgit_ogrenimi.json'da durur. Gelgit önceden hesaplanabildiği için çarpan, seçilen
sürenin bütün günlerinin ortalamasıdır.
"""
import json
import math
from pathlib import Path

import numpy as np

KLASOR = Path(__file__).resolve().parent
OGRENIM = KLASOR / "gelgit_ogrenimi.json"
ENLEM, BOYLAM = 39.0, 35.0                 # Türkiye'nin ortası
H2, YARICAP, YERCEKIMI = 0.6078, 6.371e6, 9.81
GM_AY, GM_GUNES, AB = 4.9028e12, 1.32712440018e20, 1.495978707e11
JD1990 = 2447892.5
# D, M, M', F katsayıları; boylam (1e-6 derece) ve uzaklık (m)
AY_L = np.array([[0, 0, 1, 0, 6288774, -20905355], [2, 0, -1, 0, 1274027, -3699111], [2, 0, 0, 0, 658314, -2955968],
                 [0, 0, 2, 0, 213618, -569925], [0, 1, 0, 0, -185116, 48888], [0, 0, 0, 2, -114332, -3149],
                 [2, 0, -2, 0, 58793, 246158], [2, -1, -1, 0, 57066, -152138], [2, 0, 1, 0, 53322, -170733],
                 [2, -1, 0, 0, 45758, -204586], [0, 1, -1, 0, -40923, -129620], [1, 0, 0, 0, -34720, 108743],
                 [0, 1, 1, 0, -30383, 104755], [2, 0, 0, -2, 15327, 10321], [0, 0, 1, 2, -12528, 0],
                 [0, 0, 1, -2, 10980, 79661], [4, 0, -1, 0, 10675, -34782], [0, 0, 3, 0, 10034, -23210]], float)
AY_B = np.array([[0, 0, 0, 1, 5128122], [0, 0, 1, 1, 280602], [0, 0, 1, -1, 277693], [2, 0, 0, -1, 173237],
                 [2, 0, -1, 1, 55413], [2, 0, -1, -1, 46271], [2, 0, 0, 1, 32573], [0, 0, 2, 1, 17198]], float)


def konum(gun):
    """gun: 1990-01-01 00:00 UTC'den beri gün. Ay ve Güneş'in tam altındaki enlem ve boylam (radyan) ile uzaklık (m)."""
    gun = np.asarray(gun, float)
    T = (gun + 69 / 86400 + JD1990 - 2451545) / 36525
    D, M, A, F = (np.deg2rad((a + b * T) % 360) for a, b in (
        (297.8501921, 445267.1114034), (357.5291092, 35999.0502909), (134.9633964, 477198.8675055), (93.2720950, 483202.0175233)))
    aci = lambda s: s[0] * D + s[1] * M + s[2] * A + s[3] * F
    l = np.deg2rad(218.3164477 + 481267.88123421 * T + sum(s[4] * np.sin(aci(s)) for s in AY_L) * 1e-6)
    b = np.deg2rad(sum(s[4] * np.sin(aci(s)) for s in AY_B) * 1e-6)
    r = 385000560.0 + sum(s[5] * np.cos(aci(s)) for s in AY_L)
    C = np.deg2rad((1.914602 - .004817 * T) * np.sin(M) + .019993 * np.sin(2 * M) + .000289 * np.sin(3 * M))
    ls, rs = np.deg2rad(280.46646 + 36000.76983 * T) + C, AB * .99972 / (1 + .016708634 * np.cos(M + C))
    e, yildiz = np.deg2rad(23.439291 - .0130042 * T), np.deg2rad(280.46061837 + 360.98564736629 * (gun + JD1990 - 2451545))
    cikti = []
    for l_, b_, r_ in ((l, b, r), (ls, 0 * ls, rs)):
        sag = np.arctan2(np.sin(l_) * np.cos(e) - np.tan(b_) * np.sin(e), np.cos(l_))
        dik = np.arcsin(np.sin(b_) * np.cos(e) + np.cos(b_) * np.sin(e) * np.sin(l_))
        cikti.append((dik, (sag - yildiz + np.pi) % (2 * np.pi) - np.pi, r_))
    return cikti


def yukseklik(gun, enlem=ENLEM, boylam=BOYLAM, kon=None):
    """Katı yerin gelgitle düşey yer değiştirmesi (m)."""
    f, g, u = math.radians(enlem), math.radians(boylam), 0
    for (e, b, r), gm in zip(kon or konum(gun), (GM_AY, GM_GUNES)):
        c = np.sin(f) * np.sin(e) + np.cos(f) * np.cos(e) * np.cos(b - g)
        u = u + gm * YARICAP ** 2 / r ** 3 * (1.5 * c * c - .5)
    return H2 * u / YERCEKIMI


def aralik(gunler, enlem=ENLEM, boylam=BOYLAM):
    """Her günün gelgit aralığı (m): o günün saatlik en yükseği eksi en alçağı."""
    t = (np.asarray(gunler, float)[:, None] + np.arange(24) / 24).ravel()
    return np.ptp(yukseklik(t, enlem, boylam).reshape(-1, 24), axis=1)


def z_degeri(gunler):
    """Türkiye'de günlük gelgit aralığının 1991-2019 ortalamasına göre standart değeri."""
    if not hasattr(z_degeri, "olcu"):
        egitim = aralik(np.arange(365, 10957))
        z_degeri.olcu = egitim.mean(), egitim.std()
    return (aralik(gunler) - z_degeri.olcu[0]) / z_degeri.olcu[1]


def bugun(t0, ufuklar):
    """Her süre için ortalama çarpan ve %90 aralığı."""
    o = json.loads(OGRENIM.read_text(encoding="utf-8"))
    z = z_degeri(np.arange(int(t0), int(t0) + min(max(ufuklar), 6940)))      # 19 yıl: Ay yörüngesinin tam çevrimi
    ort = lambda b, h: float(np.exp(b * z[:h]).mean())
    b, se = o["beta"], o["se"]
    saatlik = np.arange(int(t0), int(t0) + 6940, 1 / 24)
    return dict(beta=b, se=se, z=float(z[0]), aralik=float(aralik([int(t0)])[0]), ort=float(yukseklik(saatlik).mean()), olagan=z_degeri.olcu[0],
                enb=float(np.exp(b * z_degeri(np.arange(int(t0), int(t0) + 6940)).max())), ogrenim=o,
                carpan={str(h): round(ort(b, h), 5) for h in ufuklar},
                alt={str(h): round(min(ort(b - 1.645 * se, h), ort(b + 1.645 * se, h)), 5) for h in ufuklar},
                ust={str(h): round(max(ort(b - 1.645 * se, h), ort(b + 1.645 * se, h)), 5) for h in ufuklar})
