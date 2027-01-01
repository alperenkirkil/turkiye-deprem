"""
Zamanlama göstergesi: bir yerin (50 km çevresi) şu anki deprem hızı, kendi sakin düzeyinin kaç katı?
Canlandırma yoktur; ETAS'ın anlık hızı doğrudan toplanır. Ölçülen başarı: zamanlama_testi.json.
"""
import json
import math
from pathlib import Path

import numpy as np

TEST = Path(__file__).resolve().parent / "zamanlama_testi.json"
YARICAP = 50.0
ALT = (np.arange(4) + 0.5) / 4 - 0.5      # hücre içinde 4x4 nokta


def izgara(td):
    cx, cy = (q.ravel() for q in np.meshgrid(td.X0 + (np.arange(td.NX) + 0.5) * td.HUCRE * td.KX, td.Y0 + (np.arange(td.NY) + 0.5) * td.HUCRE * td.KY))
    return cx, cy, (np.hypot(cx[:, None] - cx, cy[:, None] - cy) <= YARICAP).astype(np.float32)


def kat_haritasi(model, d, t0, td):
    """Hücre başına: 50 km çevresinin anlık M4,5+ hızı / aynı yerin arka plan hızı."""
    cx, cy, W = izgara(td)
    mu, K, c, p, D, q, a = td.coz(model.teta)
    g = d[d.t < t0][["t", "x", "y", "m"]].to_numpy()
    verim = K * np.exp(a * (g[:, 3] - td.MC)) * np.where((g[:, 3] >= td.BUYUK_M) & (t0 - g[:, 0] < td.BUYUK_GUN), td.BUYUK_KAT, 1)
    k = td.kucuk_ebeveyn(d, t0) if model.kappa > 0 else None
    if k is not None and len(k):
        k = k[["t", "x", "y", "m"]].to_numpy()
        g, verim = np.r_[g, k], np.r_[verim, model.kappa * K * np.exp(a * (k[:, 3] - td.MC))]
    hiz = verim * (p - 1) / c * (1 + (t0 - g[:, 0]) / c) ** (-p)
    arka, alan = mu * model.ap.hucre.ravel(), td.HUCRE ** 2 * td.KX * td.KY / 16 * (q - 1) / math.pi
    art = np.zeros(len(cx))
    for j in range(0, len(g), 2000):
        x, y, m, h = g[j:j + 2000, 1, None], g[j:j + 2000, 2, None], g[j:j + 2000, 3], hiz[j:j + 2000]
        dd = (D * np.exp(td.GAMMA * np.maximum(m - td.MC, 0)))[:, None]
        for ox in ALT * td.HUCRE * td.KX:
            for oy in ALT * td.HUCRE * td.KY:
                art += h @ ((1 + ((x - cx - ox) ** 2 + (y - cy - oy) ** 2) / dd) ** (-q) / dd) * alan
    return 1 + (W @ art) / (W @ arka)


def bugun(model, d, t0, td, en_az=2.0, adet=8, ara=110.0):
    """Olağanın en az iki katına çıkmış, birbirinden ayrı yerler ve bunu başlatan deprem."""
    kat = kat_haritasi(model, d, t0, td)
    cx, cy, _ = izgara(td)
    iller = json.loads(td.ILLER.read_text(encoding="utf-8")) if td.ILLER.exists() else []
    k = td.kucuk_ebeveyn(d, t0)
    son = d[d.t < t0][["t", "x", "y", "m"]].to_numpy()
    son = np.r_[son, k[["t", "x", "y", "m"]].to_numpy()] if k is not None else son
    yerler = []
    for i in np.argsort(-kat):
        if kat[i] < en_az or len(yerler) == adet:
            break
        if any(math.hypot(cx[i] - z["x"], cy[i] - z["y"]) < ara for z in yerler) or not (ad := td.yer_adi(cx[i], cy[i], iller)):
            continue
        yakin = son[(np.hypot(son[:, 1] - cx[i], son[:, 2] - cy[i]) < YARICAP) & (son[:, 0] > t0 - 365)]
        e = None
        if len(yakin):      # bugünkü hıza en çok katkıyı veren deprem
            _, _, c, p, _, _, a = td.coz(model.teta)
            e = yakin[np.argmax(np.exp(a * yakin[:, 3]) * (1 + (t0 - yakin[:, 0]) / c) ** (-p) * np.where(yakin[:, 3] < td.MC - td.DM / 2, model.kappa, 1))]
        yerler.append(dict(x=cx[i], y=cy[i], ad=ad, enlem=float(td.LAT0 + cy[i] / td.KY), boylam=float(td.LON0 + cx[i] / td.KX), kat=float(kat[i]),
                           deprem=None if e is None else [(td.EPOK + td.pd.Timedelta(days=float(e[0]))).isoformat(), float(e[3])]))
    for z in yerler:
        del z["x"], z["y"]
    return dict(kat=[float(f"{v:.3g}") for v in kat], yerler=yerler, test=json.loads(TEST.read_text(encoding="utf-8")) if TEST.exists() else None)
