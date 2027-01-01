"""
Dünya öğrenimi: M6+ dünya kataloğundan artçı davranışı, manyetik etki ve uzak tetikleme.

Panelde yalnızca Türkiye gösterilir; buradaki sonuçlar arka planda kullanılır.
Çalıştırma: python dunya.py   (dunya_m6.csv dosyasını okur, dunya_ogrenimi.json yazar; birkaç dakika sürer)
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import beta as binom

import faktorler

KLASOR = Path(__file__).resolve().parent
KATALOG = KLASOR / "dunya_m6.csv"
MC = 6.0
DM = 0.1
DERIN = 70.0
GAMMA = math.log(10)
YER = 6371.0
EGITIM_SONU = 10957.0          # 2020-01-01, 1990-01-01'den gün
BAS = 365.0
# mu [1/gün], K, c [gün], p-1, D [km2, M6 için], q-1, alfa
ORT = np.log([0.25, 0.05, 0.02, 0.15, 400.0, 0.6, 1.8])
STD = np.array([2.0, 1.5, 1.0, 0.7, 1.5, 0.5, 0.5])


def oku():
    d = pd.read_csv(KATALOG)
    d["t"] = (pd.to_datetime(d.time, utc=True, format="ISO8601") - faktorler.EPOK).dt.total_seconds() / 86400
    d["m"] = d.magnitude.round(1)
    return d.sort_values("t").reset_index(drop=True)


def uzaklik(la1, lo1, la2, lo2):
    a, b, c, e = map(np.radians, (la1, lo1, la2, lo2))
    h = np.sin((a - c) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((b - e) / 2) ** 2
    return 2 * YER * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def omori(t, c, p):
    return 1 - (1 + np.maximum(t, 0) / c) ** (1 - p)


def uydur(d, son, tur=5):
    """Küre üzerinde ETAS. Dönen: log-parametreler, standart hatalar, arka plan oranı."""
    d = d[(d.t < son) & (d.depth_km <= DERIN)]
    t, m, la, lo = (d[k].to_numpy() for k in ("t", "m", "latitude", "longitude"))
    n, hedef = len(t), t >= BAS
    R = uzaklik(la[:, None], lo[:, None], la, lo)
    h = np.maximum(np.sort(R, axis=1)[:, 5], 50.0)
    cek = np.exp(-R ** 2 / (2 * h ** 2)) / (2 * np.pi * h ** 2)
    np.fill_diagonal(cek, 0)
    i, j = np.nonzero((t[:, None] > t) & (R < 1500) & hedef[:, None])
    dt, r2, dm = t[i] - t[j], R[i, j] ** 2, m - MC

    def tet(v):
        _, K, c, p1, D, q1, a = np.exp(v)
        dd = D * np.exp(GAMMA * dm[j])
        return K * np.exp(a * dm[j]) * p1 / c * (1 + dt / c) ** (-1 - p1) * q1 / (np.pi * dd) * (1 + r2 / dd) ** (-1 - q1)

    def kayip(v, u):
        mu, K, c, p1, _, _, a = np.exp(v)
        lam = mu * u + np.bincount(i, tet(v), n)
        bek = mu * (son - BAS) + (K * np.exp(a * dm) * (omori(son - t, c, 1 + p1) - omori(BAS - t, c, 1 + p1))).sum()
        return -np.log(lam[hedef]).sum() + bek + 0.5 * (((v - ORT) / STD) ** 2).sum()

    w, v = np.ones(n), ORT.copy()
    for _ in range(tur):
        u = (cek * w).sum(1) / (w.sum() - w) * 0.98 + 0.02 / (4 * np.pi * YER ** 2)
        v = minimize(kayip, v, args=(u,), method="L-BFGS-B", bounds=list(zip(ORT - 4 * STD, ORT + 4 * STD))).x
        w = math.exp(v[0]) * u / (math.exp(v[0]) * u + np.bincount(i, tet(v), n))
    e, k = 1e-2, len(v)
    E, H = np.eye(k) * e, np.zeros((k, k))
    for a in range(k):
        for b in range(a, k):
            H[a, b] = H[b, a] = (kayip(v + E[a] + E[b], u) - kayip(v + E[a] - E[b], u)
                                 - kayip(v - E[a] + E[b], u) + kayip(v - E[a] - E[b], u)) / (4 * e * e)
    return v, np.sqrt(np.diag(np.linalg.inv(H))), float(w.mean())


def gunluk_beklenen(v, d, g0, g1):
    mu, K, c, p1, _, _, a = np.exp(v)
    G = np.arange(g0, g1 + 1)
    return mu + np.diff(((K * np.exp(a * (d.m.to_numpy() - MC)))[:, None] * omori(G[None] - d.t.to_numpy()[:, None], c, 1 + p1)).sum(0))


def b_degeri(m, mc):
    b = math.log10(math.e) / (m.mean() - (mc - DM / 2))
    return b, b / math.sqrt(len(m))


def turkiyeye_cevir(v, b, mc_tr=4.5):
    """M6 eşiğinde öğrenilen üretkenlik ve uzaklık ölçeğini Türkiye'nin M4,5 eşiğine taşır (kendine benzerlik)."""
    v = v.copy()
    fark = MC - mc_tr
    v[1] += fark * (b * math.log(10) - math.exp(v[6]))
    v[4] -= GAMMA * fark
    return v


def uzak_tetikleme(d, esik=7.5, km=1500, gunler=(1, 7, 30), nperm=2000, tohum=2):
    """Büyük bir depremden sonra, km'den uzakta M6+ sayısı artıyor mu? Rastgele zamanlarla karşılaştırma."""
    t, la, lo = (d[k].to_numpy() for k in ("t", "latitude", "longitude"))
    kay = d[(d.m >= esik) & (d.t > 60) & (d.t < t.max() - 30)]
    uzak = [np.sort(t[uzaklik(a, b, la, lo) > km]) for a, b in zip(kay.latitude, kay.longitude)]
    rng = np.random.default_rng(tohum)

    def say(zaman, g):
        return sum(np.searchsorted(z, s + g) - np.searchsorted(z, s, side="right") for z, s in zip(uzak, zaman))

    sonuc = []
    for g in gunler:
        goz = say(kay.t.to_numpy(), g)
        ras = np.array([say(rng.uniform(60, t.max() - 30, len(kay)), g) for _ in range(nperm)])
        sonuc.append(dict(gun=g, kaynak=len(kay), gozlenen=int(goz), beklenen=float(ras.mean()),
                          oran=float(goz / ras.mean()), p=float((ras >= goz).mean()),
                          alt=float(np.quantile(ras, 0.025) / ras.mean()), ust=float(np.quantile(ras, 0.975) / ras.mean())))
    return sonuc


def oran_araligi(k, n):
    return [float(binom.ppf(0.025, k, n - k + 1)) if k else 0.0, float(binom.ppf(0.975, k + 1, n - k)) if k < n else 1.0]


def sonrasi(d, gun=7, km=100, n_benzet=60_000):
    """
    Öncesinde (1 yıl, 200 km) M6+ olmayan sığ bir depremden sonra 'gun' içinde 'km' yakında
    en az bir M6+ ve en az bir daha büyük deprem görülme oranı; aynı büyüklükler için Türkiye modelinin verdiği olasılıkla.
    """
    import turkiye_deprem as td
    model = td.egit(td.katalog_oku(), td.gun("2020-01-01"), belirsizlik=False)
    rng = np.random.default_rng(0)
    d = d[d.depth_km <= DERIN]
    t, m, la, lo = (d[k].to_numpy() for k in ("t", "m", "latitude", "longitude"))
    tablo = []
    for a, b in ((6.0, 6.5), (6.5, 7.0), (7.0, 9.9)):
        m6 = buyuk = 0
        ms = []
        for i in np.nonzero((m >= a) & (m < b) & (t > 400) & (t < t.max() - gun))[0]:
            j = np.searchsorted(t, t[i] - 365)
            if (uzaklik(la[i], lo[i], la[j:i], lo[j:i]) < 200).any():
                continue
            k = np.searchsorted(t, t[i] + gun)
            yakin = m[i + 1:k][uzaklik(la[i], lo[i], la[i + 1:k], lo[i + 1:k]) < km]
            ms.append(m[i])
            m6 += int(len(yakin) > 0)
            buyuk += int((yakin > m[i]).any())
        n, ms = len(ms), np.array(ms)
        tr6 = trb = 0.0
        for mg in np.unique(ms):
            z = pd.DataFrame(dict(t=[10.0], x=[0.0], y=[0.0], m=[mg]))
            s, x, y, mm, *_ = td.benzet(model, z, 10.0001, gun, n_benzet, rng)
            y_ = np.hypot(x, y) < km
            tr6 += (ms == mg).mean() * td.en_az_bir(s[y_ & (mm >= 5.95)], n_benzet)
            trb += (ms == mg).mean() * td.en_az_bir(s[y_ & (mm >= mg + 0.05)], n_benzet)
        tablo.append(dict(aralik=[a, b], n=n, m6=m6 / n, m6_ar=oran_araligi(m6, n), buyuk=buyuk / n,
                          buyuk_ar=oran_araligi(buyuk, n), tr_m6=float(tr6), tr_buyuk=float(trb)))
    return tablo


def m7_carpani(d, katlar=(1.0, 1.5, 2.0, 2.5, 3.0), n_benzet=30_000):
    """
    M7+ sonrası ilk 7 gündeki artçı çarpanı: 2020 öncesi dünya depremlerinden seçilir, 2020 sonrasında sınanır.
    Ölçüt: 7 gün içinde 100 km yakında en az bir M6+ deprem görülmesi.
    """
    import turkiye_deprem as td
    model, rng = td.egit(td.katalog_oku(), td.gun("2020-01-01"), belirsizlik=False), np.random.default_rng(0)
    d = d[d.depth_km <= DERIN]
    t, m, la, lo = (d[k].to_numpy() for k in ("t", "m", "latitude", "longitude"))
    sat = []
    for i in np.nonzero((m >= 7) & (t > 400) & (t < t.max() - 7))[0]:
        j, k = np.searchsorted(t, t[i] - 365), np.searchsorted(t, t[i] + 7)
        if not (uzaklik(la[i], lo[i], la[j:i], lo[j:i]) < 200).any():
            sat.append((t[i], m[i], bool((uzaklik(la[i], lo[i], la[i + 1:k], lo[i + 1:k]) < 100).any())))
    v = pd.DataFrame(sat, columns=["t", "m", "oldu"])
    egitim, eski, L, P = v.t < EGITIM_SONU, td.BUYUK_KAT, {}, {}
    try:
        for f in katlar:
            td.BUYUK_KAT, tablo = f, {}
            for mg in v.m.unique():
                s, x, y, mm, *_ = td.benzet(model, pd.DataFrame(dict(t=[10.0], x=[0.0], y=[0.0], m=[mg])), 10.0001, 7, n_benzet, rng)
                tablo[mg] = td.en_az_bir(s[(np.hypot(x, y) < 100) & (mm >= 5.95)], n_benzet)
            P[f] = v.m.map(tablo).clip(1e-4, 1 - 1e-4)
            L[f] = np.where(v.oldu, np.log(P[f]), np.log1p(-P[f]))
    finally:
        td.BUYUK_KAT = eski
    en = max(katlar, key=lambda f: L[f][egitim].sum())
    return dict(kat=en, n_egitim=int(egitim.sum()), n=int((~egitim).sum()), kazanc=float((L[en] - L[1.0])[~egitim].sum()),
                once=float(P[1.0][~egitim].mean()), sonra=float(P[en][~egitim].mean()), olan=float(v.oldu[~egitim].mean()))


def turkiye_sinavi(v, se):
    """Dünyadan öğrenilen artçı davranışı Türkiye modeline önsel olarak verilirse 2020+ testi iyileşiyor mu?"""
    import turkiye_deprem as td
    ort, std = td.ONSEL_ORT.copy(), td.ONSEL_STD.copy()
    v, se = np.asarray(v), np.asarray(se)
    secenek = {"şimdiki model": (ort, std),
               "yalnızca büyüklük etkisi": (np.r_[ort[:6], v[6]], np.r_[std[:6], 0.05]),
               "hafif etki": (np.r_[ort[0], v[1:]], np.r_[2.0, np.maximum(3 * se[1:], 0.3)]),
               "tam etki": (np.r_[ort[0], v[1:]], np.r_[2.0, np.full(6, 0.03)])}
    w, sonuc = {}, []
    try:
        for ad, (o, s) in secenek.items():
            td.ONSEL_ORT, td.ONSEL_STD = o, s
            w[ad], ozet = td.sina(n=150_000, yaz=False)
            temel = w["şimdiki model"]
            x, n = (w[ad].ll_etas - temel.ll_etas).to_numpy(), w[ad].gozlenen.to_numpy()
            blok = np.arange(len(x)) // 4
            X, N = np.bincount(blok, x), np.bincount(blok, n)
            i = np.random.default_rng(1).integers(0, len(X), (5000, len(X)))
            q = np.quantile(X[i].sum(1) / np.maximum(N[i].sum(1), 1), [0.025, 0.975])
            sonuc.append(dict(ad=ad, fark=float(x.sum() / n.sum()), alt=float(q[0]), ust=float(q[1]), brier=ozet["brier"]))
    finally:
        td.ONSEL_ORT, td.ONSEL_STD = ort, std
    return sonuc


def main():
    d = oku()
    v, se, ap = uydur(d, EGITIM_SONU)
    b, bse = b_degeri(d.m[(d.t < EGITIM_SONU) & (d.depth_km <= DERIN)], MC)
    sig = d[d.depth_km <= DERIN]
    g0, g1 = int(BAS), int(d.t.max())
    lam = gunluk_beklenen(v, sig, g0, g1)
    say = np.bincount((sig.t[(sig.t >= g0) & (sig.t < g1)] - g0).astype(int), minlength=g1 - g0)
    gunler = np.arange(g0, g1)
    egitim = gunler < EGITIM_SONU
    etken = []
    for ad, z in (("Manyetik etkinlik (son 7 gün)", faktorler.manyetik_z(gunler)),
                  ("Gelgit (yeni ay ve dolunay)", faktorler.ay_evresi(gunler))):
        iyi = np.isfinite(z)
        bt, s = faktorler.beta_bul(z[egitim], lam[egitim], say[egitim])
        bh, sh = faktorler.beta_bul(z, lam, say)
        etken.append(dict(ad=ad, n=int(say[iyi].sum()), beta=bt, se=s, beta_hepsi=bh, se_hepsi=sh,
                          test=list(faktorler.kazanc(bt, z[~egitim], lam[~egitim], say[~egitim]))))
    sonuc = dict(deprem=len(d), sig=len(sig), ilk=str(d.time.iloc[0])[:10], son=str(d.time.iloc[-1])[:10],
                 log_parametre=v.tolist(), se=se.tolist(), b=b, b_se=bse, arka_plan=ap,
                 beklenen_test=float(lam[~egitim].sum()), gozlenen_test=int(say[~egitim].sum()),
                 turkiye_log=turkiyeye_cevir(v, b).tolist(), etken=etken, uzak=uzak_tetikleme(d), sonrasi=sonrasi(d), m7=m7_carpani(d))
    sonuc["turkiye_sinavi"] = turkiye_sinavi(sonuc["turkiye_log"], se)
    (KLASOR / "dunya_ogrenimi.json").write_text(json.dumps(sonuc, ensure_ascii=False, indent=1), encoding="utf-8")
    return sonuc


if __name__ == "__main__":
    print(json.dumps(main(), ensure_ascii=False, indent=1))
