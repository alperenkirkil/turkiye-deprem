"""
CSEP testleri: depremi öngörme çalışmalarının ortak sınavı (Collaboratory for the Study of Earthquake Predictability).

Geçmiş sınav (sina): her yılın başında yalnızca o ana kadarki veriyle eğitilen model, her hafta gelecek 7 günü binlerce kez canlandırır;
gerçekleşen depremler bu canlandırmalarla karşılaştırılır (Savran vd. 2020, katalog tabanlı testler).
  N: deprem sayısı, S: yer, M: büyüklük (Serafini vd. 2024, yeniden örneklemeli), PL: hepsi birlikte
  T: iki modelin deprem başına bilgi kazancı (Rhoades vd. 2011); artçılar bağımsız olmadığı için 4 haftalık blok aralığı da verilir.
Canlı sınav (canli): her gün dondurulan 1 günlük tahmin, süresi dolunca aynı testlerden geçer.
"""
import base64
import json
import math
import zlib
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

KLASOR = Path(__file__).resolve().parent
SONUC = KLASOR / "csep_testi.json"
KUTU = np.arange(4.5, 8.05, 0.1)          # büyüklük aralıkları (0,1)
EN_AZ_DEPREM = 10                         # canlı sınavda sonuç vermek için gereken M4,5+ deprem
MODELLER = {"hepsi": "Bütün sistem", "etas": "Yalnız ETAS", "ortalama": "Uzun dönem ortalaması"}


@contextmanager
def yalin(td):
    """Yalnız ETAS: küçük depremler, M7+ çarpanı, GNSS ve faylar kapalı."""
    eski = td.KUCUK_TETIK, td.BUYUK_KAT
    td.KUCUK_TETIK, td.BUYUK_KAT = False, 1.0
    try:
        yield
    finally:
        td.KUCUK_TETIK, td.BUYUK_KAT = eski


def kutu_no(m):
    return np.clip(np.round((np.asarray(m) - 4.5) * 10).astype(int), 0, len(KUTU) - 1)


# ---- testler ----------------------------------------------------------------
def aralik(ornek, deger):
    """Gözlenen değerin altında kalan ve ona eşit olan canlandırma payları: (F(değer-), F(değer))."""
    o = np.asarray(ornek, float)
    o = o[~np.isnan(o)]
    return float((o < deger - 1e-9).mean()), float((o <= deger + 1e-9).mean())


def hafta_testi(oran, kopya, hucre, n, say):
    """Bir pencerenin N, S ve PL yerleri. oran: hücre başına beklenen; kopya, hucre: canlandırılan depremler; say: gerçekleşen."""
    oran, say = oran.ravel(), say.ravel()
    L, E = np.log(oran), oran.sum()
    adet = np.bincount(kopya, minlength=n)
    top = np.bincount(kopya, L[hucre], minlength=n)
    nobs, tobs = int(say.sum()), float((say * L).sum())
    r = dict(n=aralik(adet, nobs), pl=aralik(top - E, tobs - E), s=None)
    if nobs:
        with np.errstate(invalid="ignore"):
            r["s"] = aralik(np.where(adet > 0, top / np.maximum(adet, 1) - math.log(E), np.nan), tobs / nobs - math.log(E))
    return r, adet


def duzgunluk(ciftler, tohum=1, tekrar=400):
    """
    Model doğruysa gerçekleşenlerin yeri 0-1 arasında düzgün dağılır (kalibrasyon testi, Kolmogorov-Smirnov).
    Eşit değerler rastgele dağıtılır; ortanca p verilir.
    """
    a = np.array(ciftler)
    u = np.random.default_rng(tohum).random((tekrar, len(a)))
    return float(np.median([stats.kstest(a[:, 0] + v * (a[:, 1] - a[:, 0]), "uniform").pvalue for v in u]))


def buyukluk_testi(gercek, beklenen_pay, adetler, tohum=2, tekrar=10_000):
    """M testi. gercek: gözlenen sayılar (kutu); beklenen_pay[w]: pencerenin büyüklük dağılımı; adetler[w]: pencerede gözlenen deprem."""
    rng = np.random.default_rng(tohum)
    P, N = np.asarray(beklenen_pay, float), np.asarray(adetler, int)
    P = P / P.sum(1, keepdims=True)
    ort = (P * N[:, None]).sum(0)
    top = sum(rng.multinomial(k, p, tekrar) for p, k in zip(P, N) if k)

    def uzak(h):
        return ((np.log10(h + 1) - np.log10(ort + 1)) ** 2).sum(-1)

    return float((uzak(top) >= uzak(np.asarray(gercek)) - 1e-12).mean()), ort


def kazanc(ll1, ll2, say, x, n1, n2, blok=4, tekrar=5000):
    """T testi: deprem başına bilgi kazancı, Student aralığı ve blok bootstrap aralığı. x: depremlerdeki ln(oran1/oran2)."""
    N = len(x)
    g = (x.sum() - (n1 - n2)) / N
    yari = stats.t.ppf(0.975, N - 1) * x.std(ddof=1) / math.sqrt(N)
    b = np.arange(len(say)) // blok
    F, K = np.bincount(b, np.asarray(ll1) - np.asarray(ll2)), np.bincount(b, say)
    i = np.random.default_rng(3).integers(0, len(F), (tekrar, len(F)))
    alt, ust = np.quantile(F[i].sum(1) / np.maximum(K[i].sum(1), 1), [0.025, 0.975])
    return dict(g=float(g), t=[float(g - yari), float(g + yari)], blok=[float(alt), float(ust)])


# ---- geçmiş sınav -----------------------------------------------------------
def sina(td, ilk="2020-01-01", pencere=7, n=100_000, tohum=17, sakla=None):
    d, parcalar, rng = td.katalog_oku(), td.fay_oku(), np.random.default_rng(tohum)
    son, t0, yil = td.gun(td.veri_sonu() or d.zaman.max()), td.gun(ilk), None
    H = {k: dict(n=[], s=[], pl=[], beklenen=[], ll=[], adet=np.zeros(n), adet5=np.zeros(n), adet6=np.zeros(n), pay=[], log=[]) for k in MODELLER}
    say_, hafta, gercek, mod = [], [], np.zeros(len(KUTU)), {}
    while t0 + pencere <= son:
        tarih = td.EPOK + pd.Timedelta(days=t0)
        if tarih.year != yil:
            yil, ilkmi = tarih.year, not mod
            tur = 4 if ilkmi else 2
            mod["hepsi"] = td.egit(d, t0, belirsizlik=False, gerinim=td.arka_katmanlar(t0, 2023.1), tur=tur, ilk_teta=None if ilkmi else mod["hepsi"].teta)
            with yalin(td):
                mod["etas"] = td.egit(d, t0, belirsizlik=False, tur=tur, ilk_teta=None if ilkmi else mod["etas"].teta)
            g = d[d.t < t0]
            ort = td.ArkaPlan(g.x, g.y, np.ones(len(g))).hucre * len(g) / t0 * pencere
        fd = td.fay_durumu(parcalar, t0, (pencere,), rng, 4000)
        fay = td.birlesik_kur(fd, parcalar, 0, 1990 + t0 / 365.2425).faylar([f["p"][0] for f in fd]) + td.ek_kirilma(parcalar, pencere)
        h = d[(d.t >= t0) & (d.t < t0 + pencere)]
        hn = td.hucre_no(h.x, h.y)
        say = np.bincount(hn, minlength=td.NX * td.NY)
        say_.append(len(h))
        hafta.append(tarih.date().isoformat())
        np.add.at(gercek, kutu_no(h.m), 1)
        for k in MODELLER:
            if k == "ortalama":                 # Poisson: depremler birbirinden bağımsız
                oran = ort.ravel()
                adet = rng.poisson(oran.sum(), n)
                s, c = np.repeat(np.arange(n), adet), rng.choice(len(oran), adet.sum(), p=oran / oran.sum())
                b = mod["etas"].b
                m = td.MC - td.DM / 2 - np.log(1 - rng.random(len(s)) * (1 - 10 ** (-b * (td.MMAX - td.MC + td.DM / 2)))) / (b * math.log(10))
            else:
                M, fy = mod[k], fay if k == "hepsi" else []
                if k == "etas":
                    with yalin(td):
                        s, x, y, m, ab, _ = td.benzet(M, d, t0, pencere, n, rng, faylar=fy)
                else:
                    s, x, y, m, ab, _ = td.benzet(M, d, t0, pencere, n, rng, faylar=fy)
                c = td.hucre_no(x, y)
                oran = ((math.exp(M.teta[0]) * pencere * M.ap.hucre + (td.fay_hucre(fy) if fy else 0)).ravel()
                        + np.bincount(c[~ab], minlength=td.NX * td.NY) / n)
            q = H[k]
            r, adet = hafta_testi(oran, s, c, n, say)
            q["n"].append(r["n"])
            q["pl"].append(r["pl"])
            if r["s"]:
                q["s"].append(r["s"])
            q["beklenen"].append(float(oran.sum()))
            q["ll"].append(float((say * np.log(oran)).sum() - oran.sum()))
            q["log"].append(np.log(oran[hn]))
            q["adet"] += adet
            q["adet5"] += np.bincount(s[m >= 4.95], minlength=n)
            q["adet6"] += np.bincount(s[m >= 5.95], minlength=n)
            q["pay"].append(np.bincount(kutu_no(m), minlength=len(KUTU)))
            if sakla is not None:
                sakla(hafta[-1], k, oran, s, c, m, h, hn, r)
        t0 += pencere
    say_ = np.array(say_)
    g5, g6 = int(gercek[5:].sum()), int(gercek[15:].sum())
    o = dict(ilk=hafta[0], son=(td.EPOK + pd.Timedelta(days=t0)).date().isoformat(), hafta=len(say_), depremli=int((say_ > 0).sum()), kopya=n,
             gozlenen=dict(M45=int(say_.sum()), M5=g5, M6=g6), model={}, karsi={}, buyukluk=dict(gozlenen=gercek.astype(int).tolist()))
    for k, q in H.items():
        mp, ort_ = buyukluk_testi(gercek, q["pay"], say_)
        o["buyukluk"][k] = np.round(ort_, 2).tolist()
        o["model"][k] = dict(beklenen=float(np.sum(q["beklenen"])),
                             sayi={a: dict(alt=float(np.quantile(q[z], .025)), ust=float(np.quantile(q[z], .975)), ort=float(q[z].mean()),
                                           p=float(min(1, 2 * min((q[z] >= v).mean(), (q[z] <= v).mean())))) for a, z, v in
                                   (("M45", "adet", say_.sum()), ("M5", "adet5", g5), ("M6", "adet6", g6))},
                             N=duzgunluk(q["n"]), S=duzgunluk(q["s"]), PL=duzgunluk(q["pl"]), M=mp,
                             # tek tek haftalarda kalma oranı: model doğruysa yaklaşık %5
                             N_kalan=float(np.mean([a[1] < .025 or 1 - a[0] < .025 for a in q["n"]])),
                             N_fazla=int(sum(1 - a[0] < .025 for a in q["n"])), N_az=int(sum(a[1] < .025 for a in q["n"])),
                             S_kalan=float(np.mean([a[1] < .05 for a in q["s"]])), PL_kalan=float(np.mean([a[1] < .05 for a in q["pl"]])))
    for a, b in (("hepsi", "ortalama"), ("etas", "ortalama"), ("hepsi", "etas")):
        A, B = H[a], H[b]
        o["karsi"][f"{a}-{b}"] = kazanc(A["ll"], B["ll"], say_, np.concatenate(A["log"]) - np.concatenate(B["log"]), sum(A["beklenen"]), sum(B["beklenen"]))
    dis = np.array([not "2023-01-30" <= h < "2024-02-01" for h in hafta])       # 2023 dizisi çıkarılınca
    for a in list(o["karsi"]):
        A, B = (H[z] for z in a.split("-"))
        x = np.concatenate([u - v for u, v, z in zip(A["log"], B["log"], dis) if z])
        o["karsi"][a]["2023siz"] = kazanc(np.array(A["ll"])[dis], np.array(B["ll"])[dis], say_[dis], x, np.array(A["beklenen"])[dis].sum(), np.array(B["beklenen"])[dis].sum())
    # sayıda kalınan haftalar: bütün sistemin beklediğinden çok daha fazla deprem olanlar
    o["asan"] = [[hafta[i], int(say_[i]), round(H["hepsi"]["beklenen"][i], 1)] for i, q in enumerate(H["hepsi"]["n"]) if 1 - q[0] < .025]
    o["haftalar"] = dict(hafta=hafta, gozlenen=say_.tolist(), **{k: np.round(q["beklenen"], 3).tolist() for k, q in H.items()})
    return o


# ---- canlı sınav -------------------------------------------------------------
def paketle(oran):
    """Hücre hızlarını kısa metne çevirir (logaritmik, en çok %0,12 yuvarlama)."""
    q = np.clip(np.round((np.log10(np.maximum(oran, 1e-14)) + 14) * 1000), 0, 65535).astype("<u2")
    return base64.b64encode(zlib.compress(q.tobytes(), 9)).decode()


def ac(metin):
    return 10 ** (np.frombuffer(zlib.decompress(base64.b64decode(metin)), "<u2") / 1000.0 - 14)


def dondurulacak(oranlar, kopya, m, n):
    """Günün 1 günlük M4,5+ tahmini: hücre hızları (üç model), deprem sayısının ve büyüklüğün dağılımı."""
    sayi = np.bincount(np.bincount(kopya, minlength=n)) / n
    kutu = np.bincount(kutu_no(m), minlength=len(KUTU)) / max(len(m), 1)
    return dict(sure_gun=1, hiz={k: paketle(np.asarray(v).ravel()) for k, v in oranlar.items()},
                sayi=[float(f"{v:.3g}") for v in sayi], buyukluk=[float(f"{v:.3g}") for v in kutu])


def canli(kayitlar, d, t_simdi, td, tohum=4, tekrar=10_000):
    """
    Dondurulmuş 1 günlük tahminleri sınar. kayitlar: 't' alanı eklenmiş günlük kayıtlar. Bir deprem, kendisinden önceki son tahmine aittir.
    Depremlerin yerleri o günün haritasından bağımsız çekilir (koşullu S testi); sayı dağılımı canlandırmalardan gelir.
    """
    G = [(q["t"], q["csep"]) for q in kayitlar if q.get("csep")]
    bitis = [min(t + 1, G[i + 1][0] if i + 1 < len(G) else math.inf) for i, (t, _) in enumerate(G)]
    dolan = [(t, b, q) for (t, q), b in zip(G, bitis) if b <= t_simdi]
    sonuc = dict(gun=len(dolan), deprem=0, gereken=EN_AZ_DEPREM, beklenen=None, test=None)
    if not dolan:
        return sonuc
    t, h, k = d.t.to_numpy(), td.hucre_no(d.x.to_numpy(), d.y.to_numpy()), kutu_no(d.m.to_numpy())
    say, bek, ll, kon, pay, x = [], {z: [] for z in MODELLER}, {z: [] for z in MODELLER}, [], [], {z: [] for z in MODELLER}
    gercek, rng, toplam, S = np.zeros(len(KUTU)), np.random.default_rng(tohum), np.zeros(tekrar), np.zeros(tekrar)
    for bas, son, q in dolan:
        i = (t > bas) & (t <= son)
        oran = {z: ac(q["hiz"][z]) * (son - bas) for z in MODELLER}
        say.append(int(i.sum()))
        for z, o in oran.items():
            bek[z].append(o.sum())
            ll[z].append(np.log(o[h[i]]).sum() - o.sum())
            x[z].append(np.log(o[h[i]]))
        gun_sayi = rng.choice(len(q["sayi"]), tekrar, p=np.array(q["sayi"]) / np.sum(q["sayi"]))
        toplam += rng.binomial(gun_sayi, min(son - bas, 1.0))
        L = np.log(oran["hepsi"] / oran["hepsi"].sum())
        kon.append(L[h[i]])
        if i.any():
            S += L[rng.choice(len(L), (tekrar, int(i.sum())), p=np.exp(L) / np.exp(L).sum())].sum(1)
        pay.append(q["buyukluk"])
        np.add.at(gercek, k[i], 1)
    N = sum(say)
    sonuc.update(deprem=N, ilk=dolan[0][0], beklenen={z: float(np.sum(v)) for z, v in bek.items()})
    if N < EN_AZ_DEPREM:
        return sonuc
    X = {z: np.concatenate(v) for z, v in x.items()}
    sonuc["test"] = dict(N=float(min(1, 2 * min((toplam >= N).mean(), (toplam <= N).mean()))), N_aralik=np.quantile(toplam, [.025, .975]).tolist(),
                         S=float((S <= np.concatenate(kon).sum() + 1e-9).mean()), M=buyukluk_testi(gercek, pay, say)[0],
                         karsi={f"hepsi-{z}": kazanc(ll["hepsi"], ll[z], say, X["hepsi"] - X[z], sum(bek["hepsi"]), sum(bek[z]), blok=7) for z in ("etas", "ortalama")})
    return sonuc


if __name__ == "__main__":
    import turkiye_deprem as td
    r = sina(td)
    SONUC.write_text(json.dumps(r, ensure_ascii=False), encoding="utf-8")
    r.pop("haftalar")
    print(json.dumps(r, ensure_ascii=False, indent=1))
