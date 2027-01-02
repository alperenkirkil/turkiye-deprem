"""
CSEP testleri: depremi öngörme çalışmalarının ortak sınavı (Collaboratory for the Study of Earthquake Predictability).

Geçmiş sınav (sina): her yılın başında yalnızca o ana kadarki veriyle eğitilen model, her hafta gelecek 7 günü binlerce kez canlandırır;
gerçekleşen depremler bu canlandırmalarla karşılaştırılır (Savran vd. 2020, katalog tabanlı testler).
  N: deprem sayısı, S: yer, M: büyüklük (Serafini vd. 2024, yeniden örneklemeli), PL: hepsi birlikte
  Ek etkenler (magma, manyetik, gelgit) etkensiz sisteme göre sınanır; katsayıları da yalnızca önceki veriden öğrenilir.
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
ETKENLER = ("magma", "manyetik", "gelgit")      # isteğe bağlı ek etkenler; "etkenli": bütün sistem x üçü birden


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


# ---- ek etkenler ------------------------------------------------------------
class Etkenler:
    """
    Magma, manyetik ve gelgit çarpanları. Katsayılar her yılın başında yalnızca o güne kadarki veriyle yeniden öğrenilir:
    manyetik 1991'den, magma 2010'dan (haftalık), gelgit 1991'den Türkiye ve 1990'dan dünya depremleriyle.
    """

    def __init__(self, td, d, n=100_000):
        import magma
        self.td, self.d, self.magma, self.L, self.beta = td, d, magma, [], {}
        self.q = pd.read_csv(magma.DEPREM)
        self.dunya = json.loads((KLASOR / "gelgit_yillik.json").read_text(encoding="utf-8"))
        once = []
        td.sina(ilk="2010-01-01", son="2020-01-01", n=n, yaz=False, harita_sakla=once)
        for t0, oran, say in once:
            self.ekle(t0, oran, say)

    def magma_z(self, t0):
        return self.magma.hucre_z(self.magma.durum(t0, self.q)).ravel()

    def ekle(self, t0, oran, say, z=None):
        z = self.magma_z(t0) if z is None else z
        i = np.isfinite(z)
        self.L.append((np.asarray(oran, float).ravel()[i], np.asarray(say).ravel()[i], z[i]))

    def ogren(self, yil, model, t0):
        from scipy.optimize import minimize_scalar
        import faktorler, gelgit
        td = self.td
        o, s, z = (np.concatenate(v) for v in zip(*self.L))
        b_magma = float(minimize_scalar(lambda b: -(s * b * z - o * (np.exp(b * z) - 1)).sum() + 0.5 * (b / 0.3) ** 2, bounds=(-2, 2), method="bounded").x)
        g0, g1 = int(td.gun(td.OGRENME)), int(t0)
        g, gunler = self.d[self.d.t < g1], np.arange(g0, g1)
        say = np.bincount((g.t.to_numpy()[g.t >= g0] - g0).astype(int), minlength=g1 - g0)
        lam = td.gunluk_beklenen(model, g, g0, g1)
        b_man, _ = faktorler.beta_bul(faktorler.manyetik_z(gunler), lam, say)
        b1, s1 = faktorler.beta_bul(gelgit.z_degeri(gunler), lam, say, std=10)
        b2, s2, _ = self.dunya[str(yil)]
        self.beta[yil] = dict(magma=b_magma, manyetik=b_man, gelgit=(b1 / s1 ** 2 + b2 / s2 ** 2) / (1 / s1 ** 2 + 1 / s2 ** 2),
                              magma_deprem=int(s.sum()), oran=float(lam.sum() / say.sum()))

    def carpan(self, yil, t0, pencere):
        """Hücre başına çarpanlar; sitedeki kuralın aynısı: son ölçüm, pencerenin tamamına uygulanır."""
        import faktorler, gelgit
        b, z = self.beta[yil], self.magma_z(t0)
        m = float(faktorler.manyetik_z([int(t0)])[0])
        tam = np.ones(len(z))
        c = dict(magma=np.where(np.isfinite(z), np.exp(b["magma"] * np.nan_to_num(z)), 1.0), manyetik=tam * (math.exp(b["manyetik"] * m) if np.isfinite(m) else 1),
                 gelgit=tam * float(np.exp(b["gelgit"] * gelgit.z_degeri(np.arange(int(t0), int(t0) + pencere))).mean()))
        return c | dict(etkenli=c["magma"] * c["manyetik"] * c["gelgit"]), z


def cogalt(f, rng):
    """Canlandırılan depremleri çarpana göre seyreltir ya da çoğaltır: her deprem ortalama f kez sayılır."""
    return np.repeat(np.arange(len(f)), np.floor(f).astype(int) + (rng.random(len(f)) < f % 1))


# ---- geçmiş sınav -----------------------------------------------------------
def sina(td, ilk="2020-01-01", pencere=7, n=100_000, tohum=17, sakla=None):
    d, parcalar, rng = td.katalog_oku(), td.fay_oku(), np.random.default_rng(tohum)
    son, t0, yil = td.gun(td.veri_sonu() or d.zaman.max()), td.gun(ilk), None
    H = {k: dict(n=[], s=[], pl=[], beklenen=[], ll=[], adet=np.zeros(n), adet5=np.zeros(n), adet6=np.zeros(n), pay=[], log=[]) for k in (*MODELLER, "etkenli")}
    T = {k: dict(beklenen=[], ll=[], log=[]) for k in ETKENLER}
    E, rng_e = Etkenler(td, d), np.random.default_rng(tohum + 1)
    say_, hafta, gercek, mod = [], [], np.zeros(len(KUTU)), {}
    def isle(k, oran, s, c, m):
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
            E.ogren(yil, mod["hepsi"], t0)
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
            isle(k, oran, s, c, m)
            if k == "hepsi":
                f, z = E.carpan(yil, t0, pencere)
                E.ekle(t0, oran, say, z)          # gelecek yılın öğrenimine girer
                for a in ETKENLER:
                    o = oran * f[a]
                    T[a]["beklenen"].append(float(o.sum()))
                    T[a]["ll"].append(float((say * np.log(o)).sum() - o.sum()))
                    T[a]["log"].append(np.log(o[hn]))
                j = cogalt(f["etkenli"][c], rng_e)
                isle("etkenli", oran * f["etkenli"], s[j], c[j], m[j])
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
    # ek etkenler: etkensiz bütün sisteme göre; 2023 ve 2025 dizileri çıkarılınca da
    hafta_ = np.array(hafta)
    dis2 = dis & ~((hafta_ >= "2025-01-15") & (hafta_ < "2025-04-01"))
    o["etken"] = dict(beta=E.beta, test={})
    for a in (*ETKENLER, "etkenli"):
        A, B = (T | H)[a], H["hepsi"]
        al = lambda m: kazanc(np.array(A["ll"])[m], np.array(B["ll"])[m], say_[m], np.concatenate([u - v for u, v, z in zip(A["log"], B["log"], m) if z]),
                              np.array(A["beklenen"])[m].sum(), np.array(B["beklenen"])[m].sum())
        o["etken"]["test"][a] = al(np.ones(len(dis), bool)) | {"dizisiz": al(dis2), "beklenen": float(np.sum(A["beklenen"]))}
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


def etken_ekle(kayit, magma_hucre, manyetik, gelgit):
    """Dondurulacak kayda ek etkenli hızı yazar. magma_hucre: [[hücre, çarpan], ...]; verisi olmayan etken None'dır ve 1 sayılır."""
    m = np.ones(len(ac(kayit["hiz"]["hepsi"])))
    for k, v in magma_hucre or []:
        m[k] = v
    kayit["etken"] = dict(magma=magma_hucre is not None, manyetik=None if manyetik is None else round(manyetik, 5), gelgit=None if gelgit is None else round(gelgit, 5))
    kayit["hiz"]["etkenli"] = paketle(ac(kayit["hiz"]["hepsi"]) * m * (manyetik or 1.0) * (gelgit or 1.0))
    return kayit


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
    hepsi = (*MODELLER, "etkenli")
    t, h, k = d.t.to_numpy(), td.hucre_no(d.x.to_numpy(), d.y.to_numpy()), kutu_no(d.m.to_numpy())
    say, bek, ll, kon, pay, x = [], {z: [] for z in hepsi}, {z: [] for z in hepsi}, [], [], {z: [] for z in hepsi}
    gercek, rng, toplam, S = np.zeros(len(KUTU)), np.random.default_rng(tohum), np.zeros(tekrar), np.zeros(tekrar)
    for bas, son, q in dolan:
        i = (t > bas) & (t <= son)
        oran = {z: ac(q["hiz"].get(z, q["hiz"]["hepsi"])) * (son - bas) for z in hepsi}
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
                         karsi={f"{y}-{z}": kazanc(ll[y], ll[z], say, X[y] - X[z], sum(bek[y]), sum(bek[z]), blok=7)
                                for y, z in (("hepsi", "etas"), ("hepsi", "ortalama"), ("etkenli", "hepsi"))})
    return sonuc


if __name__ == "__main__":
    import turkiye_deprem as td
    r = sina(td)
    SONUC.write_text(json.dumps(r, ensure_ascii=False), encoding="utf-8")
    r.pop("haftalar")
    print(json.dumps(r, ensure_ascii=False, indent=1))
