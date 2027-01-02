"""
Tahmin karnesi: her gün verilen olasılıklar dondurulur, sonra gerçekleşen depremlerle eşleştirilir.

Kural: bir deprem ancak ONDAN ÖNCE kaydedilmiş bir tahminle eşleştirilir. Tutanlar da kaçanlar da boşa çıkanlar da sayılır.
Bölge, 1,5° x 1° karelere (yaklaşık 130 x 110 km) ayrılır.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

import csep_testi

KLASOR = Path(__file__).resolve().parent
GUNLUK = KLASOR / "gunluk"
DEFTER = KLASOR / "kayit_defteri.csv"
KX_, KY_ = 6, 4            # bir karedeki hücre sayısı (boylam, enlem)
UYARI = 0.05               # karede 7 günlük M5+ olasılığı bu değeri geçerse "yüksek olasılık" sayılır
SURE = 7                   # gün


def kare_no(x, y, td):
    h = td.hucre_no(x, y)
    return (h // td.NX // KY_) * (td.NX // KX_) + (h % td.NX) // KX_


def kare_olasilik(s, x, y, secim, n, td):
    top = (td.NX // KX_) * (td.NY // KY_)
    cift = np.unique(kare_no(x[secim], y[secim], td) * n + s[secim])
    return np.bincount(cift // n, minlength=top) / n


def uzun_donem(d, t0, td, sure=SURE, esik=5.0):
    """Karelerin uzun dönem ortalama olasılığı: geçmiş depremlerin düzleştirilmiş sıklığı."""
    g = d[d.t < t0]
    b, _ = td.b_degeri(g.m.to_numpy())
    hiz = td.ArkaPlan(g.x, g.y, np.ones(len(g))).hucre * len(g) / t0 * 10 ** (-b * (esik - td.MC))
    k = hiz.reshape(td.NY // KY_, KY_, td.NX // KX_, KX_).sum(axis=(1, 3)).ravel()
    return 1 - np.exp(-k * sure)


def kare_sinir(k, td):
    """Karenin sınırları: batı, güney, doğu, kuzey."""
    j, i = divmod(int(k), td.NX // KX_)
    b, e = td.BOYLAM[0] + i * KX_ * td.HUCRE, td.ENLEM[0] + j * KY_ * td.HUCRE
    return [b, e, b + KX_ * td.HUCRE, e + KY_ * td.HUCRE]


def dondur(simdi, bolge, kare5, kare6, uzun5, beklenen_gun, manyetik_carpan, magma_oran=None, csep=None):
    """Günün ilk tahminini değiştirilemez biçimde kaydeder. Aynı gün ikinci kez çağrılırsa dokunmaz."""
    GUNLUK.mkdir(exist_ok=True)
    yol = GUNLUK / f"{simdi:%Y-%m-%d}.json"
    if yol.exists():
        return False
    metin = json.dumps(dict(uretim=simdi.isoformat(), sure_gun=SURE, uyari_esigi=UYARI, bolge_7gun={k: round(v, 6) for k, v in bolge.items()}, kare_M5=np.round(kare5, 6).tolist(),
                            kare_M6=np.round(kare6, 7).tolist(), uzun_donem_M5=np.round(uzun5, 6).tolist(),
                            beklenen_M45_1gun=round(float(beklenen_gun), 5), manyetik_carpan=None if manyetik_carpan is None else round(float(manyetik_carpan), 4),
                            magma_oran=None if magma_oran is None else round(float(magma_oran), 4), csep=csep))
    yol.write_text(metin, encoding="utf-8")
    # Özet (sha256) zinciri: eski bir tahmin sonradan değiştirilirse defterle uyuşmaz
    onceki = DEFTER.read_text(encoding="utf-8").strip().splitlines()[-1].split(",")[-1] if DEFTER.exists() else ""
    ozet = hashlib.sha256((onceki + metin).encode()).hexdigest()
    with open(DEFTER, "a", encoding="utf-8") as f:
        f.write(f"{yol.name},{simdi.isoformat()},{ozet}\n")
    return True


def denetle():
    """Kayıtların sonradan değiştirilip değiştirilmediği."""
    onceki = ""
    for s in DEFTER.read_text(encoding="utf-8").strip().splitlines() if DEFTER.exists() else []:
        ad, _, ozet = s.split(",")
        yol = GUNLUK / ad
        if not yol.exists() or hashlib.sha256((onceki + yol.read_text(encoding="utf-8")).encode()).hexdigest() != ozet:
            return False
        onceki = ozet
    return True


def poisson_araligi(n):
    """Gözlenen n için %95 aralık (yaklaşık, Byar)."""
    alt = 0.0 if n == 0 else n * (1 - 1 / (9 * n) - 1.96 / (3 * math.sqrt(n))) ** 3
    k = n + 1
    return max(alt, 0.0), k * (1 - 1 / (9 * k) + 1.96 / (3 * math.sqrt(k))) ** 3


def esle(d, t_simdi, td):
    """Dondurulmuş tahminleri gerçekleşen depremlerle eşleştirir."""
    kayit = []
    for y in sorted(GUNLUK.glob("*.json")) if GUNLUK.exists() else []:
        k = json.loads(y.read_text(encoding="utf-8"))
        k["t"] = td.gun(k["uretim"])
        kayit.append(k)
    sonuc = dict(ilk=kayit[0]["uretim"] if kayit else None, gun=len(kayit), denetim=denetle(), esik=UYARI,
                 depremler=[], uyarilar=[], beklenen=0.0, beklenen_manyetik=0.0, beklenen_magma=0.0, gozlenen=0)
    sonuc["csep"] = csep_testi.canli(kayit, d, t_simdi, td)
    if not kayit:
        return sonuc
    t, kare = d.t.to_numpy(), kare_no(d.x.to_numpy(), d.y.to_numpy(), td)
    for e, k in zip(d.itertuples(), kare):          # her M5+ deprem: ondan önceki son tahmin ne diyordu?
        onceki = [q for q in kayit if q["t"] < e.t <= q["t"] + q["sure_gun"]]
        if e.m < 5 or not onceki:
            continue
        q = onceki[-1]
        p, u = q["kare_M5"][k], max(q["uzun_donem_M5"][k], 1e-9)
        sonuc["depremler"].append(dict(zaman=e.zaman.isoformat(), m=float(e.m), enlem=e.latitude, boylam=e.longitude, p=p,
                                       kat=p / u, yuksek=p >= UYARI, tahmin=q["uretim"]))
    acik = {}                                       # art arda günlerde süren yüksek olasılık tek uyarı sayılır
    for q in kayit:
        for k, p in enumerate(q["kare_M5"]):
            if p < UYARI:
                continue
            a = acik.get(k)
            if a and q["t"] - a["son_t"] <= 1.6:
                a.update(son_t=q["t"], p=max(a["p"], p))
            else:
                a = acik[k] = dict(kare=kare_sinir(k, td), no=k, ilk=q["uretim"], ilk_t=q["t"], son_t=q["t"], p=p)
                sonuc["uyarilar"].append(a)
    for a in sonuc["uyarilar"]:
        bitis = a["son_t"] + SURE
        tuttu = ((kare == a["no"]) & (d.m.to_numpy() >= 5) & (t > a["ilk_t"]) & (t <= bitis)).any()
        a["durum"] = "tuttu" if tuttu else ("bosa" if bitis <= t_simdi else "suruyor")
    for i, q in enumerate(kayit):                   # hata payı: 1 günlük beklenen sayı ile gerçekleşen
        bit = min(q["t"] + 1, kayit[i + 1]["t"] if i + 1 < len(kayit) else math.inf)
        if q["t"] + 1 <= t_simdi:
            pay = bit - q["t"]
            sonuc["beklenen"] += q["beklenen_M45_1gun"] * pay
            sonuc["beklenen_manyetik"] += q["beklenen_M45_1gun"] * (q["manyetik_carpan"] or 1.0) * pay
            sonuc["beklenen_magma"] += q["beklenen_M45_1gun"] * (q.get("magma_oran") or 1.0) * pay
            sonuc["gozlenen"] += int(((t > q["t"]) & (t <= bit)).sum())
    sonuc["aralik"] = poisson_araligi(sonuc["gozlenen"])
    return sonuc


def gecmis(td, ilk="2003-01-01", karne_ilk="2020-01-01", n=100_000, tohum=9):
    """
    Haftalık tahminleri geriye dönük çıkarır: her hafta yalnızca geçmiş veriyle. Karne 2020'den, arşiv sayfası 2003'ten başlar.
    Dönen: karne özeti, arşiv (hafta başları, bölge ve kare olasılıkları), kare olasılıkları, gerçekleşenler.
    """
    arsiv = dict(ilk=ilk, adim=SURE, p5=[], p6=[], kare5=[], kare6=[])
    d = td.katalog_oku()
    son, rng, parcalar = td.gun(td.veri_sonu()), np.random.default_rng(tohum), td.fay_oku()
    t0, yil, model, dep, P, O = td.gun(ilk), None, None, [], [], []
    while t0 + SURE <= son:
        tarih = td.EPOK + pd.Timedelta(days=t0)
        if tarih.year != yil:
            yil = tarih.year
            model = td.egit(d, t0, belirsizlik=False, gerinim=td.arka_katmanlar(t0, 2023.1), tur=4 if model is None else 2,
                            ilk_teta=None if model is None else model.teta)
            uzun = uzun_donem(d, t0, td)
        fd = td.fay_durumu(parcalar, t0, (SURE,), rng, 2000)
        fay = td.birlesik_kur(fd, parcalar, 0, 1990 + t0 / 365.2425).faylar([f["p"][0] for f in fd]) + td.ek_kirilma(parcalar, SURE)
        s, x, y, m, *_ = td.benzet(model, d, t0, SURE, n, rng, faylar=fay)
        p, p6 = (kare_olasilik(s, x, y, m >= e, n, td) for e in (4.95, 5.95))
        arsiv["p5"].append(round(td.en_az_bir(s[m >= 4.95], n), 4))
        arsiv["p6"].append(round(td.en_az_bir(s[m >= 5.95], n), 5))
        arsiv["kare5"].append(np.round(p * 1e4).astype(int).tolist())        # on binde
        arsiv["kare6"].append(np.round(p6 * 1e5).astype(int).tolist())       # yüz binde
        if t0 < td.gun(karne_ilk):
            t0 += SURE
            continue
        h = d[(d.t >= t0) & (d.t < t0 + SURE) & (d.m >= 5)]
        k = kare_no(h.x.to_numpy(), h.y.to_numpy(), td)
        P.append(p)
        O.append(np.bincount(k, minlength=len(p)) > 0)
        for e, q in zip(h.itertuples(), k):
            dep.append(dict(zaman=e.zaman.isoformat(), m=float(e.m), enlem=e.latitude, boylam=e.longitude, p=float(p[q]),
                            kat=float(p[q] / max(uzun[q], 1e-9)), yuksek=bool(p[q] >= UYARI), tahmin=tarih.isoformat()))
        t0 += SURE
    P, O = np.array(P), np.array(O)
    tablo = []
    for esik in (0.02, 0.05, 0.10, 0.20, 0.51):
        u = P >= esik
        q = [e["p"] >= esik for e in dep]
        tablo.append(dict(esik=esik, uyari=int(u.sum()), tutan=int((u & O).sum()), deprem=len(dep), yakalanan=int(sum(q)),
                          alan=float(u.mean())))
    return dict(ilk=karne_ilk, son=(td.EPOK + pd.Timedelta(days=son)).date().isoformat(), hafta=len(P), depremler=dep, tablo=tablo), arsiv, P, O
