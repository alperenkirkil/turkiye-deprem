#!/usr/bin/env python3
"""
Türkiye Deprem Olasılık İzleme - sürüm 8.8

  python turkiye_deprem.py guncelle   USGS kataloğunu, AFAD son depremleri ve manyetik indeksi tazeler
  python turkiye_deprem.py tahmin     olasılıkları hesaplar, panel.html'i üretir
  python turkiye_deprem.py surekli    ikisini aralıksız tekrarlar (--dakika 15); --bildirim ADRES ile telefona haber verir
  python turkiye_deprem.py senaryo --enlem 38.6 --boylam 39.9 --buyukluk 7.0
                                      "burada böyle bir deprem olsa hangi fay parçası yüklenir?"
  python turkiye_deprem.py csep       CSEP testleri: 2020'den bugüne her hafta, bütün sistem ve yalnız ETAS
  python turkiye_deprem.py sina       2020'den bugüne geçmiş testi ve geriye dönük karne (birkaç dakika)

Bu bir araştırma aracıdır; erken uyarı sistemi DEĞİLDİR. Sarsıntı gelmeden haber vermez,
deprem günü bildirmez. Resmî kaynak AFAD'dır.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.stats import invgauss, norm

import canli
import faktorler
import fay_kaynak
import gelgit
import gerilim
import birlesik
import csep_testi
import dunya_kose
import karne
import magma
import zamanlama

KLASOR = Path(__file__).resolve().parent
KATALOG = KLASOR / "katalog.csv"
HARITA = KLASOR / "harita.json"
FAYLAR = KLASOR / "fay_parcalari.json"
MODEL = KLASOR / "model.json"
TAHMIN = KLASOR / "tahmin.json"
KAYIT = KLASOR / "tahmin_kaydi.csv"
GNSS = KLASOR / "gnss.csv"
ILLER = KLASOR / "iller.json"
SON = KLASOR / "son_depremler.json"
KUCUK = KLASOR / "kucuk_depremler.csv"     # EMSC M3,5+: t (1990-01-01'den gün), enlem, boylam, m
EFSM = KLASOR / "efsm20.json"               # Avrupa Fay Kaynak Modeli 2020
KUCUK_TETIK = True                          # M3,5-4,4 depremler de artçı tetikler
KATMANLAR = ("gnss", "kucuk")
EK_FAY = True
EFSM_PAY = 0.5                              # EFSM20 moment hızının büyük kırılmalarla boşalan payı (varsayım)
INSAR = KLASOR / "insar_gerinim.csv"     # isteğe bağlı: enlem,boylam,gerinim (nanogerinim/yıl)
SITE = KLASOR / "site"
KARNE_SABLON = KLASOR / "karne_sablon.html"
PANEL = KLASOR / "panel.html"
KAYNAK = KLASOR / "kaynak_durumu.json"
DUNYA_SON = KLASOR / "dunya_son.json"
ARSIV = KLASOR / "arsiv_gecmis.json"
ARSIV_SABLON = KLASOR / "arsiv_sablon.html"
BILDIRIM = KLASOR / "bildirim_durumu.json"
SABLON = KLASOR / "panel_sablon.html"

# ---- Ayarlar ---------------------------------------------------------------
BOYLAM = (25.5, 45.0)
ENLEM = (35.5, 42.5)
EN_DERIN = 60.0            # km; daha derin depremler (Girit-Kıbrıs dalması) modele girmez
BASLANGIC = "1990-01-01"   # kataloğun ilk günü
OGRENME = "1991-01-01"     # olabilirlik bu tarihten sonra hesaplanır (öncesi yalnızca tetikleyici)
MC = 4.5                   # tamlık büyüklüğü: altı eksik kaydedilmiş
DM = 0.1                   # büyüklük yuvarlama adımı
MMAX = 8.0                 # üst büyüklük sınırı (varsayım)
MMAX_ARKA = 6.7            # fay modülü açıkken faylardan bağımsız arka plan için üst sınır (çift sayımı önler)
DUZENSIZLIK = (0.3, 0.7)   # kırılma aralıklarının değişkenliği (BPT), varsayım
GAMMA = math.log(10)       # tetikleme alanı 10^M ile büyür (varsayım)
HUCRE = 0.25               # tahmin hücresi, derece
INCE = 0.05                # arka plan yoğunluğunun hesaplandığı ince ızgara, derece
ESIKLER = (4.5, 5.0, 6.0, 7.0)
UFUKLAR = (1, 7, 30, 183, 365, 1826, 3652, 7305, 18262, 36524)      # gün: 1 gün ... 1, 5, 10, 20, 50, 100 yıl
KOPYA = {183: 80_000, 365: 50_000, 1826: 16_000, 3652: 8_000, 7305: 4_000, 18262: 1_600, 36524: 800}      # uzun sürelerde daha az canlandırma yeter
BUYUK_M, BUYUK_GUN, BUYUK_KAT = 6.95, 7.0, 2.0        # M7+ sonrası ilk 7 günün artçı çarpanı; dunya.py m7_carpani ile öğrenildi
GERILIM_DUSUMU = 30.0      # bar; bir kırılmaya kadar biriken gerilim (Toda ve ark. 2023), varsayım
AFAD_GUN = 3               # USGS'te henüz olmayan M4,5+ AFAD kayıtları bu süre boyunca geçici olarak kullanılır
LISTE_TARIHI = 2027.0      # fay_parcalari.json bu tarihe kadar günceldir; sonraki M6,5+ depremler otomatik işlenir
IL_YARICAP = 50.0          # km; il merkezi çevresinde bakılan alan
DUZEYLER = ((6.0, "Belirgin yükselmiş"), (2.5, "Yükselmiş"), (0.0, "Olağan"))   # haftalık M6+ olasılığı / 1990 sonrası gerçek sıklık
USGS = "https://earthquake.usgs.gov/fdsnws/event/1/query"

LAT0 = sum(ENLEM) / 2
LON0 = sum(BOYLAM) / 2
KY = 111.19
KX = KY * math.cos(math.radians(LAT0))
X0, X1 = [(b - LON0) * KX for b in BOYLAM]
Y0, Y1 = [(e - LAT0) * KY for e in ENLEM]
NX, NY = round((BOYLAM[1] - BOYLAM[0]) / HUCRE), round((ENLEM[1] - ENLEM[0]) / HUCRE)
ORAN = round(HUCRE / INCE)
EPOK = pd.Timestamp(BASLANGIC, tz="UTC")

# Zayıf önseller (log uzayında ortalama, std). Az veriyle çözümün kararlı kalması için.
# sıra: mu [1/gün], K, c [gün], p-1, D [km2], q-1, alfa
ONSEL_ORT = np.log([0.01, 0.15, 0.01, 0.15, 25.0, 0.6, 1.8])
ONSEL_STD = np.array([2.0, 1.0, 1.0, 0.7, 1.0, 0.5, 0.25])


# ---- Veri ------------------------------------------------------------------
def gun(zaman):
    """Zaman damgasını 1990-01-01'den beri geçen güne çevirir."""
    z = pd.Timestamp(zaman)
    z = z.tz_localize("UTC") if z.tzinfo is None else z
    return (z - EPOK).total_seconds() / 86400


def usgs_indir(baslangic, bitis, deneme=4):
    sorgu = urllib.parse.urlencode({
        "format": "csv", "starttime": baslangic, "endtime": bitis, "minmagnitude": MC,
        "minlatitude": ENLEM[0], "maxlatitude": ENLEM[1],
        "minlongitude": BOYLAM[0], "maxlongitude": BOYLAM[1],
        "eventtype": "earthquake", "orderby": "time-asc", "limit": 20000})
    for i in range(deneme):
        try:
            istek = urllib.request.Request(f"{USGS}?{sorgu}", headers={"User-Agent": "turkiye-deprem-olasilik/3.0"})
            with urllib.request.urlopen(istek, timeout=60) as y:
                metin = y.read().decode("utf-8")
            break
        except OSError:
            if i == deneme - 1:
                raise
            time.sleep(5 * 2 ** i)
    if not metin.startswith("time,"):
        raise ValueError("USGS yanıtı beklenen biçimde değil")
    d = pd.read_csv(io.StringIO(metin))
    d = d.rename(columns={"depth": "depth_km", "mag": "magnitude", "magType": "magnitude_type"})
    return d[["time", "latitude", "longitude", "depth_km", "magnitude", "magnitude_type", "id"]]


def usgs_guncelle():
    """Son 60 günü yeniden indirir; büyüklüğü düzeltilen ya da silinen kayıtlar da yenilenir."""
    simdi = datetime.now(timezone.utc)
    bitis = simdi.strftime("%Y-%m-%dT%H:%M:%S")
    if KATALOG.exists():
        eski = pd.read_csv(KATALOG)
        eski = eski[~eski.id.str.startswith(("afad", "koeri", "emsc"))]      # geçici kayıtlar her seferinde yeniden eklenir
        t = pd.to_datetime(eski.time, utc=True, format="ISO8601")
        son_kontrol = json.loads((KLASOR / "durum.json").read_text())["son_guncelleme"] \
            if (KLASOR / "durum.json").exists() else t.max().isoformat()
        bas = pd.Timestamp(son_kontrol).tz_convert("UTC") - timedelta(days=60)
        yeni = usgs_indir(bas.strftime("%Y-%m-%dT%H:%M:%S"), bitis)
        eski = eski[(t < bas) & ~eski.id.isin(yeni.id)]
        tum = pd.concat([eski, yeni], ignore_index=True) if len(yeni) else eski
    else:
        tum = usgs_indir(BASLANGIC, bitis)
    gecici = KATALOG.with_suffix(".tmp")
    tum.to_csv(gecici, index=False)
    os.replace(gecici, KATALOG)
    (KLASOR / "durum.json").write_text(json.dumps({"son_guncelleme": simdi.isoformat()}))
    print(f"USGS kataloğu güncel: {len(tum)} deprem")


def canli_guncelle():
    """AFAD (yedek: Kandilli) son depremlerini alır, arşivler ve USGS'te henüz olmayanları geçici olarak ekler."""
    c = canli.son_depremler()
    if c.empty:
        raise OSError("canlı listeler boş döndü")
    canli.arsivle(c)
    SON.write_text(json.dumps(dict(alindi=datetime.now(timezone.utc).isoformat(), kaynak=c.kaynak.iloc[0], liste=[
        [z.isoformat(), round(e, 3), round(b, 3), round(h, 1), m, y] for z, e, b, h, m, y in
        zip(c.time, c.latitude, c.longitude, c.depth_km, c.magnitude, c.yer)]), ensure_ascii=False), encoding="utf-8")
    if not KATALOG.exists():
        return
    k = pd.read_csv(KATALOG)
    k = k[~k.id.str.startswith(("afad", "koeri", "emsc"))]
    yeni = c[(c.time > pd.Timestamp.now(tz="UTC") - timedelta(days=AFAD_GUN))
             & c.latitude.between(*ENLEM) & c.longitude.between(*BOYLAM)]
    ek = canli.eksik_olanlar(yeni, k, MC)
    k = pd.concat([k, ek.assign(time=ek.time.map(lambda z: z.isoformat()))[k.columns]]) if len(ek) else k
    gecici = KATALOG.with_suffix(".tmp")
    k.to_csv(gecici, index=False)
    os.replace(gecici, KATALOG)
    print(f"{c.kaynak.iloc[0]}: {len(c)} son deprem, {len(ek)} tanesi geçici olarak kataloğa eklendi")


def emsc_guncelle():
    """EMSC'den son 60 günün M3+ depremleri: tetikleyici küçük depremler ve magma göstergesi için."""
    simdi = pd.Timestamp.now(tz="UTC")
    bas = simdi - timedelta(days=60)
    for yol in (KUCUK, magma.DEPREM):       # kaynak uzun süre kapalı kaldıysa boşluk da doldurulur
        bas = min(bas, EPOK + pd.Timedelta(days=float(pd.read_csv(yol).t.max()) - 1))
    q = canli.emsc_indir(bas, simdi, 3.0)
    q = q[q.depth_km <= EN_DERIN]           # derin depremler (dalan levha) ne artçı tetikleyicisi ne de magma göstergesi
    if q.empty:
        raise ValueError("boş yanıt")
    q = pd.DataFrame(dict(t=((q.time - EPOK).dt.total_seconds() / 86400).round(3), enlem=q.latitude.round(3), boylam=q.longitude.round(3), m=q.magnitude))
    for yol, sec in ((KUCUK, q.m >= 3.45), (magma.DEPREM, (magma.yakin_mi(q.enlem, q.boylam) < magma.YARICAP).any(0))):
        eski = pd.read_csv(yol)
        gecici = yol.with_suffix(".tmp")
        pd.concat([eski[eski.t < gun(bas)], q[sec]]).sort_values("t").to_csv(gecici, index=False)
        os.replace(gecici, yol)
    print(f"EMSC: son 60 günde {len(q)} adet M3+ deprem")


def dunya_guncelle():
    """USGS'ten dünyadaki M5+ depremler: M6+ olanlar arşive, hepsi ülke tablosuna ve dünya köşesine."""
    yol = KLASOR / "dunya_m6.csv"
    eski = pd.read_csv(yol)
    simdi = datetime.now(timezone.utc)
    bas = min(simdi - timedelta(days=60), pd.to_datetime(eski.time, utc=True, format="ISO8601").max().to_pydatetime())
    if dunya_kose.TABLO.exists():
        bas = min(bas, pd.Timestamp(json.loads(dunya_kose.TABLO.read_text(encoding="utf-8"))["son"]).to_pydatetime())
    q = urllib.parse.urlencode(dict(format="csv", starttime=bas.strftime("%Y-%m-%dT%H:%M:%S"), minmagnitude=5, orderby="time-asc"))
    with urllib.request.urlopen(urllib.request.Request(f"{USGS}?{q}", headers={"User-Agent": "turkiye-deprem"}), timeout=60) as y:
        g = pd.read_csv(io.BytesIO(y.read()))
    hepsi = g.rename(columns=dict(depth="depth_km", mag="magnitude", magType="magnitude_type")).dropna(subset=["latitude", "longitude", "depth_km", "magnitude"])
    if hepsi.empty:
        raise ValueError("boş yanıt")
    dunya_kose.tablo_guncelle(hepsi)
    yeni = hepsi[hepsi.magnitude >= 6]
    t = pd.to_datetime(eski.time, utc=True, format="ISO8601")
    gecici = yol.with_suffix(".tmp")
    pd.concat([eski[(t < bas) & ~eski.id.isin(yeni.id)], yeni[eski.columns]]).to_csv(gecici, index=False)
    os.replace(gecici, yol)
    son5 = hepsi[pd.to_datetime(hepsi.time, utc=True, format="ISO8601") > simdi - timedelta(days=30)].iloc[::-1]
    m5 = [[r.time[:16] + "Z", round(r.latitude, 2), round(r.longitude, 2), round(r.depth_km), round(r.magnitude, 1), k, str(r.place)]
          for r, k in zip(son5.itertuples(), dunya_kose.Ulkeler().bul(son5.latitude, son5.longitude))]
    son = g[(g.mag >= 6) & (pd.to_datetime(g.time, utc=True, format="ISO8601") > simdi - timedelta(days=30))].iloc[::-1]
    DUNYA_SON.write_text(json.dumps(dict(alindi=simdi.isoformat(), m5=m5, liste=[[r.time, round(r.latitude, 2), round(r.longitude, 2), round(r.depth, 0),
                         r.mag, str(r.place)] for r in son.itertuples()]), ensure_ascii=False), encoding="utf-8")
    print(f"Dünya: son 30 günde {len(son)} adet M6+ deprem")


def guncelle():
    """Kaynaklar birbirinden bağımsızdır: biri çökerse diğerleri sürer. Hepsi çökerse hata verir."""
    hata = []
    durum = json.loads(KAYNAK.read_text(encoding="utf-8")) if KAYNAK.exists() else {}
    for ad, is_ in (("USGS", usgs_guncelle), ("AFAD/Kandilli", canli_guncelle), ("Manyetik", faktorler.manyetik_guncelle),
                    ("EMSC", emsc_guncelle), ("Dünya", dunya_guncelle), ("Volkan", dunya_kose.volkan_guncelle), ("Fay", fay_kaynak.denetle)):
        simdi = datetime.now(timezone.utc).isoformat()
        try:
            is_()
            durum[ad] = dict(son=simdi, tamam=True)
        except Exception as h:
            hata.append(ad)
            durum[ad] = dict(durum.get(ad, {}), tamam=False, deneme=simdi)
            print(f"{ad} alınamadı: {h}")
    KAYNAK.write_text(json.dumps(durum, ensure_ascii=False), encoding="utf-8")
    if len(set(hata) - {"Fay"}) == 6:
        raise OSError("hiçbir kaynağa ulaşılamadı")


def katalog_oku():
    d = pd.read_csv(KATALOG).dropna(subset=["time", "latitude", "longitude", "magnitude"])
    d = d.drop_duplicates("id")
    d["zaman"] = pd.to_datetime(d.time, utc=True, format="ISO8601")
    d = d[(d.zaman >= EPOK) & (d.magnitude.round(1) >= MC)
          & (d.depth_km <= EN_DERIN) & d.latitude.between(*ENLEM) & d.longitude.between(*BOYLAM)].sort_values("zaman")
    d["t"] = (d.zaman - EPOK).dt.total_seconds() / 86400
    d["x"] = (d.longitude - LON0) * KX
    d["y"] = (d.latitude - LAT0) * KY
    d["m"] = d.magnitude.round(1)
    return d.reset_index(drop=True)


def veri_sonu():
    """Kataloğun hangi ana kadar eksiksiz olduğu (son başarılı indirme)."""
    durum = KLASOR / "durum.json"
    return pd.Timestamp(json.loads(durum.read_text())["son_guncelleme"]) if durum.exists() else None


# ---- ETAS ------------------------------------------------------------------
def omori_cdf(t, c, p):
    return 1 - (1 + np.maximum(t, 0) / c) ** (1 - p)


def coz(teta):
    mu, K, c, p1, D, q1, a = np.exp(teta)
    return mu, K, c, 1 + p1, D, 1 + q1, a


def b_degeri(m):
    """Aki-Utsu en çok olabilirlik b değeri, yuvarlama düzeltmeli."""
    b = math.log10(math.e) / (m.mean() - (MC - DM / 2))
    return b, b / math.sqrt(len(m))


def dallanma(teta, b):
    """Bir depremin ortalama doğrudan artçı sayısı; 1'in altında olmalı."""
    _, K, _, _, _, _, a = coz(teta)
    beta, L = b * math.log(10), MMAX - MC
    fark = beta - a
    ust = L if abs(fark) < 1e-9 else (1 - math.exp(-fark * L)) / fark
    return K * beta * ust / (1 - math.exp(-beta * L))


def sinir_uzakligi(x, y, n=72):
    """Her depremden bölge kenarına n doğrultudaki uzaklık."""
    th = (np.arange(n) + 0.5) * 2 * np.pi / n
    ct, st = np.cos(th), np.sin(th)
    rx = np.where(ct > 0, X1 - x[:, None], x[:, None] - X0) / np.abs(ct)
    ry = np.where(st > 0, Y1 - y[:, None], y[:, None] - Y0) / np.abs(st)
    return np.minimum(rx, ry)


def gerinim_haritasi(son_yil=None, komsu=8, en_az=40.0):
    """
    GNSS istasyon hızlarından yer kabuğunun ne kadar hızlı gerildiği (yılda milyarda bir), hücre başına.
    Her hücrede yakın istasyonlara ağırlıklı doğrusal hız alanı uydurulur, gerinim hızının büyüklüğü alınır.
    """
    if not GNSS.exists():
        return None
    g = pd.read_csv(GNSS)
    if son_yil:
        g = g[g.son < son_yil]
    g = g[(g.sure >= 2.5) & (g.sd < 0.0015) & (g.sk < 0.0015)]
    x, y = ((g.boylam - LON0) * KX).to_numpy(), ((g.enlem - LAT0) * KY).to_numpy()
    V = g[["vd", "vk"]].to_numpy() * 1e3
    R = np.hypot(x[:, None] - x, y[:, None] - y)      # komşularına göre aykırı istasyonları at
    sira = np.argsort(R, axis=1)[:, 1:9]
    sapma = np.hypot(*(V - np.median(V[sira], axis=1)).T)
    iyi = sapma < np.median(sapma) * 5
    x, y, V = x[iyi], y[iyi], V[iyi]
    cx = X0 + (np.arange(NX) + 0.5) * HUCRE * KX
    cy = Y0 + (np.arange(NY) + 0.5) * HUCRE * KY
    gx, gy = (q.ravel() for q in np.meshgrid(cx, cy))
    r = np.hypot(gx[:, None] - x, gy[:, None] - y)
    h = np.maximum(np.sort(r, axis=1)[:, komsu], en_az)
    w = np.exp(-r ** 2 / (2 * h[:, None] ** 2))
    A = np.stack([np.ones_like(r), x - gx[:, None], y - gy[:, None]], axis=2)
    N = np.einsum("pi,pij,pik->pjk", w, A, A) + np.eye(3) * 1e-9
    c = np.linalg.solve(N, np.einsum("pi,pij,ik->pjk", w, A, V))
    exx, eyy, exy = c[:, 1, 0], c[:, 2, 1], (c[:, 2, 0] + c[:, 1, 1]) / 2
    harita = (np.sqrt(exx ** 2 + eyy ** 2 + 2 * exy ** 2) * 1e3).reshape(NY, NX)   # mm/yıl/km -> nanogerinim/yıl
    if INSAR.exists():      # InSAR gerinim haritası varsa, kapsadığı hücrelerde GNSS ile ortalaması alınır
        q = pd.read_csv(INSAR)
        q = q[q.enlem.between(*ENLEM) & q.boylam.between(*BOYLAM)]
        no = hucre_no((q.boylam - LON0) * KX, (q.enlem - LAT0) * KY)
        say = np.bincount(no, minlength=NX * NY)
        top = np.bincount(no, q.gerinim, NX * NY)
        h = harita.ravel()
        h[say > 0] = (h[say > 0] + top[say > 0] / say[say > 0]) / 2
    return harita


def kucuk_harita(t0, komsu=5, en_az=10.0):
    """EMSC'nin M3,5+ depremlerinden (2004'ten t0'a) yer yoğunluğu. Kümelenmeler, aynı ay ve 30 km içindeki sayıya bölünerek bastırılır."""
    if not KUCUK.exists():
        return None
    q = pd.read_csv(KUCUK)
    q = q[(q.t < t0) & q.enlem.between(*ENLEM) & q.boylam.between(*BOYLAM)]
    if len(q) < 300:                                           # EMSC kaydı 2004'te başlar
        return None
    x, y = ((q.boylam - LON0) * KX).to_numpy(), ((q.enlem - LAT0) * KY).to_numpy()
    A = cKDTree(np.c_[x, y, q.t.to_numpy()])                   # 30 km ve 30 gün aynı ölçekte
    w = 1 / np.array([len(k) for k in A.query_ball_point(A.data, 30)])
    h = np.maximum(cKDTree(np.c_[x, y]).query(np.c_[x, y], komsu + 1)[0][:, -1], en_az)
    cx, cy = X0 + (np.arange(NX) + 0.5) * HUCRE * KX, Y0 + (np.arange(NY) + 0.5) * HUCRE * KY
    return (np.exp(-(cy[:, None] - y) ** 2 / (2 * h ** 2)) * w / h ** 2) @ np.exp(-(cx[:, None] - x) ** 2 / (2 * h ** 2)).T


def efsm_harita(yumusat=10.0):
    """EFSM20 faylarının yıllık moment hızı, fay izleri boyunca dağıtılmış ve 10 km yumuşatılmış."""
    if not EFSM.exists():
        return None
    top = np.zeros((NY, NX))
    cx, cy = X0 + (np.arange(NX) + 0.5) * HUCRE * KX, Y0 + (np.arange(NY) + 0.5) * HUCRE * KY
    for f in json.loads(EFSM.read_text(encoding="utf-8"))["faylar"]:
        x, y = cizgi_noktalari(f["cizgi"], (np.arange(60) + 0.5) / 60)
        s2 = 2 * (yumusat ** 2 + (HUCRE * KY) ** 2 / 12)
        top += 10 ** (f["moment"] - 17) * np.exp(-(cy[:, None] - y) ** 2 / s2) @ np.exp(-(cx[:, None] - x) ** 2 / s2).T / 60
    return top


def arka_katmanlar(t0, gnss_son=None, secim=None):
    """Arka plana karışan haritalar; yalnızca Türkiye testinden geçenler varsayılan olarak kullanılır."""
    h = dict(gnss=lambda: gerinim_haritasi(gnss_son), kucuk=lambda: kucuk_harita(t0), efsm=efsm_harita)
    return [(ad, q) for ad in (KATMANLAR if secim is None else secim) if (q := h[ad]()) is not None]


class ArkaPlan:
    """Değişken bant genişlikli Gauss düzleştirmesi; bölge üzerinde toplamı 1."""

    def __init__(self, x, y, w, komsu=5, en_az=10.0, taban=0.02, gerinim=None, pay=None):
        self.x, self.y, self.w = np.asarray(x), np.asarray(y), np.asarray(w, float)
        r = np.sort(np.hypot(self.x[:, None] - self.x, self.y[:, None] - self.y), axis=1)
        self.h = np.maximum(r[:, min(komsu, len(r) - 1)], en_az)
        gx = X0 + (np.arange(NX * ORAN) + 0.5) * INCE * KX
        gy = Y0 + (np.arange(NY * ORAN) + 0.5) * INCE * KY
        ex = np.exp(-(gx[:, None] - self.x) ** 2 / (2 * self.h ** 2))
        ey = np.exp(-(gy[:, None] - self.y) ** 2 / (2 * self.h ** 2))
        ham = (ey * self.w / (2 * np.pi * self.h ** 2)) @ ex.T
        da = INCE * KX * INCE * KY
        self.alan, self.taban, self.norm = (X1 - X0) * (Y1 - Y0), taban, ham.sum() * da
        sis = (1 - taban) * ham / self.norm + taban / self.alan
        # Ek haritalar (GNSS gerinimi, küçük depremler, fay modeli): karışım payları olabilirliği en büyük yapan değerlerdir
        self.katmanlar, self.g, self.g_dep = [], [], []
        ix = np.clip(((self.x - X0) / (INCE * KX)).astype(int), 0, NX * ORAN - 1)
        iy = np.clip(((self.y - Y0) / (INCE * KY)).astype(int), 0, NY * ORAN - 1)
        for ad, h in ([] if gerinim is None else gerinim if isinstance(gerinim, list) else [("gnss", gerinim)]):
            g = np.kron(h / h.sum(), np.ones((ORAN, ORAN))) / ORAN ** 2 / da
            self.katmanlar.append(ad)
            self.g.append(g)
            self.g_dep.append(g[iy, ix])
        self.pay = np.zeros(len(self.g))
        if self.g:
            if pay is None:
                B = np.array([self._sis_depremlerde(), *self.g_dep])
                p = np.full(len(B), 1 / len(B))
                for _ in range(300):                 # EM: her depremin hangi haritaya ait olduğunun olasılığı
                    r = p[:, None] * B
                    r /= r.sum(0)
                    p = (r * self.w).sum(1) / self.w.sum()
                pay = np.where(p[1:] < 0.01, 0, p[1:])
            self.pay = np.asarray(pay, float)
            sis = (1 - self.pay.sum()) * sis + sum(q * g for q, g in zip(self.pay, self.g))
        self.ince = sis * da
        self.ince /= self.ince.sum()
        self.hucre = self.ince.reshape(NY, ORAN, NX, ORAN).sum(axis=(1, 3))

    def depremlerde(self):
        u = self._sis_depremlerde()
        return (1 - self.pay.sum()) * u + sum(q * g for q, g in zip(self.pay, self.g_dep))

    def _sis_depremlerde(self):
        """Her depremin yerindeki yoğunluk, kendisi dışarıda bırakılarak."""
        r2 = (self.x[:, None] - self.x) ** 2 + (self.y[:, None] - self.y) ** 2
        k = np.exp(-r2 / (2 * self.h ** 2)) / (2 * np.pi * self.h ** 2) * self.w
        np.fill_diagonal(k, 0)
        kalan = np.maximum(self.w.sum() - self.w, 1e-9) / self.w.sum()
        return (1 - self.taban) * k.sum(1) / (self.norm * kalan) + self.taban / self.alan


class Model:
    def __init__(self, teta, b, b_std, ap, kov=None, bilgi=None, kappa=0.0, rho=0.0, kucuk_m=()):
        # kappa: küçük depremin tetikleme çarpanı; rho: M4,5+ deprem başına küçük deprem; kucuk_m: gözlenen küçük büyüklükler
        self.kappa, self.rho, self.kucuk_m = kappa, rho, np.asarray(kucuk_m, float)
        self.teta, self.b, self.b_std, self.ap, self.kov, self.bilgi = teta, b, b_std, ap, kov, bilgi or {}


_kucuk_onbellek = {}


def kucuk_ebeveyn(d, son):
    """
    Tetikleyici olarak kullanılan M3,5-4,4 depremler (EMSC). Ana katalogdaki bir depremle aynı olanlar (60 sn, 50 km) çıkarılır.
    Dönen: t, x, y, m sütunlu tablo.
    """
    if not (KUCUK_TETIK and KUCUK.exists()):
        return None
    an = (KUCUK.stat().st_mtime, len(d), float(d.t.max()) if len(d) else 0)
    if an not in _kucuk_onbellek:
        q = pd.read_csv(KUCUK)
        q = q[(q.m < MC - DM / 2) & q.enlem.between(*ENLEM) & q.boylam.between(*BOYLAM)].sort_values("t")
        q = q.assign(x=(q.boylam - LON0) * KX, y=(q.enlem - LAT0) * KY)
        if len(d):
            A = cKDTree(np.c_[d.t * 86400 / 60, d.x / 50, d.y / 50])
            q = q[A.query(np.c_[q.t * 86400 / 60, q.x / 50, q.y / 50], p=np.inf)[0] > 1]
        _kucuk_onbellek.clear()
        _kucuk_onbellek[an] = q[["t", "x", "y", "m"]].reset_index(drop=True)
    q = _kucuk_onbellek[an]
    return q[q.t < son]


def kucuk_orani(d, kq, son, yil=10):
    """Son 10 yılda, M4,5+ deprem başına kaydedilen M3,5-4,4 deprem sayısı."""
    bas = max(son - yil * 365.25, gun("2004-01-01"))
    return float((kq.t >= bas).sum() / max(((d.t >= bas) & (d.t < son)).sum(), 1))


def egit(d, son, belirsizlik=True, tur=4, gerinim=None, ilk_teta=None):
    """son gününe kadarki depremlerle ETAS parametrelerini ve arka plan haritasını kestirir."""
    kq = kucuk_ebeveyn(d, son)
    d = d[d.t < son]
    t, x, y, m = (d[k].to_numpy() for k in "txym")
    kucuklu = kq is not None and len(kq) > 300
    bas, n = gun(OGRENME), len(t)
    if n < 50:
        raise ValueError("Eğitim için yeterli deprem yok")
    b, b_std = b_degeri(m)
    hedef = t >= bas
    dt = t[:, None] - t
    onceki = dt > 0
    # 300 km'den uzaktaki küçük depremlerin etkisi ihmal edilir (hız için)
    yakin = (np.hypot(x[:, None] - x, y[:, None] - y) < 300) | (m >= 6.5)
    i_h, i_k = np.nonzero(onceki & hedef[:, None] & yakin)
    dt_, r2_ = dt[i_h, i_k], (x[i_h] - x[i_k]) ** 2 + (y[i_h] - y[i_k]) ** 2
    dm, R2 = m - MC, sinir_uzakligi(x, y) ** 2
    hedef_no = np.nonzero(hedef)[0]
    kt, kx, ky, km_ = (kq[k].to_numpy() for k in "txym") if kucuklu else (np.empty(0),) * 4
    ki_h, ki_k = [], []
    for j in range(0, len(kt), 2000):        # 150 km içindeki önceki küçük depremler
        u = slice(j, j + 2000)
        a_, b_ = np.nonzero((t[:, None] > kt[u]) & hedef[:, None] & (np.hypot(x[:, None] - kx[u], y[:, None] - ky[u]) < 150))
        ki_h.append(a_)
        ki_k.append(b_ + j)
    ki_h, ki_k = (np.concatenate(q) if q else np.empty(0, int) for q in (ki_h, ki_k))
    kdt, kr2 = t[ki_h] - kt[ki_k], (x[ki_h] - kx[ki_k]) ** 2 + (y[ki_h] - ky[ki_k]) ** 2
    kR2 = sinir_uzakligi(kx, ky, 24) ** 2
    rho = kucuk_orani(d, kq, son) if kucuklu else 0.0

    def kucuk_tetik(teta, kap):
        """Küçük depremlerin katkısı; kap, büyüklük bağıntısının M4,5 altına uzatılmasına göre çarpandır."""
        if not len(kt):
            return 0.0, 0.0
        _, K, c, p, D, q, a = coz(teta)
        g = kap * K * np.exp(a * (km_ - MC))
        lam = np.bincount(ki_h, g[ki_k] * (p - 1) / c * (1 + kdt / c) ** -p * (q - 1) / (np.pi * D) * (1 + kr2 / D) ** -q, n)
        icerde = (1 - (1 + kR2 / D) ** (1 - q)).mean(1)
        return lam, (g * icerde * (omori_cdf(son - kt, c, p) - omori_cdf(np.maximum(bas - kt, 0), c, p))).sum()

    def tetikleme(teta):
        _, K, c, p, D, q, a = coz(teta)
        dd = D * np.exp(GAMMA * dm)
        return (K * np.exp(a * dm[i_k]) * (p - 1) / c * (1 + dt_ / c) ** -p
                * (q - 1) / (np.pi * dd[i_k]) * (1 + r2_ / dd[i_k]) ** -q)

    def kayip(teta, u):
        teta, lk = teta[:7], teta[7]
        mu, K, c, p, D, q, a = coz(teta)
        k_lam, k_bek = kucuk_tetik(teta, math.exp(lk))
        lam = mu * u + np.bincount(i_h, tetikleme(teta), n) + k_lam
        dd = D * np.exp(GAMMA * dm)
        icerde = (1 - (1 + R2 / dd[:, None]) ** (1 - q)).mean(1)
        zaman = omori_cdf(son - t, c, p) - omori_cdf(bas - t, c, p)
        beklenen = mu * (son - bas) + (K * np.exp(a * dm) * zaman * icerde).sum() + k_bek
        ceza = 0.5 * (((teta - ONSEL_ORT) / ONSEL_STD) ** 2).sum() + 0.5 * lk ** 2
        kd = math.exp(lk) * K * np.exp(a * (km_ - MC)).mean() * rho if len(kt) else 0.0
        ceza += 1e3 * max(0.0, dallanma(teta, b) + kd - 0.95) ** 2
        return -np.log(lam[hedef_no]).sum() + beklenen + ceza

    w, teta = np.ones(n), np.r_[ONSEL_ORT if ilk_teta is None else ilk_teta[:7], 0.0]
    alt_, ust_ = np.r_[ONSEL_ORT - 5 * ONSEL_STD, -5.0], np.r_[ONSEL_ORT + 5 * ONSEL_STD, 3.0]
    for _ in range(tur):   # arka plan / artçı ayrımı ile parametreler sırayla yenilenir
        ap = ArkaPlan(x, y, w, gerinim=gerinim)
        u = ap.depremlerde()
        s = minimize(kayip, teta, args=(u,), method="L-BFGS-B",
                     bounds=list(zip(alt_, ust_)))
        teta = s.x
        mu = math.exp(teta[0])
        w = mu * u / (mu * u + np.bincount(i_h, tetikleme(teta[:7]), n) + kucuk_tetik(teta[:7], math.exp(teta[7]))[0])
    ap = ArkaPlan(x, y, w, gerinim=gerinim)
    kappa, teta = math.exp(teta[7]) if len(kt) else 0.0, teta[:7]
    kov = None
    if belirsizlik:
        h, k = 1e-2, len(teta)
        f = lambda v: kayip(np.r_[v, math.log(max(kappa, 1e-6))], u)
        E, H = np.eye(k) * h, np.zeros((k, k))
        for i in range(k):
            for j in range(i, k):
                H[i, j] = H[j, i] = (f(teta + E[i] + E[j]) - f(teta + E[i] - E[j])
                                     - f(teta - E[i] + E[j]) + f(teta - E[i] - E[j])) / (4 * h * h)
        oz, V = np.linalg.eigh(H)
        kov = V @ np.diag(1 / np.maximum(oz, 1e-2)) @ V.T
    mu, K, c, p, D, q, a = coz(teta)
    bilgi = dict(deprem=n, mu_yil=mu * 365.25, K=K, c_gun=c, p=p, D_km2=D, q=q, alfa=a, b=b,
                 b_std=b_std, dallanma=dallanma(teta, b), arka_plan_orani=float(w.mean()), gnss_payi=float(ap.pay[0]) if len(ap.pay) else 0.0, paylar=dict(zip(ap.katmanlar, ap.pay.tolist())),
                 yakinsadi=bool(s.success), kucuk_kat=kappa, kucuk_sayi=len(kt), kucuk_orani=rho,
                 kucuk_dallanma=float(kappa * K * np.exp(a * (km_ - MC)).mean() * rho) if len(kt) else 0.0)
    return Model(teta, b, b_std, ap, kov, bilgi, kappa, rho, km_)


def gunluk_beklenen(model, d, g0, g1):
    """g0..g1 arasındaki her gün için, o günün tarihçesine göre ETAS'ın beklediği deprem sayısı."""
    mu, K, c, p, D, q, a = coz(model.teta)
    t, x, y, m = (d[k].to_numpy() for k in "txym")
    dd = D * np.exp(GAMMA * (m - MC))
    ic = (1 - (1 + sinir_uzakligi(x, y) ** 2 / dd[:, None]) ** (1 - q)).mean(1)
    G = np.arange(g0, g1 + 1)
    top = ((K * np.exp(a * (m - MC)) * ic)[:, None] * omori_cdf(G[None] - t[:, None], c, p)).sum(0)
    kq = kucuk_ebeveyn(d, g1) if model.kappa > 0 else None
    if kq is not None:                      # M3,5-4,4 depremlerin tetiklemesi
        kt, kg = kq.t.to_numpy(), model.kappa * K * np.exp(a * (kq.m.to_numpy() - MC))
        kg = kg * (1 - (1 + sinir_uzakligi(kq.x.to_numpy(), kq.y.to_numpy(), 24) ** 2 / D) ** (1 - q)).mean(1)
        for j in range(0, len(kt), 500):
            top += (kg[j:j + 500, None] * omori_cdf(G[None] - kt[j:j + 500, None], c, p)).sum(0)
    return mu + np.diff(top)


def manyetik_etki(model, d, t0):
    """Bugünkü manyetik etkinliğin deprem hızını kaç ile çarptığı; katsayı 1991'den bugüne bütün depremlerden öğrenilir."""
    g0, g1 = int(gun(OGRENME)), int(t0)
    d = d[d.t < g1]
    gunler = np.arange(g0, g1 + 1)
    z = faktorler.manyetik_z(gunler)
    if not np.isfinite(z[-1]):
        raise ValueError("son günlerin manyetik verisi eksik")
    say = np.bincount((d.t.to_numpy()[d.t >= g0] - g0).astype(int), minlength=g1 - g0)
    lam = gunluk_beklenen(model, d, g0, g1)
    if abs(lam.sum() / say.sum() - 1) > 0.05:      # model geçmişteki sayıyı tutturmuyorsa katsayı yapay çıkar
        raise ValueError(f"beklenen {lam.sum():.0f}, gözlenen {say.sum()}: etken katsayısı öğrenilemez")
    b, se = faktorler.beta_bul(z[:-1], lam, say)
    son = z[np.isfinite(z)][-1]
    test = json.loads((KLASOR / "faktor_testi.json").read_text(encoding="utf-8"))
    return dict(beta=b, se=se, z=float(son), carpan=math.exp(b * son), alt=math.exp(b * son - 1.645 * abs(se * son)),
                ust=math.exp(b * son + 1.645 * abs(se * son)), test=test)


# ---- Fay parçaları -----------------------------------------------------------
def fay_oku():
    return json.loads(FAYLAR.read_text(encoding="utf-8"))["parcalar"] if FAYLAR.exists() else []


MEKANIZMA = {"sol": (90, 0), "sag": (90, 180), "normal": (50, -90), "ters": (40, 90)}   # eğim, kayma açısı


def km(cizgi):
    L = np.asarray(cizgi, float)
    return np.c_[(L[:, 0] - LON0) * KX, (L[:, 1] - LAT0) * KY]


def boy(xy):
    return float(np.hypot(*np.diff(xy, axis=0).T).sum())


def atim(M, L, egim):
    """Büyüklük ve boydan ortalama atım, m."""
    return gerilim.moment(M) / (gerilim.MU * L * 1e3 * gerilim.KENET / math.sin(math.radians(egim)) * 1e3)


def kirik_bul(M, boylam, enlem, parcalar, harita=None):
    """
    Yeni bir deprem için ilk tahmini kırık: merkez üssüne en yakın fay parçası, büyüklüğün gerektirdiği uzunlukta.
    Gerçek kırık haritası günler sonra belli olur; bu yüzden sonuç geçicidir.
    """
    p = np.array([(boylam - LON0) * KX, (enlem - LAT0) * KY])
    L = gerilim.uzunluk_wc(M)

    def sik(xy):
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
        u = np.linspace(0, s[-1], max(2, int(s[-1])))
        return u, np.c_[np.interp(u, s, xy[:, 0]), np.interp(u, s, xy[:, 1])]

    adaylar = []
    for i, f in enumerate(parcalar):
        u, q = sik(km(f["cizgi"]))
        r = np.hypot(*(q - p).T)
        adaylar.append((r.min(), i, u[r.argmin()]))
    uzak, i, yer = min(adaylar)
    if uzak <= 25:
        f = parcalar[i]
        u, q = sik(km(f["cizgi"]))
        kirilan = [(i, min(1.0, L / u[-1]))]
        if L < u[-1]:
            a = min(max(yer - L / 2, 0), u[-1] - L)
            s = (u >= a) & (u <= a + L)
            parca = [(i, q[s][[0, -1]] if s.sum() > 1 else q)]
        else:
            parca, kalan, acik = [(i, km(f["cizgi"]))], L - u[-1], [i]
            while acik and kalan > 0:       # kırık, uç uca değen komşu parçalara sürer
                son_i, yeni = acik.pop(0), []
                a = km(parcalar[son_i]["cizgi"])
                for j, h in enumerate(parcalar):
                    b = km(h["cizgi"])
                    ara = min(np.hypot(*(a[x] - b[y])) for x in (0, -1) for y in (0, -1))
                    if j not in [k[0] for k in kirilan] and ara < 15 and h["tur"] == f["tur"]:
                        yeni.append((ara, j, b))
                for ara, j, b in sorted(yeni, key=lambda z: z[0]):
                    if kalan < 0.5 * boy(b):
                        continue
                    kirilan.append((j, 1.0))
                    parca.append((j, b))
                    kalan -= boy(b)
                    acik.append(j)
        egim, kay = MEKANIZMA[f["tur"]]
        top = sum(boy(b) for _, b in parca)
        return dict(parcalar=[j for j, o in kirilan if o >= 0.5], dokunan=[j for j, _ in kirilan], ad=" + ".join(parcalar[j]["ad"] for j, _ in kirilan),
                    yuzeyler=[dict(xy=b, egim=egim, kayma=kay, atim=atim(M, top, egim)) for _, b in parca])
    # listede yoksa: haritadaki en yakın fayın doğrultusu
    en = None
    for tur, c in (harita or {}).get("faylar", []):
        u, q = sik(km(c))
        r = np.hypot(*(q - p).T)
        k = r.argmin()
        if en is None or r[k] < en[0]:
            d = q[min(k + 3, len(q) - 1)] - q[max(k - 3, 0)]
            en = (r[k], tur, d / max(np.hypot(*d), 1e-9))
    if en is None or en[0] > 40:
        return None
    egim, kay = MEKANIZMA[en[1]]
    return dict(parcalar=[], dokunan=[], ad="listede olmayan fay", yuzeyler=[dict(
        xy=np.array([p - en[2] * L / 2, p + en[2] * L / 2]), egim=egim, kayma=kay, atim=atim(M, L, egim))])


def yeni_kiriklar(d, parcalar, t0, liste=None, harita=None):
    """Listenin güncellendiği tarihten sonraki M6,5+ depremler: (yıl, kırık, deprem)."""
    liste = LISTE_TARIHI if liste is None else liste
    sonuc = []
    for _, e in d[(d.t < t0) & (d.m >= 6.5) & (1990 + d.t / 365.2425 >= liste)].iterrows():
        k = kirik_bul(e.m, e.longitude, e.latitude, parcalar, harita)
        if k:
            sonuc.append((1990 + e.t / 365.2425, k, e))
    return sonuc


_onbellek = {}


def _aktarim(kaynak, hedef):
    anahtar = (np.asarray(kaynak["xy"]).tobytes(), kaynak["egim"], kaynak["kayma"], round(kaynak["atim"], 4),
               np.asarray(hedef["xy"]).tobytes(), hedef["egim"])
    if anahtar not in _onbellek:
        _onbellek[anahtar] = gerilim.aktarim(kaynak, hedef)
    return _onbellek[anahtar]


def hedef_yuzey(f):
    egim, kay = MEKANIZMA[f["tur"]]
    return dict(xy=km(f["cizgi"]), egim=egim, kayma=kay)


def gerilim_yuku(parcalar, yil, yeni=()):
    """Her parçaya, kendi son kırılmasından bu yana komşu kırılmaların bindirdiği toplam gerilim (bar)."""
    son = []
    for i, f in enumerate(parcalar):
        k = [q[0] for q in (f["kirilma"] or []) if q[0] < yil] + [y for y, q, _ in yeni if i in q["parcalar"]]
        son.append(max(k) if k else None)
    yuk = np.zeros(len(parcalar))
    for i, f in enumerate(parcalar):
        h = hedef_yuzey(f)
        for j, g in enumerate(parcalar):
            if i == j:
                continue
            for q in g["kirilma"] or []:
                # aynı depremde (aynı yıl değeri) birlikte kırılan parçalar birbirini yüklemiş sayılmaz
                if q[0] < yil and (son[i] is None or q[0] > son[i] + 1e-3):
                    y = hedef_yuzey(g)
                    y["atim"] = q[2] if len(q) > 2 and q[2] else atim(g["M"], boy(y["xy"]), y["egim"])
                    a = _aktarim(y, h)
                    yuk[i] += a["ort"] if a else 0
        for y, q, _ in yeni:
            if i not in q["dokunan"] and (son[i] is None or y > son[i]):   # kısmen kırılan parça yüklenmiş sayılmaz
                yuk[i] += sum(a["ort"] for z in q["yuzeyler"] if (a := _aktarim(z, h)))
    return yuk, son


def olay_etkisi(kirik, parcalar, en_az=0.05):
    """Tek bir depremin parçalara etkisi, büyükten küçüğe."""
    s = []
    for i, f in enumerate(parcalar):
        if i in kirik["dokunan"]:
            continue
        a = [q for z in kirik["yuzeyler"] if (q := _aktarim(z, hedef_yuzey(f)))]
        if a:
            ort = sum(q["ort"] for q in a)
            if abs(ort) >= en_az:
                s.append(dict(ad=f["ad"], ort=ort,
                              yil=ort * math.sqrt(f["T"][0] * f["T"][1]) / GERILIM_DUSUMU))
    return sorted(s, key=lambda q: -q["ort"])


def fay_durumu(parcalar, t0, sureler, rng, n=40_000, yeni=(), gerilimli=True):
    """
    Her parça için, son kırılmadan bu yana kırılmadığı bilindiğine göre, önümüzdeki sürelerde kırılma olasılığı.
    Brownian Passage Time modeli; tekrar aralığı, düzensizlik ve tarih belirsizliği örneklenir.
    Uzun süre kırılmamış olmak, kısa tekrar aralıklarını kendiliğinden daha az olası kılar (ağırlık = sağkalım).
    """
    yil = 1990 + t0 / 365.2425
    sonuc = []
    yukler, _ = gerilim_yuku(parcalar, yil, yeni) if gerilimli else (np.zeros(len(parcalar)), None)
    for no, f in enumerate(parcalar):
        alt, ust = np.log(f["T"])
        T = np.exp(rng.normal((alt + ust) / 2, (ust - alt) / (2 * 1.645), n))
        w = np.array(sureler) / 365.2425
        gecmis = [k[:2] for k in (f["kirilma"] or []) if k[0] < yil] + [[y, 0] for y, q, _ in yeni if no in q["parcalar"]]
        if gecmis:
            son, bel = max(gecmis, key=lambda k: k[0])
            gecen = yil - son + rng.uniform(-bel, bel, n)
            # komşulardan gelen yük, fayın saatini ileri ya da geri alır
            gecen = np.maximum(gecen + yukler[no] * T / GERILIM_DUSUMU, 1e-3)
            a2 = rng.uniform(*DUZENSIZLIK, n) ** 2
            dag = invgauss(a2, scale=T / a2)
            S = dag.sf(gecen)
            fark = np.array([dag.sf(gecen) - dag.sf(gecen + k) for k in w])
            # çok kısa sürelerde yuvarlama hatasına karşı yoğunluk x süre
            yog = dag.pdf(gecen)
            fark = np.array([yog * k if k < 0.2 else q for k, q in zip(w, fark)])
            p = fark / np.maximum(S, 1e-300)
        else:
            son, S, p = None, np.ones(n), np.array([1 - np.exp(-k / T) for k in w])
        i = rng.choice(n, 400, p=S / S.sum())
        sonuc.append(dict(ad=f["ad"], M=f["M"], cizgi=f["cizgi"], son=son, T=f["T"], kaynak=f["kaynak"],
                          gecen=None if son is None else yil - son, yuk=float(yukler[no]), tur=f["tur"],
                          saat=float(yukler[no] * math.sqrt(f["T"][0] * f["T"][1]) / GERILIM_DUSUMU),
                          p=[float((q * S).sum() / S.sum()) for q in p], ornek=np.minimum(p[:, i], 1)))
    return sonuc


_ek_fay = {}


def ek_faylar(parcalar):
    """Listede olmayan EFSM20 fayları: yıllık kırılma hızı = pay x moment hızı / en büyük depremin momenti. Son kırılma tarihi bilinmediği için zamandan bağımsız."""
    if not EFSM.exists():
        return []
    anahtar = (len(parcalar), EFSM_PAY)
    if anahtar not in _ek_fay:
        bilinen = np.vstack([np.c_[cizgi_noktalari(f["cizgi"], np.linspace(0, 1, 80))] for f in parcalar]) if parcalar else np.empty((0, 2))
        ek = []
        for f in json.loads(EFSM.read_text(encoding="utf-8"))["faylar"]:
            if f["mmax"] < MMAX_ARKA:
                continue
            q = np.c_[cizgi_noktalari(f["cizgi"], np.linspace(0, 1, 60))]
            ic = (q[:, 0] > X0) & (q[:, 0] < X1) & (q[:, 1] > Y0) & (q[:, 1] < Y1)
            uzak = cKDTree(bilinen).query(q)[0] > 15 if len(bilinen) else np.ones(len(q), bool)
            if ic.mean() > 0.5 and uzak.mean() > 0.7:
                ek.append(dict(no=f["no"], M=min(f["mmax"], MMAX), cizgi=f["cizgi"], kayma=f["kayma"],
                               hiz=EFSM_PAY * 10 ** f["moment"] / 10 ** (1.5 * f["mmax"] + 9.05)))
        _ek_fay[anahtar] = ek
    return _ek_fay[anahtar]


def ek_kirilma(parcalar, gunler):
    return [(1 - math.exp(-f["hiz"] * gunler / 365.2425), f["M"], f["cizgi"]) for f in ek_faylar(parcalar)] if EK_FAY else []


def birlesik_kur(durum, parcalar, hi, yil):
    """Fay durumundan birlikte kırılma modeli; hi: olasılıkların alınacağı süre."""
    dol = [1.0 if f["gecen"] is None else f["gecen"] / math.sqrt(f["T"][0] * f["T"][1]) + f["yuk"] / GERILIM_DUSUMU for f in durum]
    return birlesik.Birlesik(parcalar, [f["p"][hi] for f in durum], dol, yil, BU)


def cizgi_noktalari(cizgi, u):
    """Bir ya da birden çok çizgi üzerinde 0-1 arası u konumlarının km koordinatları."""
    xy = [km(c) for c in (cizgi if np.ndim(cizgi[0][0]) else [cizgi])]
    son = np.cumsum([boy(q) for q in xy])
    u = np.asarray(u, float) * son[-1]
    no = np.minimum(np.searchsorted(son, u, side="right"), len(xy) - 1)
    X, Y = np.empty(len(u)), np.empty(len(u))
    for i, q in enumerate(xy):
        k = no == i
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
        v = u[k] - (son[i] - s[-1])
        X[k], Y[k] = np.interp(v, s, q[:, 0]), np.interp(v, s, q[:, 1])
    return X, Y


def fay_hucre(faylar):
    """Fay kırılmalarının hücre başına beklenen sayısı."""
    top = np.zeros(NX * NY)
    for p, M, cizgi, *_ in faylar:
        x, y = cizgi_noktalari(cizgi, (np.arange(500) + 0.5) / 500)
        top += p * np.bincount(hucre_no(x, y), minlength=NX * NY) / 500
    return top.reshape(NY, NX)


OLAY_SINIRI = 1.5e7        # bir seferde canlandırılan olay sayısı; büyük bir depremden sonra bellek taşmasın


def olay_tahmini(model, d, t0, sure, teta=None):
    """Kopya başına kabaca kaç olay (küçükler dahil) ve kaç M4,5+ deprem canlandırılacağı."""
    mu, K, c, p, D, q, a = coz(model.teta if teta is None else teta)
    g = d[d.t < t0]
    t, m = g.t.to_numpy() - t0, g.m.to_numpy()
    pay = omori_cdf(sure - t, c, p) - omori_cdf(-t, c, p)
    ilk = mu * sure + (K * np.exp(a * (m - MC)) * pay * np.where((m >= BUYUK_M) & (t > -BUYUK_GUN), BUYUK_KAT, 1)).sum()
    rho = model.rho if model.kappa > 0 else 0.0
    dal = min(0.9, (dallanma(model.teta if teta is None else teta, model.b) + model.bilgi.get("kucuk_dallanma", 0)) * omori_cdf(sure, c, p))
    return ilk * (1 + rho) / (1 - dal), ilk / (1 - dal)


def benzet(model, d, t0, sure, n, rng, teta=None, b=None, faylar=()):
    """
    t0'dan başlayan 'sure' günü n kez canlandırır; çok olay beklenirse işi parçalara böler.
    Dönen: kopya no, x, y, m, doğrudan arka plan mı, zaman.
    """
    adet = max(1, min(n, math.ceil(n * olay_tahmini(model, d, t0, sure, teta)[0] / OLAY_SINIRI)))
    if adet == 1:
        return _benzet(model, d, t0, sure, n, rng, teta, b, faylar)
    sinir, parca = np.linspace(0, n, adet + 1).astype(int), []
    for u, v in zip(sinir[:-1], sinir[1:]):
        r = _benzet(model, d, t0, sure, int(v - u), rng, teta, b, faylar)
        parca.append((r[0] + u, *r[1:]))
    return tuple(np.concatenate(z) for z in zip(*parca))


def _benzet(model, d, t0, sure, n, rng, teta=None, b=None, faylar=()):
    teta = model.teta if teta is None else teta
    b = model.b if b is None else b
    mu, K, c, p, D, q, a = coz(teta)
    beta = b * math.log(10)

    def buyukluk(k, ust=MMAX):
        return MC - DM / 2 - np.log(1 - rng.random(k) * (1 - math.exp(-beta * (ust - MC + DM / 2)))) / beta

    def konum(x, y, m):
        dd = D * np.exp(GAMMA * (m - MC))
        r = np.sqrt(dd * ((1 - rng.random(len(x))) ** (-1 / (q - 1)) - 1))
        f = rng.random(len(x)) * 2 * np.pi
        return x + r * np.cos(f), y + r * np.sin(f)

    def omori_ters(u):
        return c * ((1 - u) ** (1 / (1 - p)) - 1)

    kappa, rho = (model.kappa, model.rho) if model.kappa > 0 and len(model.kucuk_m) else (0.0, 0.0)

    def verim(m):
        """Deprem başına beklenen M4,5+ artçı; küçük depremlerde kappa çarpanıyla."""
        v = K * np.exp(a * (m - MC))
        return np.where(m < MC - DM / 2, kappa * v, v)

    def dogur(pt, pm, kopya):
        """Ebeveynlerin (zaman pt, t0'a göre) pencere içindeki M4,5+ ve küçük artçıları: (ebeveyn no, zaman, küçük mü)."""
        alt, ust = omori_cdf(-pt, c, p), omori_cdf(sure - pt, c, p)
        lam = verim(pm) * np.maximum(ust - alt, 0) * kopya
        nos, zam, kuc = [], [], []
        for oran, kucuk in ((1.0, False), (rho, True)):
            if oran <= 0:
                continue
            i = np.repeat(np.arange(len(pt)), rng.poisson(lam * oran))
            nos.append(i)
            zam.append(pt[i] + omori_ters(alt[i] + rng.random(len(i)) * (ust[i] - alt[i])))
            kuc.append(np.full(len(i), kucuk))
            e = np.nonzero((pm >= BUYUK_M) & (pt > -BUYUK_GUN))[0] if BUYUK_KAT > 1 else ()
            if len(e):                       # M7+ depremlerin ilk BUYUK_GUN gününde ek artçılar
                a_, u_ = omori_cdf(-pt[e], c, p), omori_cdf(np.minimum(sure - pt[e], BUYUK_GUN), c, p)
                k_ = np.repeat(np.arange(len(e)), rng.poisson(verim(pm[e]) * np.maximum(u_ - a_, 0) * (BUYUK_KAT - 1) * kopya * oran))
                nos.append(e[k_])
                zam.append(pt[e[k_]] + omori_ters(a_[k_] + rng.random(len(k_)) * (u_[k_] - a_[k_])))
                kuc.append(np.full(len(k_), kucuk))
        return np.concatenate(nos), np.concatenate(zam), np.concatenate(kuc)

    def boyut(kucuk):
        m = np.empty(len(kucuk))
        m[~kucuk] = buyukluk(int((~kucuk).sum()))
        m[kucuk] = rng.choice(model.kucuk_m, int(kucuk.sum())) if kucuk.any() else 0
        return m

    # 1) arka plan depremleri (küçükler yalnızca tetikleyici olarak)
    nesil, sonuc = [], []
    for oran, kucuk in ((1.0, False), (rho, True)):
        k = rng.poisson(mu * sure * n * oran)
        hc = rng.choice(model.ap.ince.size, k, p=model.ap.ince.ravel())
        gy, gx = np.divmod(hc, NX * ORAN)
        nesil.append((rng.integers(0, n, k), rng.random(k) * sure, X0 + (gx + rng.random(k)) * INCE * KX, Y0 + (gy + rng.random(k)) * INCE * KY,
                      boyut(np.ones(k, bool)) if kucuk else buyukluk(k, MMAX_ARKA if len(faylar) else MMAX)))
        if not kucuk:
            sonuc.append((*nesil[-1], np.ones(k, bool)))
    # 1b) fay parçalarının kırılması: (olasılık, büyüklük, çizgi)
    for olas, fm, cizgi, *_ in faylar:
        j = rng.binomial(n, olas)
        fx, fy = cizgi_noktalari(cizgi, rng.random(j))
        nesil.append((rng.choice(n, j, replace=False), rng.random(j) * sure, fx, fy, np.minimum(rng.normal(fm, 0.1, j), MMAX + 0.05)))
        sonuc.append((*nesil[-1], np.ones(j, bool)))
    # 2) geçmiş depremlerin bu penceredeki artçıları (d boşsa sakin dönem: geçmiş katılmaz)
    g = d[d.t < t0]
    gt, gx, gy, gm = (g[k].to_numpy() for k in "txym")
    kq = kucuk_ebeveyn(d, t0) if kappa > 0 and len(d) else None
    if kq is not None and len(kq):
        gt, gx, gy, gm = (np.r_[u, kq[k].to_numpy()] for u, k in zip((gt, gx, gy, gm), "txym"))
    if len(gt):
        i, at, kucuk = dogur(gt - t0, gm, n)
        ax, ay = konum(gx[i], gy[i], np.maximum(gm[i], MC))
        nesil.append((rng.integers(0, n, len(i)), at, ax, ay, boyut(kucuk)))
        sonuc.append((*(q[~kucuk] for q in nesil[-1]), np.zeros(int((~kucuk).sum()), bool)))
    S, T, X, Y, M = (np.concatenate(z) for z in zip(*nesil))
    del nesil
    # 3) artçıların artçıları
    for _ in range(200):
        i, nt, kucuk = dogur(T, M, 1)
        if not len(i) or len(i) > 2e8:
            break
        nx, ny = konum(X[i], Y[i], np.maximum(M[i], MC))
        S, T, X, Y, M = S[i], nt, nx, ny, boyut(kucuk)
        sonuc.append((*(q[~kucuk] for q in (S, T, X, Y, M)), np.zeros(int((~kucuk).sum()), bool)))
    s, t, x, y, m, ab = (np.concatenate(z) for z in zip(*sonuc))
    ic = (x >= X0) & (x < X1) & (y >= Y0) & (y < Y1)
    return s[ic], x[ic], y[ic], m[ic], ab[ic], t[ic]


def hucre_no(x, y):
    ix = np.clip(((np.asarray(x) - X0) / (HUCRE * KX)).astype(int), 0, NX - 1)
    iy = np.clip(((np.asarray(y) - Y0) / (HUCRE * KY)).astype(int), 0, NY - 1)
    return iy * NX + ix


def en_az_bir(s, n):
    return len(np.unique(s)) / n


def hucre_olasilik(s, x, y, secim, n):
    """Her hücrede en az bir deprem olasılığı."""
    cift = np.unique(hucre_no(x[secim], y[secim]) * n + s[secim])
    return (np.bincount(cift // n, minlength=NX * NY) / n).reshape(NY, NX)


def yer_adi(x, y, iller):
    """En yakın il merkezine göre kısa tarif; 120 km'den uzaksa None."""
    r = [(math.hypot(x - (b - LON0) * KX, y - (e - LAT0) * KY), ad, (b - LON0) * KX, (e - LAT0) * KY) for ad, e, b in iller]
    u, ad, ix, iy = min(r)
    if u > 120:
        return None
    if u < 12:
        return f"{ad} çevresi"
    yon = ("doğusu", "kuzeydoğusu", "kuzeyi", "kuzeybatısı", "batısı", "güneybatısı", "güneyi", "güneydoğusu")[round(math.degrees(math.atan2(y - iy, x - ix)) / 45) % 8]
    return f"{ad} merkezinin {round(u / 5) * 5} km {yon}"


def gr_pay(e, b, ust):
    """M4,5+ depremlerin e ve üstü olan payı (üst sınırlı Gutenberg-Richter)."""
    be, L0 = b * math.log(10), MC - DM / 2
    return max(0.0, (math.exp(-be * (e - DM / 2 - L0)) - math.exp(-be * (ust - L0))) / (1 - math.exp(-be * (ust - L0))))


def hucre_hizi(e, model, artci, n, fay, gunler):
    """
    Hücre başına beklenen M'e'+ deprem sayısı: süren artçılar + arka plan + fay kırılmaları.
    Büyük depremler canlandırmada seyrek olduğu için, M6 ve M7 haritası bu toplamdan hesaplanır (gürültüsüz).
    """
    h = artci / n * gr_pay(e, model.b, MMAX) + math.exp(model.teta[0]) * gunler * model.ap.hucre * gr_pay(e, model.b, MMAX_ARKA if fay else MMAX)
    return h + fay_hucre([(p * norm.cdf((M - e + DM / 2) / 0.1), M, c) for p, M, c, *_ in fay])


def one_cikan(e, hiz, hiz0, benzetim, benzetim0, n, yakin_fay, adet=8, yaricap=IL_YARICAP, ara=110.0):
    """Haritada 50 km çevresinde M'e'+ olasılığı en yüksek olan, birbirinden ayrı yerler."""
    iller = json.loads(ILLER.read_text(encoding="utf-8")) if ILLER.exists() else []
    cx, cy = (q.ravel() for q in np.meshgrid(X0 + (np.arange(NX) + 0.5) * HUCRE * KX, Y0 + (np.arange(NY) + 0.5) * HUCRE * KY))
    W = np.hypot(cx[:, None] - cx, cy[:, None] - cy) <= yaricap
    top, aday, sonuc = W @ hiz.ravel(), [], []

    def olas(i, h, z):
        if e >= 5.95:
            return float(1 - math.exp(-h.ravel()[W[i]].sum()))
        s, x, y, m = z
        return en_az_bir(s[(np.hypot(x - cx[i], y - cy[i]) < yaricap) & (m >= e - DM / 2)], n)

    for i in np.argsort(-top):
        if all(math.hypot(cx[i] - cx[j], cy[i] - cy[j]) >= ara for j in aday) and (ad := yer_adi(cx[i], cy[i], iller)):
            aday.append(i)
            p, sakin = olas(i, hiz, benzetim), olas(i, hiz0, benzetim0)
            fay = max(((q, ad_) for q, ad_, xy in yakin_fay(e) if np.hypot(xy[:, 0] - cx[i], xy[:, 1] - cy[i]).min() < yaricap), default=(0, ""))
            neden = f"bekleyen fay: {fay[1]}" if fay[0] > 0.3 * p else "süren artçılar" if p > 1.5 * sakin else "sık deprem görülen alan"
            sonuc.append(dict(ad=ad, enlem=float(LAT0 + cy[i] / KY), boylam=float(LON0 + cx[i] / KX), p=p, sakin=sakin, neden=neden))
            if len(aday) == adet:
                break
    return sorted(sonuc, key=lambda q: -q["p"])


def sira_etkisi(parcalar, durum, t0, gunler=1826, en_az=0.002):
    """
    Kırılma sırası: parça i bugün kırılsa, komşu j'nin sonraki 5 yıldaki kırılma olasılığı ne olur?
    Sıra önemlidir; i'nin j'ye etkisi, j'nin i'ye etkisine eşit değildir.
    """
    yil, sonuc = 1990 + t0 / 365.2425, []
    hi = UFUKLAR.index(gunler)
    for i, f in enumerate(parcalar):
        if durum[i]["p"][hi] < 0.005:
            continue
        kaynak = hedef_yuzey(f)
        kaynak["atim"] = atim(f["M"], boy(kaynak["xy"]), kaynak["egim"])
        etki = []
        for j, g in enumerate(parcalar):
            a = _aktarim(kaynak, hedef_yuzey(g)) if i != j else None
            if not a or abs(a["ort"]) < 0.05 or durum[j]["gecen"] is None:
                continue
            T = math.sqrt(g["T"][0] * g["T"][1])
            yeni = fay_olasiligi(g, yil, (durum[j]["yuk"] + a["ort"]), gunler)
            etki.append(dict(ad=g["ad"], bar=a["ort"], once=fay_olasiligi(g, yil, durum[j]["yuk"], gunler), sonra=yeni, yil=a["ort"] * T / GERILIM_DUSUMU))
        etki = sorted((q for q in etki if abs(q["sonra"] - q["once"]) >= en_az or abs(q["bar"]) >= 0.5), key=lambda q: -(q["sonra"] - q["once"]))
        if etki:
            sonuc.append(dict(ad=f["ad"], p=durum[i]["p"][hi], etki=etki[:5]))
    return sorted(sonuc, key=lambda q: -q["p"])


def fay_olasiligi(f, yil, yuk, gunler, n=40_000, tohum=11):
    """Tek parçanın, verilen ek yükle kırılma olasılığı; aynı rastgele sayılarla karşılaştırma yapılabilsin diye tohum sabittir."""
    rng = np.random.default_rng(tohum)
    alt, ust = np.log(f["T"])
    T = np.exp(rng.normal((alt + ust) / 2, (ust - alt) / (2 * 1.645), n))
    son, bel = max((k[:2] for k in f["kirilma"] if k[0] < yil), key=lambda k: k[0])
    gecen = np.maximum(yil - son + rng.uniform(-bel, bel, n) + yuk * T / GERILIM_DUSUMU, 1e-3)
    a2 = rng.uniform(*DUZENSIZLIK, n) ** 2
    dag = invgauss(a2, scale=T / a2)
    S = dag.sf(gecen)
    return float((S - dag.sf(gecen + gunler / 365.2425)).sum() / S.sum())


def duzey(p, d, t0):
    """Bu haftanın M6+ olasılığını, 1990'dan beri M6+ görülen haftaların oranıyla karşılaştırır."""
    hafta = np.unique((d.t[(d.m >= 6) & (d.t < t0)] // 7).astype(int))
    siklik = len(hafta) / (t0 / 7)
    oran = p / siklik
    return dict(ad=next(a for e, a in DUZEYLER if oran >= e), oran=oran, siklik=siklik)


# ---- Tahmin ----------------------------------------------------------------
BU = sys.modules[__name__]


def etas_hizi(etas, d, t0, gunler, n, rng):
    """Yalnız ETAS: hücre başına beklenen M4,5+ deprem."""
    with csep_testi.yalin(BU):
        s, x, y, m, ab, _ = benzet(etas, d, t0, gunler, n, rng)
        return hucre_hizi(MC, etas, np.bincount(hucre_no(x[~ab], y[~ab]), minlength=NX * NY).reshape(NY, NX), n, [], gunler)


def etas_tahmini(etas, d, t0, gunler, n, rng):
    """Yalnız ETAS sonucu, ana tahminle aynı düzende: fay, GNSS ve küçük deprem bilgisi katılmaz."""
    with csep_testi.yalin(BU):
        s, x, y, m, ab, _ = benzet(etas, d, t0, gunler, n, rng)
        s0, x0, y0, m0, ab0, _ = benzet(etas, d.iloc[:0], t0, gunler, n, rng)
    artci, artci0 = (np.bincount(hucre_no(u[~k], v[~k]), minlength=NX * NY).reshape(NY, NX) for u, v, k in ((x, y, ab), (x0, y0, ab0)))
    alan, yerler, bolge = {}, {}, {}
    for e in ESIKLER:
        hiz, hiz0 = (hucre_hizi(e, etas, a, n, [], gunler) for a in (artci, artci0))
        h = 1 - np.exp(-hiz) if e >= 6 else hucre_olasilik(s, x, y, m >= e - DM / 2, n)
        alan[str(e)] = metne(h)
        yerler[str(e)] = one_cikan(e, hiz, hiz0, (s, x, y, m), (s0, x0, y0, m0), n, lambda e: [])
        bolge[str(e)] = dict(olasilik=en_az_bir(s[m >= e - DM / 2], n), sakin=en_az_bir(s0[m0 >= e - DM / 2], n), sayi=float(hiz.sum()))
    iller = []
    for il in json.loads(ILLER.read_text(encoding="utf-8")) if ILLER.exists() else []:
        ix, iy = (il[2] - LON0) * KX, (il[1] - LAT0) * KY
        k, k0 = np.hypot(x - ix, y - iy) < IL_YARICAP, np.hypot(x0 - ix, y0 - iy) < IL_YARICAP
        iller.append([il[0]] + [round(en_az_bir(q[u & (b >= e - DM / 2)], n), 7) for e in (5.0, 6.0) for q, u, b in ((s, k, m), (s0, k0, m0))])
    return dict(alan=alan, yerler=yerler, bolge=bolge, iller=iller)


HARF = "".join(chr(k) for k in range(33, 127) if chr(k) not in '"\\<&')       # 90 harf


def metne(p):
    """Olasılıkları hücre başına iki harfe sıkıştırır (sayfa küçük kalsın): 10^-10 - 1 arası, en çok %0,15 yuvarlama."""
    k = np.clip(np.round((np.log10(np.maximum(p.ravel(), 1e-10)) + 10) * 800), 0, 8099).astype(int)
    return "".join(HARF[a] + HARF[b] for a, b in zip(k // 90, k % 90))


def tahmin(n=400_000, cekim=40, tohum=1, simdi=None, kaydet=True):
    d = katalog_oku()
    sonu = veri_sonu()
    simdi = pd.Timestamp(simdi) if simdi else pd.Timestamp.now(tz="UTC")
    t0 = gun(simdi)
    model = egit(d, t0, gerinim=arka_katmanlar(t0))
    MODEL.write_text(json.dumps(model.bilgi, indent=1, ensure_ascii=False))
    with csep_testi.yalin(BU):          # karşılaştırma modeli: yalnız ETAS, hiçbir ek bilgi yok
        etas = egit(d, t0, belirsizlik=False)
    rng_e = np.random.default_rng(tohum + 100)      # ana tahminin rastgele sayı dizisine dokunmasın
    rng = np.random.default_rng(tohum)
    sonuc = {"uretim": simdi.isoformat(), "veri_sonu": sonu.isoformat() if sonu is not None else None,
             "son_deprem": d[d.t < t0].zaman.max().isoformat(), "model": model.bilgi, "ufuklar": {}, "etas": {}}
    tetalar = rng.multivariate_normal(model.teta, model.kov, cekim * 5)
    bler = rng.normal(model.b, model.b_std, cekim * 5)
    uygun = [(v, bb) for v, bb in zip(tetalar, bler) if bb > 0.5 and dallanma(v, bb) + model.bilgi["kucuk_dallanma"] < 1][:cekim]
    parcalar = fay_oku()
    harita = json.loads(HARITA.read_text()) if HARITA.exists() else {}
    yeni = yeni_kiriklar(d, parcalar, t0, harita=harita)
    durum = fay_durumu(parcalar, t0, (*UFUKLAR, 365.2425, 30 * 365.2425), rng, yeni=yeni)
    # Son büyük deprem: hangi parça kırılmaya yaklaştı?
    buyukler = d[(d.t < t0) & (d.m >= 6.5)]
    if len(buyukler):
        e = buyukler.iloc[-1]
        yil = 1990 + e.t / 365.2425
        grup = [f for f in parcalar if any(abs(k[0] - yil) < 0.02 for k in f["kirilma"] or [])]
        if yeni:
            kirik, gecici = yeni[-1][1], True
        elif grup:      # listede kayıtlı deprem: o gün kırılan bütün parçalar
            kirik = dict(dokunan=[parcalar.index(f) for f in grup], parcalar=[parcalar.index(f) for f in grup], ad=" + ".join(f["ad"] for f in grup), yuzeyler=[])
            for f in grup:
                q = [k for k in f["kirilma"] if abs(k[0] - yil) < 0.02][0]
                y = hedef_yuzey(f)
                y["atim"] = q[2] if len(q) > 2 and q[2] else atim(f["M"], boy(y["xy"]), y["egim"])
                kirik["yuzeyler"].append(y)
            gecici = False
        else:
            kirik, gecici = kirik_bul(e.m, e.longitude, e.latitude, parcalar, harita), True
        if kirik:
            ayni = d[(d.t < t0) & (abs(d.t - e.t) < 1)]
            sonuc["son_buyuk"] = dict(zaman=e.zaman.isoformat(), buyukluk=float(ayni.m.max()), enlem=e.latitude,
                                      boylam=e.longitude, kirilan=kirik["ad"], gecici=gecici,
                                      etki=olay_etkisi(kirik, parcalar))
    sonuc["faylar"] = [{k: f[k] for k in ("ad", "M", "cizgi", "son", "T", "gecen", "kaynak", "p", "yuk", "saat", "tur")}
                       | {"alt": np.quantile(f["ornek"], 0.05, axis=1).tolist(),
                          "ust": np.quantile(f["ornek"], 0.95, axis=1).tolist()} for f in durum]
    n_ = n
    bir = birlesik_kur(durum, parcalar, UFUKLAR.index(365), 1990 + t0 / 365.2425) if parcalar else None
    fay5 = bir.faylar([f["p"][UFUKLAR.index(1826)] for f in durum]) if bir else []
    sonuc["birlikte"] = dict(q=bir.q if bir else None, liste=[dict(p=p, M=M, ad=[parcalar[i]["ad"] for i in a]) for p, M, _, a in
                             sorted(fay5, key=lambda z: -z[0]) if len(a) > 1 and p >= 1e-4],
                             m75=sum(p for p, M, *_ in fay5 if M >= 7.5), m75_ayri=sum(f["p"][UFUKLAR.index(1826)] for f in durum if f["M"] >= 7.5))
    for hi, gunler in enumerate(UFUKLAR):
        olay = olay_tahmini(model, d, t0, gunler)[0]          # büyük bir depremden sonra artçı çoktur; süre ve bellek taşmasın
        n = min(n_, KOPYA.get(gunler, n_), max(10_000, int(4e7 / olay)))
        fay = (bir.faylar([f["p"][hi] for f in durum]) if bir else []) + ek_kirilma(parcalar, gunler)
        s, x, y, m, ab, _ = benzet(model, d, t0, gunler, n, rng, faylar=fay)
        # Uzun dönem ortalaması: aynı modelde geçmiş artçılar olmadan, aynı uzunlukta pencere
        s0, x0, y0, m0, ab0, _ = benzet(model, d.iloc[:0], t0, gunler, n, rng, faylar=fay)
        artci, artci0 = (np.bincount(hucre_no(u[~k], v[~k]), minlength=NX * NY).reshape(NY, NX) for u, v, k in ((x, y, ab), (x0, y0, ab0)))
        orn = {e: [] for e in ESIKLER}
        for c_no, (v, bb) in enumerate(uygun):
            k = int(np.clip(4e6 / olay, 1000 if gunler < 3000 else max(80, int(4e6 / gunler)) if gunler > 8000 else 500, max(n // 10, 4000)))
            fo = (bir.faylar([f["ornek"][hi, c_no] for f in durum]) if bir else []) + ek_kirilma(parcalar, gunler)
            ss, _, _, mm, *_ = benzet(model, d, t0, gunler, k, rng, v, bb, fo)
            for e in ESIKLER:
                orn[e].append(en_az_bir(ss[mm >= e - DM / 2], k))
        if gunler == 1:
            beklenen_gun = len(m) / n
            g_ = d[d.t < t0]
            donacak = csep_testi.dondurulacak(dict(hepsi=hucre_hizi(MC, model, artci, n, fay, 1), etas=etas_hizi(etas, d, t0, 1, 200_000, rng_e),
                                                   ortalama=ArkaPlan(g_.x, g_.y, np.ones(len(g_))).hucre * len(g_) / t0), s, m, n)
        bolge, sayi_ = {}, {e: float(hucre_hizi(e, model, artci, n, fay, gunler).sum()) for e in ESIKLER}
        for e in ESIKLER:
            alt, ust = np.quantile(orn[e], [0.05, 0.95])
            bolge[str(e)] = {"olasilik": en_az_bir(s[m >= e - DM / 2], n), "alt": float(alt), "ust": float(ust),
                             "sakin": en_az_bir(s0[m0 >= e - DM / 2], n), "sayi": sayi_[e]}
        alan, yerler = {}, {}

        def yakin_fay(e, hi=hi, gunler=gunler):
            for f in durum:
                yield f["p"][hi] * norm.cdf((f["M"] - e) / 0.1), f["ad"], np.c_[cizgi_noktalari(f["cizgi"], np.linspace(0, 1, 60))]
            for f, (p, *_) in zip(ek_faylar(parcalar), ek_kirilma(parcalar, gunler)):
                yield p * norm.cdf((f["M"] - e) / 0.1), f"tarihi bilinmiyor, yılda {f['kayma']:.1f} mm kayıyor".replace(".", ","), np.c_[cizgi_noktalari(f["cizgi"], np.linspace(0, 1, 60))]

        for e in ESIKLER:
            hiz, hiz0 = hucre_hizi(e, model, artci, n, fay, gunler), hucre_hizi(e, model, artci0, n, fay, gunler)
            h = 1 - np.exp(-hiz) if e >= 6 else hucre_olasilik(s, x, y, m >= e - DM / 2, n)
            alan[str(e)] = [float(f"{q:.2e}") for q in h.ravel()]
            yerler[str(e)] = one_cikan(e, hiz, hiz0, (s, x, y, m), (s0, x0, y0, m0), n, yakin_fay)
        secim, secim0 = m >= 4.95, m0 >= 4.95      # il ve yer hesapları yalnızca M5+ ister
        s, x, y, m, s0, x0, y0, m0 = s[secim], x[secim], y[secim], m[secim], s0[secim0], x0[secim0], y0[secim0], m0[secim0]
        iller = []
        for il in (json.loads(ILLER.read_text(encoding="utf-8")) if ILLER.exists() else []):
            ix, iy = (il[2] - LON0) * KX, (il[1] - LAT0) * KY
            yakin, yakin0 = np.hypot(x - ix, y - iy) < IL_YARICAP, np.hypot(x0 - ix, y0 - iy) < IL_YARICAP
            iller.append([il[0]] + [round(en_az_bir(q[k & (b >= e - DM / 2)], n), 7) for e in (5.0, 6.0)
                                    for q, k, b in ((s, yakin, m), (s0, yakin0, m0))])
        if gunler == karne.SURE:
            kare5, kare6 = (karne.kare_olasilik(s, x, y, m >= e - DM / 2, n, BU) for e in (5, 6))
        sonuc["ufuklar"][str(gunler)] = {
            "iller": iller,
            "yerler": yerler,
            "alan": alan,
            "bolge": bolge,}
        sonuc["etas"][str(gunler)] = etas_tahmini(etas, d, t0, gunler, min(n, 200_000), rng_e)
    try:
        sonuc["magma"] = magma.bugun(t0)
        k_ = np.ones(NX * NY)
        k_[[i for i, _ in sonuc["magma"]["hucre"]]] = [v for _, v in sonuc["magma"]["hucre"]]
        h_ = -np.log1p(-np.minimum(np.array(sonuc["ufuklar"]["1"]["alan"]["4.5"]), 0.999))
        magma_oran = float((h_ * k_).sum() / h_.sum())
    except Exception as h:
        print(f"Magma göstergesi hesaplanamadı: {h}")
        sonuc["magma"], magma_oran = None, None
    sonuc["sira"] = sira_etkisi(parcalar, durum, t0)
    try:
        sonuc["zamanlama"] = zamanlama.bugun(model, d, t0, BU)
    except Exception as h:
        print(f"Zamanlama göstergesi hesaplanamadı: {h}")
        sonuc["zamanlama"] = None
    try:
        my = manyetik_etki(model, d, t0)
    except Exception as h:      # manyetik veri yoksa yalnızca katkısız sonuç verilir
        print(f"Manyetik katman hesaplanamadı: {h}")
        my = None
    sonuc["manyetik"] = my
    try:
        sonuc["gelgit"] = gelgit.bugun(t0, UFUKLAR)
    except Exception as h:
        print(f"Gelgit hesaplanamadı: {h}")
        sonuc["gelgit"] = None
    for f in sonuc["faylar"]:      # kabaca biriken gerilim: geçen süre x yıllık birikim + komşu yükü
        f["yillik_bar"] = GERILIM_DUSUMU / math.sqrt(f["T"][0] * f["T"][1])
        f["birikim"] = None if f["gecen"] is None else max(f["gecen"] * f["yillik_bar"] + f["yuk"], 0.0)
    if kaydet:
        csep_testi.etken_ekle(donacak, sonuc["magma"] and sonuc["magma"]["hucre"], my and my["carpan"], sonuc["gelgit"] and sonuc["gelgit"]["carpan"]["1"])
        karne.dondur(simdi, {e: v["olasilik"] for e, v in sonuc["ufuklar"]["7"]["bolge"].items()}, kare5, kare6, karne.uzun_donem(d, t0, BU), beklenen_gun, my["carpan"] if my else None, magma_oran, donacak)
    sonuc["karne"] = karne.esle(d[d.t < t0], t0, BU)
    sonuc["yeni_buyukler"] = [[e.id, e.zaman.isoformat(), float(e.m), e.latitude, e.longitude]
                              for e in d[(d.t < t0) & (d.t > t0 - 30) & (d.m >= 5.5)].itertuples()]
    sonuc["duzey"] = duzey(sonuc["ufuklar"]["7"]["bolge"]["6.0"]["olasilik"], d, t0)
    TAHMIN.write_text(json.dumps(sonuc, ensure_ascii=False), encoding="utf-8")
    ilk_kayit = not KAYIT.exists()
    with open(KAYIT if kaydet else os.devnull, "a", newline="", encoding="utf-8") as f:   # ileride karşılaştırmak için değişmez kayıt
        yz = csv.writer(f)
        if ilk_kayit:
            yz.writerow(["uretim_utc", "veri_sonu_utc", "gun", "esik", "olasilik", "alt", "ust"])
        for g, u in sonuc["ufuklar"].items():
            for e, v in u["bolge"].items():
                yz.writerow([sonuc["uretim"], sonuc["veri_sonu"], g, e, v["olasilik"], v["alt"], v["ust"]])
    panel_yaz(sonuc, d[d.t < t0])
    for g, u in sonuc["ufuklar"].items():
        print(f"{g:>2} gün: " + "  ".join(
            f"M{e}+ %{100*v['olasilik']:.2f} (%{100*v['alt']:.2f}-{100*v['ust']:.2f})" for e, v in u["bolge"].items()))
    return sonuc


def istatistik(d):
    yil = d.zaman.dt.year
    return dict(yillar=[[int(y), int((yil == y).sum()), int(((yil == y) & (d.m >= 5)).sum()),
                         float(d.m[yil == y].max()) if (yil == y).any() else None] for y in range(1990, yil.max() + 1)],
                buyuk=[[e.zaman.isoformat(), float(e.m), round(e.latitude, 2), round(e.longitude, 2)]
                       for e in d.nlargest(12, "m").itertuples()])


def csep_ozeti():
    return json.loads(csep_testi.SONUC.read_text(encoding="utf-8")) if csep_testi.SONUC.exists() else None


def panel_yaz(sonuc, d):
    son = d.tail(400)
    veri = {**sonuc, "boylam": BOYLAM, "enlem": ENLEM, "hucre_boyu": HUCRE, "nx": NX,
            "harita": json.loads(HARITA.read_text()) if HARITA.exists() else {},
            "sinama": json.loads((KLASOR / "sinama.json").read_text(encoding="utf-8")) if (KLASOR / "sinama.json").exists() else None,
            "istatistik": istatistik(d), "son": json.loads(SON.read_text(encoding="utf-8")) if SON.exists() else None,
            "gerinim": None if (g := gerinim_haritasi()) is None else np.round(g, 1).tolist(),
            "karne_gecmis": json.loads((KLASOR / "karne_gecmis.json").read_text(encoding="utf-8")) if (KLASOR / "karne_gecmis.json").exists() else None,
            "veri_testi": json.loads((KLASOR / "veri_testi.json").read_text(encoding="utf-8")) if (KLASOR / "veri_testi.json").exists() else None,
            "kaynak": json.loads(KAYNAK.read_text(encoding="utf-8")) if KAYNAK.exists() else {},
            "dunya_son": json.loads(DUNYA_SON.read_text(encoding="utf-8")) if DUNYA_SON.exists() else None,
            "ulke": {k: [o["n6"], o.get("son6", [])[:6] or None, o["enb"][:6], o["son5"][:6]] for k, o in json.loads(dunya_kose.TABLO.read_text(encoding="utf-8"))["ulke"].items()}
            if dunya_kose.TABLO.exists() else {},
            "volkan_son": json.loads(dunya_kose.VOLKAN.read_text(encoding="utf-8")) if dunya_kose.VOLKAN.exists() else None,
            "fay_kaynak": json.loads(fay_kaynak.DURUM.read_text(encoding="utf-8")) if fay_kaynak.DURUM.exists() else None,
            "tr_hucre": dunya_kose.turkiye_hucreleri(BU),
            "manyetik_son": pd.read_csv(faktorler.MANYETIK).tarih.iloc[-1],
            "tarihi": json.loads((KLASOR / "tarihi_sinama.json").read_text(encoding="utf-8")) if (KLASOR / "tarihi_sinama.json").exists() else None,
            "csep": csep_ozeti(),
            "uzun": json.loads((KLASOR / "uzun_sinama.json").read_text(encoding="utf-8")) if (KLASOR / "uzun_sinama.json").exists() else None,
            "dunya": json.loads((KLASOR / "dunya_ogrenimi.json").read_text(encoding="utf-8")) if (KLASOR / "dunya_ogrenimi.json").exists() else None,
            "il_yeri": json.loads(ILLER.read_text(encoding="utf-8")) if ILLER.exists() else [],
            "depremler": [[z.isoformat(), round(a, 3), round(b, 3), m] for z, a, b, m in
                          zip(son.zaman, son.longitude, son.latitude, son.m)]}
    metin = json.dumps(veri, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    kure = (KLASOR / "kose" / "dunya3b.js").read_bytes()      # sürüm numarası: tarayıcı eski küreyi bellekten göstermesin
    PANEL.write_text(SABLON.read_text(encoding="utf-8").replace("KURE_SURUM", hashlib.sha256(kure).hexdigest()[:10]).replace("/*VERI*/null", metin), encoding="utf-8")
    # Web sitesi için tek başına çalışan karne sayfası ve ham verisi
    SITE.mkdir(exist_ok=True)
    (SITE / "dunya3b.js").write_bytes(kure)
    gecmis = KLASOR / "karne_gecmis.json"
    dis = dict(boylam=BOYLAM, enlem=ENLEM, sinir=veri["harita"].get("sinir", []), iller=veri["harita"].get("iller", [])) if veri["harita"] else None
    k = json.dumps(dict(uretim=sonuc["uretim"], canli=sonuc["karne"], gecmis=json.loads(gecmis.read_text(encoding="utf-8"))
                        if gecmis.exists() else None, esik=karne.UYARI, csep=csep_ozeti(), harita=dis), ensure_ascii=False, separators=(",", ":"))
    (SITE / "karne.json").write_text(k, encoding="utf-8")
    (SITE / "durum.json").write_text(json.dumps(dict(uretim=sonuc["uretim"])), encoding="utf-8")
    # Formüller sayfası: bugünkü parametre değerleriyle
    b_, my_, mg_, si_ = sonuc["model"], sonuc["manyetik"] or {}, sonuc["magma"] or {}, veri["sinama"] or {}
    f_ = dict({q: b_.get(q) for q in ("b", "b_std", "mu_yil", "K", "alfa", "c_gun", "p", "D_km2", "q", "kucuk_kat", "kucuk_orani")}, uretim=sonuc["uretim"],
              pay_kucuk=100 * b_["paylar"].get("kucuk", 0), pay_gnss=100 * b_["paylar"].get("gnss", 0), q_bir=sonuc["birlikte"]["q"],
              mn_beta=my_.get("beta"), mn_se=my_.get("se"), mn_kat=my_.get("carpan"), mg_beta=mg_.get("beta"), mg_se=mg_.get("se"),
              gl_beta=(sonuc.get("gelgit") or {}).get("beta"), gl_se=(sonuc.get("gelgit") or {}).get("se"), gl_kat=((sonuc.get("gelgit") or {}).get("carpan") or {}).get("7"),
              kazanc=si_.get("kazanc_guncel"), brier=si_.get("brier"), brier0=si_.get("brier_sabit_oran"))
    (SITE / "yontem.html").write_text((KLASOR / "yontem_sablon.html").read_text(encoding="utf-8").replace(
        "/*VERI*/null", json.dumps(f_, default=float)), encoding="utf-8")
    # Geçmiş tahminler sayfası: geriye dönük haftalar + canlı günler + gerçekleşen depremler
    if ARSIV.exists():
        canli_, eski_kayit = [], {}
        if KAYIT.exists():           # ilk günlerin dondurulan dosyasında bölge olasılığı yoktu; aynı hesabın kaydından alınır
            for r in pd.read_csv(KAYIT).query("gun == 7").itertuples():
                eski_kayit.setdefault(r.uretim_utc, {})[str(float(r.esik))] = r.olasilik
        for yol in sorted(karne.GUNLUK.glob("*.json")):
            q = json.loads(yol.read_text(encoding="utf-8"))
            b_ = q.get("bolge_7gun") or eski_kayit.get(q["uretim"], {})
            canli_.append(dict(t=round(gun(q["uretim"]), 3), p5=b_.get("5.0"), p6=b_.get("6.0"), kare5=[round(v * 1e4) for v in q["kare_M5"]],
                               kare6=[round(v * 1e5) for v in q["kare_M6"]]))
        h_ = d[d.t >= gun("2003-01-01")]
        a_ = dict(json.loads(ARSIV.read_text(encoding="utf-8")), canli=canli_, harita=dis, uretim=sonuc["uretim"],
                  kare=[karne.KX_ * HUCRE, karne.KY_ * HUCRE], uyari=karne.UYARI,
                  depremler=[[round(e.t, 3), round(e.longitude, 2), round(e.latitude, 2), float(e.m)] for e in h_.itertuples()])
        (SITE / "gecmis.html").write_text(ARSIV_SABLON.read_text(encoding="utf-8").replace(
            "/*VERI*/null", json.dumps(a_, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")), encoding="utf-8")
    (SITE / "tahmin-karnesi.html").write_text(
        KARNE_SABLON.read_text(encoding="utf-8").replace("/*VERI*/null", k.replace("</", "<\\/")), encoding="utf-8")


# ---- Geçmiş testi ----------------------------------------------------------
def poisson_ll(oran, say):
    """Hücre hücre Poisson log-olabilirliği (gözlenen sayıya bağlı sabit terim atılır)."""
    return float((say * np.log(oran) - oran).sum())


def sina(ilk="2020-01-01", son=None, pencere=7, n=200_000, tohum=7, fayli=True, gnssli=True,
         gerilimli=True, yaz=True, gnss_son=2023.1, birlikte=True, katman=None, harita_sakla=None):
    """
    Gerçekçi geçmiş testi: her yılın başında yalnızca o ana kadarki veriyle yeniden eğitir,
    her hafta yalnızca geçmiş depremleri kullanarak gelecek haftayı tahmin eder.
    """
    d = katalog_oku()
    son = gun(son) if son else gun(veri_sonu() or d.zaman.max())
    rng = np.random.default_rng(tohum)
    t0, sat, yil, modeller = gun(ilk), [], None, {}
    parcalar = fay_oku() if fayli else []
    # sızıntı olmasın: yalnızca verisi 2023 depremlerinden önce biten GNSS istasyonları
    model = None

    def fay_listesi(t):
        fd = fay_durumu(parcalar, t, (pencere,), rng, 4000, gerilimli=gerilimli)
        if birlikte and parcalar:
            return birlesik_kur(fd, parcalar, 0, 1990 + t / 365.2425).faylar([f["p"][0] for f in fd]) + ek_kirilma(parcalar, pencere)
        return [(f["p"][0], f["M"], f["cizgi"]) for f in fd]

    once = d[d.t < t0]
    sabit_hiz = len(once) / t0
    sabit = ArkaPlan(once.x, once.y, np.ones(len(once))).hucre * sabit_hiz * pencere
    while t0 + pencere <= son:
        tarih = EPOK + timedelta(days=t0)
        if tarih.year != yil:
            yil = tarih.year
            model = egit(d, t0, belirsizlik=False, gerinim=arka_katmanlar(t0, gnss_son, katman) if gnssli else None, tur=4 if model is None else 2,
                         ilk_teta=None if model is None else model.teta)
            modeller[yil] = model
            g = d[d.t < t0]
            guncel = ArkaPlan(g.x, g.y, np.ones(len(g))).hucre * len(g) / t0 * pencere
        fay = fay_listesi(t0)
        s, x, y, m, ab, _ = benzet(model, d, t0, pencere, n, rng, faylar=fay)
        arka = math.exp(model.teta[0]) * pencere * model.ap.hucre + fay_hucre(fay)
        oran = arka + np.bincount(hucre_no(x[~ab], y[~ab]), minlength=NX * NY).reshape(NY, NX) / n
        h = d[(d.t >= t0) & (d.t < t0 + pencere)]
        say = np.bincount(hucre_no(h.x, h.y), minlength=NX * NY).reshape(NY, NX)
        if harita_sakla is not None:
            harita_sakla.append((t0, oran.astype(np.float32), say.astype(np.int16)))
        sat.append(dict(hafta=tarih.date().isoformat(), gozlenen=len(h), beklenen=oran.sum(),
                        beklenen_guncel=guncel.sum(), beklenen_sabit=sabit.sum(),
                        ll_etas=poisson_ll(oran, say), ll_guncel=poisson_ll(guncel, say),
                        ll_sabit=poisson_ll(sabit, say), p5=en_az_bir(s[m >= 5 - DM / 2], n), p65=en_az_bir(s[m >= 6.45], n),
                        var65=int((h.m >= 6.5).any()),
                        var5=int((h.m >= 5).any()), enbuyuk=h.m.max() if len(h) else np.nan))
        t0 += pencere
    w = pd.DataFrame(sat)
    # M6+ depremler: aynı günün 00:00'ında model ne diyordu?
    buyuk = []
    for _, e in d[(d.t >= gun(ilk)) & (d.t < son) & (d.m >= 6.5)].iterrows():
        t0 = math.floor(e.t)
        model = modeller[(EPOK + timedelta(days=t0)).year]
        fay = fay_listesi(t0)
        s, x, y, m, *_ = benzet(model, d, t0, pencere, n, rng, faylar=fay)
        s0, x0, y0, m0, *_ = benzet(model, d.iloc[:0], t0, pencere, n, rng, faylar=fay)
        r = np.hypot(x - e.x, y - e.y) < 50
        r0 = np.hypot(x0 - e.x, y0 - e.y) < 50
        buyuk.append(dict(zaman=e.time, buyukluk=e.m, enlem=e.latitude, boylam=e.longitude,
                          p_bolge=en_az_bir(s[m >= 5.95], n), p_bolge_sakin=en_az_bir(s0[m0 >= 5.95], n),
                          p_50km_M5=en_az_bir(s[r & (m >= 4.95)], n),
                          p_50km_M5_sakin=en_az_bir(s0[r0 & (m0 >= 4.95)], n)))
    if yaz:
        w.to_csv(KLASOR / "sinama_haftalik.csv", index=False)
        pd.DataFrame(buyuk).to_csv(KLASOR / "sinama_buyuk_depremler.csv", index=False)

    def kazanc(z, ref, nb=5000):
        """Deprem başına bilgi kazancı ve 4 haftalık blok bootstrap %95 aralığı."""
        fark, say = (z.ll_etas - z[ref]).to_numpy(), z.gozlenen.to_numpy()
        blok = np.arange(len(z)) // 4
        F, N = np.bincount(blok, fark), np.bincount(blok, say)
        i = np.random.default_rng(3).integers(0, len(F), (nb, len(F)))
        pay, payda = F[i].sum(1), N[i].sum(1)
        alt, ust = np.quantile((pay / np.maximum(payda, 1)), [0.025, 0.975])
        return [float(fark.sum() / say.sum()), float(alt), float(ust)]

    def auc(p, v):
        a, b = p[v == 1], p[v == 0]
        return float((a[:, None] > b).mean() + 0.5 * (a[:, None] == b).mean())

    disi = w[(w.hafta < "2023-01-30") | (w.hafta >= "2024-02-01")]
    evet = []   # olasılık şu eşiği geçince "deprem olacak" denseydi ne olurdu?
    for esik in (0.05, 0.10, 0.20, 0.50):
        u = w.p5 >= esik
        evet.append(dict(esik=esik, uyari=int(u.sum()), tutan=int((u & (w.var5 == 1)).sum()),
                         kacan=int((~u & (w.var5 == 1)).sum())))
    log65 = float(np.where(w.var65 == 1, np.log(w.p65), np.log1p(-w.p65)).sum())
    ozet = dict(evet_hayir=evet, log65=log65, hafta65=int(w.var65.sum()), ort_p65=float(w.p65.mean()), ilk=w.hafta.iloc[0], son=(EPOK + timedelta(days=son)).date().isoformat(), hafta=len(w),
                gozlenen=int(w.gozlenen.sum()), beklenen=float(w.beklenen.sum()),
                kazanc_guncel=kazanc(w, "ll_guncel"), kazanc_sabit=kazanc(w, "ll_sabit"),
                dis_gozlenen=int(disi.gozlenen.sum()), dis_beklenen=float(disi.beklenen.sum()),
                dis_kazanc_guncel=kazanc(disi, "ll_guncel"), dis_kazanc_sabit=kazanc(disi, "ll_sabit"),
                auc_M5=auc(w.p5.to_numpy(), w.var5.to_numpy()), m5_hafta=int(w.var5.sum()),
                brier=float(((w.p5 - w.var5) ** 2).mean()),
                brier_sabit_oran=float(((w.var5.mean() - w.var5) ** 2).mean()),
                buyuk=buyuk, yillik_model={k: v.bilgi for k, v in modeller.items()})
    if yaz:
        (KLASOR / "sinama.json").write_text(json.dumps(ozet, ensure_ascii=False, indent=1), encoding="utf-8")
    return w, ozet


def uzun_sina(ilk=2003):
    """6 ay, 1, 5 ve 10 yıllık tahminlerin geriye dönük sınaması: her yıl başında yalnızca geçmiş veriyle."""
    d, parcalar, rng = katalog_oku(), fay_oku(), np.random.default_rng(5)
    son, model, sat = gun(veri_sonu()), None, []
    for yil in range(ilk, int(1990 + son / 365.2425) + 1):
        t0 = gun(f"{yil}-01-01")
        model = egit(d, t0, belirsizlik=False, gerinim=arka_katmanlar(t0), tur=4 if model is None else 2, ilk_teta=None if model is None else model.teta)
        for sure, n in ((183, 12_000), (365, 8_000), (1826, 2_500), (3652, 1_500)):
            if t0 + sure > son + 1:
                continue
            fd = fay_durumu(parcalar, t0, (sure,), rng, 4000)
            fay = birlesik_kur(fd, parcalar, 0, yil).faylar([f["p"][0] for f in fd]) + ek_kirilma(parcalar, sure)
            s, _, _, m, *_ = benzet(model, d, t0, sure, n, rng, faylar=fay)
            g = d.m[(d.t >= t0) & (d.t < t0 + sure)]
            sat.append(dict(yil=yil, sure=sure) | {f"p{e}": en_az_bir(s[m >= e - DM / 2], n) for e in (5, 6, 7)}
                       | {f"g{e}": int((g >= e).sum()) for e in (5, 6, 7)})
    h = pd.DataFrame(sat)
    h.to_csv(KLASOR / "uzun_sinama.csv", index=False)
    ozet = {str(k): dict(n=len(q), ilk=int(q.yil.min()), son=int(q.yil.max()))
            | {f"p{e}": float(q[f"p{e}"].mean()) for e in (5, 6, 7)} | {f"g{e}": float((q[f"g{e}"] > 0).mean()) for e in (5, 6, 7)}
            for k, q in h.groupby("sure")}
    (KLASOR / "uzun_sinama.json").write_text(json.dumps(ozet), encoding="utf-8")
    return ozet


def senaryo(enlem, boylam, M):
    parcalar = fay_oku()
    k = kirik_bul(M, boylam, enlem, parcalar, json.loads(HARITA.read_text()) if HARITA.exists() else {})
    if k is None:
        print("Yakında bilinen bir fay yok; hesap yapılamadı.")
        return None
    print(f"Varsayılan kırık: {k['ad']} (M{M})")
    etki = olay_etkisi(k, parcalar)
    for e in etki:
        print(f"  {e['ad']:<38}{e['ort']:+6.2f} bar   {'yaklaştı' if e['ort'] > 0 else 'uzaklaştı'} (~{abs(e['yil']):.0f} yıl)")
    if not etki:
        print("  Listedeki hiçbir parçada 0,05 bar üzerinde değişim yok.")
    return etki


def bildir(adres, baslik, metin):
    """ntfy.sh benzeri bir adrese düz metin gönderir."""
    try:
        q = urllib.request.Request(adres, data=f"{baslik}\n{metin}".encode("utf-8"), headers={"User-Agent": "turkiye-deprem"})
        urllib.request.urlopen(q, timeout=20).close()
    except OSError as h:
        print(f"Bildirim gönderilemedi: {h}")


def bildirim_metni(onceki, sonuc):
    """Yeni M5,5+ deprem ya da düzey değişimi varsa metin, yoksa None."""
    def goruldu(z):     # aynı deprem önce AFAD, sonra USGS kimliğiyle gelir; zamana göre eşleştir
        return any(abs(pd.Timestamp(z[1]) - pd.Timestamp(g)) < pd.Timedelta(seconds=120) for g in onceki["gorulen"])

    yeni = [z for z in sonuc["yeni_buyukler"] if onceki is not None and not goruldu(z)]
    parca = []
    for _, zaman, m, en, bo in yeni:
        parca.append(f"M{m} deprem oldu ({zaman[:16]} UTC, {en:.2f}K {bo:.2f}D).")
    if onceki is not None and onceki["duzey"] != sonuc["duzey"]["ad"]:
        parca.append(f"Hareketlilik düzeyi: {onceki['duzey']} -> {sonuc['duzey']['ad']}.")
    if not parca:
        return None
    b = sonuc["ufuklar"]["7"]["bolge"]
    parca.append(f"7 gün içinde Türkiye ve çevresinde M6+ olasılığı %{100 * b['6.0']['olasilik']:.1f}.")
    if yeni and max(z[2] for z in yeni) >= 6.5 and sonuc.get("son_buyuk"):
        y = [e["ad"] for e in sonuc["son_buyuk"]["etki"] if e["ort"] > 0][:3]
        if y:
            parca.append("Kırılmaya yaklaşan parçalar: " + ", ".join(y) + ".")
    parca.append("Bu bir uyarı değildir; AFAD'ı izleyin.")
    return " ".join(parca)


def bildirim_durumu(sonuc):
    return dict(duzey=sonuc["duzey"]["ad"], gorulen=[z[1] for z in sonuc["yeni_buyukler"]])


def bir_kez_bildir(sonuc, adres):
    """Zamanlanmış çalışmalar için: önceki durumu dosyadan okur, değişiklik varsa bildirir, yeni durumu yazar."""
    onceki = json.loads(BILDIRIM.read_text(encoding="utf-8")) if BILDIRIM.exists() else None
    metin = bildirim_metni(onceki, sonuc)
    if metin:
        print(metin)
        if adres:
            bildir(adres, "Türkiye deprem olasılık izleme", metin)
    if onceki is None or metin:
        BILDIRIM.write_text(json.dumps(bildirim_durumu(sonuc), ensure_ascii=False), encoding="utf-8")


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("komut", choices=["guncelle", "tahmin", "sina", "csep", "faktor", "surekli", "senaryo"])
    a.add_argument("--dakika", type=float, default=15, help="surekli kipinde bekleme süresi (en az 5)")
    a.add_argument("--bildirim", help="bildirim adresi, ör. https://ntfy.sh/kendi-gizli-konunuz")
    a.add_argument("--deneme", action="store_true", help="tahmin: dondurulan kayıtlara ve bildirime dokunmadan hesapla")
    a.add_argument("--enlem", type=float)
    a.add_argument("--boylam", type=float)
    a.add_argument("--buyukluk", type=float)
    k = a.parse_args()
    if k.komut == "senaryo":
        if None in (k.enlem, k.boylam, k.buyukluk):
            a.error("senaryo için --enlem, --boylam ve --buyukluk gerekir")
        senaryo(k.enlem, k.boylam, k.buyukluk)
        return
    if k.komut == "guncelle" or not KATALOG.exists():
        guncelle()
    if k.komut == "tahmin" and k.deneme:
        tahmin(kaydet=False)
    elif k.komut == "tahmin":
        bir_kez_bildir(tahmin(), k.bildirim)
    elif k.komut == "csep":
        csep_testi.SONUC.write_text(json.dumps(o := csep_testi.sina(BU), ensure_ascii=False), encoding="utf-8")
        print(json.dumps({x: v for x, v in o.items() if x not in ("haftalar", "buyukluk")}, indent=1, ensure_ascii=False))
    elif k.komut == "faktor":
        for e in faktorler.sina():
            print(e)
    elif k.komut == "sina":
        _, o = sina()
        print(uzun_sina())
        print(magma.ogren())
        ozet_, arsiv, *_ = karne.gecmis(BU)
        (KLASOR / "karne_gecmis.json").write_text(json.dumps(ozet_, ensure_ascii=False), encoding="utf-8")
        ARSIV.write_text(json.dumps(arsiv, separators=(",", ":")), encoding="utf-8")
        print(json.dumps({x: o[x] for x in o if x not in ("yillik_model", "buyuk")}, indent=1, ensure_ascii=False))
    elif k.komut == "surekli":
        onceki = None
        while True:
            try:
                guncelle()
            except Exception as h:   # ağ kesilse de eldeki veriyle devam; panel verinin yaşını gösterir
                print(f"Veri alınamadı, eldeki katalogla sürüyor: {h}")
            try:
                sonuc = tahmin()
                metin = bildirim_metni(onceki, sonuc)
                if metin:
                    print(metin)
                    if k.bildirim:
                        bildir(k.bildirim, "Türkiye deprem olasılık izleme", metin)
                onceki = bildirim_durumu(sonuc)
            except Exception as h:
                print(f"Tahmin üretilemedi: {h}")
            time.sleep(max(k.dakika, 5) * 60)


if __name__ == "__main__":
    main()
