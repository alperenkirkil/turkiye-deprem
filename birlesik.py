"""
Birden çok fay parçasının tek depremde birlikte kırılması.

- Uç uca gelen (aralık < 15 km) ve aynı tür kayan parçalar komşudur.
- Bir parçada başlayan kırık komşuya q x (komşunun doluluğu) olasılığıyla geçer. Doluluk: son kırılmadan beri biriken
  gerilimin 30 bara oranı, en çok 1. q, listedeki geçmiş depremlerden ve bir ön bilgiden kestirilir.
- Başlama olasılıkları, her parçanın toplam kırılma olasılığı yenilenme modelindekiyle aynı kalacak biçimde çözülür;
  yani birlikte kırılma eklemek bir parçaya fazladan deprem yüklemez, depremleri birleştirir.
"""
import math
from itertools import product

import numpy as np
from scipy.optimize import nnls

ARALIK = 15.0              # km
ONSEL_Q = (2.0, 2.0)       # Beta: kırıkların yaklaşık yarısı basamaklarda durur (Wesnousky 2006)


def komsuluk(parcalar, td):
    K = [td.km(f["cizgi"]) for f in parcalar]
    kom = {i: [] for i in range(len(parcalar))}
    for i in range(len(K)):
        for j in range(i):
            if parcalar[i]["tur"] != parcalar[j]["tur"]:
                continue
            if min(np.hypot(*(K[i][a] - K[j][b])) for a in (0, -1) for b in (0, -1)) < ARALIK:
                kom[i].append(j)
                kom[j].append(i)
    return kom


def gecis_orani(parcalar, kom, yil):
    """Listedeki kırılmalarda, komşu parçaya geçen ve geçmeyen sınırların sayısından q'nun ortalaması."""
    gecen = duran = 0.0
    for i, f in enumerate(parcalar):
        for k in f["kirilma"] or []:
            if k[0] >= yil or k[0] < 1700:
                continue
            for j in kom[i]:
                h = parcalar[j]["kirilma"] or []
                birlikte = any(abs(q[0] - k[0]) < 1e-3 for q in h)
                if birlikte:
                    gecen += 0.5                     # iki uçtan da sayıldığı için yarım
                else:
                    once = [q[0] for q in h if q[0] < k[0] - 1e-3]
                    T = math.sqrt(parcalar[j]["T"][0] * parcalar[j]["T"][1])
                    duran += min(1.0, (k[0] - max(once)) / T) if once else 0.5   # hazır olmayan komşu az sayılır
    a, b = ONSEL_Q
    return (a + gecen) / (a + b + gecen + duran), gecen, duran


def buyukluk(boylar, Mler):
    """Birleşik kırığın büyüklüğü: moment toplamı ile boy bağıntısının (Wells-Coppersmith) ortalaması."""
    if len(Mler) == 1:
        return Mler[0]
    toplam = math.log10(sum(10 ** (1.5 * m) for m in Mler)) / 1.5
    return min((toplam + 5.16 + 1.12 * math.log10(sum(boylar))) / 2, 8.0)


def kumeler(kom, gecis):
    """Her başlangıç parçası için {kırılan küme: olasılık}."""
    sonuc = []
    for i in kom:
        bilesen, sira = {i}, [i]
        while sira:
            for j in kom[sira.pop()]:
                if j not in bilesen and len(bilesen) < 12:
                    bilesen.add(j)
                    sira.append(j)
        D = {}

        def yay(kume, sinir, p):
            if p < 1e-5:
                return
            if not sinir:
                a = tuple(sorted(kume))
                D[a] = D.get(a, 0) + p
                return
            j, kalan = sinir[0], sinir[1:]
            g = gecis[j]
            yay(kume | {j}, kalan + [k for k in kom[j] if k not in kume and k not in kalan and k != j and k not in red], p * g)
            red.add(j)
            yay(kume, kalan, p * (1 - g))
            red.discard(j)

        red = set()
        yay({i}, list(kom[i]), 1.0)
        t = sum(D.values())
        sonuc.append({a: p / t for a, p in D.items()})
    return sonuc


class Birlesik:
    def __init__(self, parcalar, p, doluluk, yil, td, q=None):
        """p: parça başına kırılma olasılığı (geçiş oranları buna göre sınırlanır)."""
        self.parcalar = parcalar
        self.kom = komsuluk(parcalar, td)
        self.q = gecis_orani(parcalar, self.kom, yil)[0] if q is None else q
        self.boy = [td.boy(td.km(f["cizgi"])) for f in parcalar]
        p, n = np.maximum(np.asarray(p, float), 1e-12), len(parcalar)
        g = self.q * np.clip(doluluk, 0, 1)
        for _ in range(40):                          # yeni kırılmış parçaya, kendi olasılığından çok kırık geçmesin
            self.kume = kumeler(self.kom, g)
            self.A = np.zeros((n, n))                # A[i, j]: j'de başlayan kırığın i'yi de kırma olasılığı
            for j, D in enumerate(self.kume):
                for a, r in D.items():
                    self.A[list(a), j] += r
            katilim = self.A @ nnls(self.A, p)[0]
            if (katilim <= 1.02 * p).all():
                break
            g = g * np.minimum(1, p / np.maximum(katilim, 1e-300)) ** 0.7

    def faylar(self, p):
        """Parça başına kırılma olasılıkları -> [(olasılık, büyüklük, çizgiler, küme)]."""
        basla, _ = nnls(self.A, np.asarray(p, float))
        top = {}
        for j, D in enumerate(self.kume):
            for a, r in D.items():
                top[a] = top.get(a, 0) + basla[j] * r
        return [(min(r, 1.0), buyukluk([self.boy[i] for i in a], [self.parcalar[i]["M"] for i in a]),
                 [self.parcalar[i]["cizgi"] for i in a], a) for a, r in top.items() if r > 1e-9]
