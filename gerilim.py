"""
Coulomb gerilim aktarımı: bir fay kırılınca komşu faylar kırılmaya yaklaşıyor mu, uzaklaşıyor mu?

Yöntem: kırılan yüzey küçük parçalara bölünür, her biri esnek ortamda nokta kaynak (çift kuvvet çifti) sayılır.
Yer yüzeyinin etkisi ayna görüntüsüyle yaklaşık olarak eklenir. Okada (1992) çözümüyle karşılaştırma README'de.
Koordinatlar: x doğu, y kuzey, z yukarı, km. Gerilim: bar. Çekme pozitif.
"""
import numpy as np

MU = 3.0e10        # kayma katsayısı, Pa
NU = 0.25          # Poisson oranı
SURTUNME = 0.4     # etkin sürtünme katsayısı
KENET = 15.0       # kırılan derinlik, km
DERIN = 8.0        # gerilimin hesaplandığı derinlik, km
ADIM = 3.0         # parça boyu, km


def uzunluk_wc(m):
    """Kırık uzunluğu, km (Wells ve Coppersmith 1994, yanal atım, yüzey kırığı)."""
    return 10 ** (-3.55 + 0.74 * m)


def moment(m):
    return 10 ** (1.5 * m + 9.1)


def yon(dx, dy, egim, kayma):
    """Kırık yüzeyinin normali ve üst bloğun kayma yönü. egim ve kayma (rake) derece; yüzey sağa dalar."""
    u = np.hypot(dx, dy)
    s = np.array([dx / u, dy / u, 0.0])
    sag = np.array([s[1], -s[0], 0.0])
    e, r = np.radians(egim), np.radians(kayma)
    dalim = np.cos(e) * sag + np.array([0, 0, -np.sin(e)])
    n = np.sin(e) * sag + np.array([0, 0, np.cos(e)])
    return n, np.cos(r) * s - np.sin(r) * dalim, dalim


def parcala(xy, egim, kayma, atim_m):
    """Kırık çizgisini nokta kaynaklara böler: konumlar (km) ve moment tansörleri (N m)."""
    xy, P, T = np.asarray(xy, float), [], []
    for a, b in zip(xy[:-1], xy[1:]):
        L = np.hypot(*(b - a))
        nL = max(1, round(L / ADIM))
        n, k, d = yon(*(b - a), egim, kayma)
        W = KENET / np.sin(np.radians(egim))
        nW = max(1, round(W / ADIM))
        M0 = MU * (L / nL * 1e3) * (W / nW * 1e3) * atim_m
        M = M0 * (np.outer(n, k) + np.outer(k, n))
        for i in range(nL):
            for j in range(nW):
                P.append(np.r_[a + (b - a) * (i + 0.5) / nL, 0] + d * W * (j + 0.5) / nW)
                T.append(M)
    return np.array(P), np.array(T)


def yerdegistirme(X, P, T):
    """X noktalarında (km) yer değiştirme, m."""
    R = np.diag([1.0, 1.0, -1.0])
    top = np.zeros_like(X)
    for p, t in ((P, T), (P @ R, R @ T @ R)):      # gerçek kaynak + ayna görüntüsü
        d = (X[:, None] - p[None]) * 1e3
        r = np.linalg.norm(d, axis=2)
        Md = np.einsum("pij,xpj->xpi", t, d)
        dMd = np.einsum("xpi,xpi->xp", d, Md)
        top += ((2 - 4 * NU) * Md / r[..., None] ** 3 + 3 * d * (dMd / r ** 5)[..., None]).sum(1)
    return top / (16 * np.pi * MU * (1 - NU))


def gerilim_tansoru(X, P, T, h=0.05):
    G = np.zeros((len(X), 3, 3))
    for j in range(3):
        e = np.zeros(3)
        e[j] = h
        G[:, :, j] = (yerdegistirme(X + e, P, T) - yerdegistirme(X - e, P, T)) / (2 * h * 1e3)
    E = (G + G.transpose(0, 2, 1)) / 2
    lam = 2 * MU * NU / (1 - 2 * NU)
    return lam * np.trace(E, axis1=1, axis2=2)[:, None, None] * np.eye(3) + 2 * MU * E


def coulomb(X, n, k, P, T):
    """Alıcı fay üzerinde Coulomb gerilim değişimi, bar. Artı: kırılmaya yaklaştı."""
    S = gerilim_tansoru(X, P, T)
    tr = np.einsum("xij,xj->xi", S, n)
    return (np.einsum("xi,xi->x", tr, k) + SURTUNME * np.einsum("xi,xi->x", tr, n)) / 1e5


def alici(xy, egim, kayma, adim=5.0):
    """Alıcı fay boyunca hesap noktaları."""
    xy, X, N, K = np.asarray(xy, float), [], [], []
    for a, b in zip(xy[:-1], xy[1:]):
        m = max(2, round(np.hypot(*(b - a)) / adim))
        n, k, d = yon(*(b - a), egim, kayma)
        for i in range(m):
            X.append(np.r_[a + (b - a) * (i + 0.5) / m, 0] + d * DERIN / np.sin(np.radians(egim)))
            N.append(n)
            K.append(k)
    return np.array(X), np.array(N), np.array(K)


def aktarim(kaynak, hedef, en_yakin=5.0, sinir=10.0):
    """
    kaynak: dict(xy, egim, kayma, atim); hedef: dict(xy, egim, kayma).
    Hedef boyunca ortalama ve en yüksek değişim (bar) ile yükü artan bölümün oranı.
    Kırığın ucuna 5 km'den yakın noktalar atılır: orada değer anlamsız biçimde büyür.
    """
    P, T = parcala(kaynak["xy"], kaynak["egim"], kaynak["kayma"], kaynak["atim"])
    X, N, K = alici(hedef["xy"], hedef["egim"], hedef["kayma"])
    uzak = np.array([np.linalg.norm(P - x, axis=1).min() for x in X])
    s = uzak > en_yakin
    if not s.any():
        return None
    c = np.clip(coulomb(X[s], N[s], K[s], P, T), -sinir, sinir)
    return dict(ort=float(c.mean()), enb=float(c.max()), artan=float((c > 0).mean()))
