"""
Açık fay veritabanlarının günlük denetimi. MTA verisi kullanılmaz.

- GEM Global Active Faults (GitHub, CC BY-SA 4.0): haritadaki fay çizgileri. Yeni sürüm çıkarsa çizgiler kendiliğinden yenilenir.
- EFSM20 (INGV web servisi, CC BY 4.0): kayma hızları hesaba girer. Kaynak değişirse yalnızca haber verilir; yeni sürüm
  geriye dönük testten geçmeden hesaba alınmaz.
"""
import hashlib
import json
import re
import subprocess
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

KLASOR = Path(__file__).resolve().parent
DURUM = KLASOR / "fay_kaynak.json"
HARITA = KLASOR / "harita.json"
GEM = "https://github.com/GEMScienceTools/gem-global-active-faults"
GEM_HAM = "https://raw.githubusercontent.com/GEMScienceTools/gem-global-active-faults/{}/geojson/gem_active_faults_harmonized.geojson"
EFSM = "https://services.seismofaults.eu/EFSM20/ows?" + urllib.parse.urlencode(dict(
    service="WFS", version="2.0.0", request="GetFeature", typeNames="EFSM20:efsm20_cf_top", outputFormat="application/json", srsName="EPSG:4326"))
KUTU = (25.2, 45.3, 35.2, 42.8)
TUR = (("Dextral", "sag"), ("Sinistral", "sol"), ("Normal", "normal"), ("Reverse", "ters"), ("Thrust", "ters"))


def _al(u, sure=120):
    with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem"}), timeout=sure) as y:
        return y.read()


def gem_cizgi(veri):
    """GEM kayıtlarından harita alanındaki çizgiler: [tür, [[boylam, enlem], ...]]."""
    b0, b1, e0, e1 = KUTU
    cikti = []
    for f in veri["features"]:
        g, s = f["geometry"], f["properties"].get("slip_type") or ""
        tur = next((t for a, t in TUR if s.startswith(a)), "normal")
        for cizgi in ([g["coordinates"]] if g["type"] == "LineString" else g["coordinates"]):
            parca = []
            for n in [*cizgi, None]:
                if n and b0 <= n[0] <= b1 and e0 <= n[1] <= e1:
                    q = [round(n[0], 2), round(n[1], 2)]
                    if not parca or parca[-1] != q:
                        parca.append(q)
                    continue
                if len(parca) > 1:
                    cikti.append([tur, parca])
                parca = []
    return cikti


def denetle():
    """Günde bir kez. Bir kaynak yanıt vermezse öteki yine denetlenir; ikisi de susarsa hata verir."""
    d = json.loads(DURUM.read_text(encoding="utf-8")) if DURUM.exists() else {}
    bugun = datetime.now(timezone.utc)
    if d.get("denetim", "")[:10] == bugun.date().isoformat():
        return
    hata = []
    try:
        sha = subprocess.run(["git", "ls-remote", GEM, "HEAD"], capture_output=True, text=True, timeout=60, check=True).stdout.split()[0]
        if not re.fullmatch(r"[0-9a-f]{40}", sha):
            raise ValueError("beklenmeyen yanıt")
        g = d.setdefault("gem", {})
        if g.get("surum") != sha:
            yeni, h = gem_cizgi(json.loads(_al(GEM_HAM.format(sha)))), json.loads(HARITA.read_text(encoding="utf-8"))
            if not 0.7 < len(yeni) / len(h["faylar"]) < 2:      # bozuk ya da eksik dosya haritayı silmesin
                raise ValueError(f"çizgi sayısı {len(h['faylar'])} iken {len(yeni)}")
            if yeni != h["faylar"]:
                h["faylar"] = yeni
                HARITA.write_text(json.dumps(h, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
                print(f"GEM fay çizgileri yenilendi: {len(yeni)}")
            g.update(surum=sha, alindi=bugun.isoformat(), cizgi=len(yeni))
        g["denetim"] = bugun.isoformat()
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as h:
        hata.append(f"GEM: {h}")
    try:
        f = sorted(json.dumps([q["geometry"], q["properties"]], sort_keys=True) for q in json.loads(_al(EFSM))["features"])
        if len(f) < 500:
            raise ValueError(f"yalnızca {len(f)} kayıt")
        e, iz = d.setdefault("efsm", {}), hashlib.sha256("".join(f).encode()).hexdigest()
        e.setdefault("iz", iz)                                   # hesaptaki sürümün izi; yeni sürüm sınanınca elle yenilenir
        e.update(denetim=bugun.isoformat(), kayit=len(f), degisti=iz != e["iz"])
        if e["degisti"]:
            print("EFSM20 kaynağı değişmiş: hesaba almadan önce sınanmalı")
    except (OSError, ValueError, KeyError) as h:
        hata.append(f"EFSM20: {h}")
    if hata:
        print("Fay kaynağı okunamadı: " + "; ".join(hata))
    if len(hata) == 2:
        raise OSError("fay kaynaklarına ulaşılamadı")
    d["denetim"] = bugun.isoformat()
    DURUM.write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
