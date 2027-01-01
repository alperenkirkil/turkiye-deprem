# Tek seferlik: 1900'den beri Türkiye çevresindeki M6+ depremler (USGS ComCat, ISC-GEM kayıtları dahil)
import urllib.request
u = "https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=1900-01-01&endtime=2027-01-02&minmagnitude=5.95&minlatitude=35.5&maxlatitude=42.5&minlongitude=25.5&maxlongitude=45&orderby=time-asc"
with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "turkiye-deprem-olasilik/8.3"}), timeout=90) as y:
    m = y.read().decode()
open("hazirlik/tarihi_m6.csv", "w").write(m); print(len(m.splitlines()))
