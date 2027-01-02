# Türkiye Deprem Olasılık İzleme (sürüm 8.8)

Türkiye ve çevresi için (35,5–42,5° K, 25,5–45° D) 1, 7 ve 30 günlük, 6 aylık, 1 ve 5 yıllık deprem **olasılığı** hesaplar.

**Erken uyarı sistemi değildir.** Gerçek erken uyarı, deprem başladıktan sonra yüzlerce istasyonun canlı verisiyle saniyeler kazandırır.
Bu program deprem kataloğunu dakikalar sonra okur. Deprem günü bildirmez. Resmî kaynak AFAD'dır; sonuçları halka alarm olarak yayımlamayın.

## Kurulum

Python 3.10 veya üstü gerekir.

    pip install -r requirements.txt

## Kullanım

    python turkiye_deprem.py guncelle
    python turkiye_deprem.py tahmin
    python turkiye_deprem.py surekli --dakika 15
    python turkiye_deprem.py surekli --bildirim https://ntfy.sh/tahmin-edilemez-bir-ad
    python turkiye_deprem.py senaryo --enlem 38.6 --boylam 39.8 --buyukluk 7.0
    python turkiye_deprem.py sina

Sonuç `panel.html` dosyasında. Bildirim, yeni bir M5,5+ depremde ve hareketlilik düzeyi değişince gider.
ntfy.sh konuları herkese açıktır: adı bilen okuyabilir, bu yüzden zor bir ad seçin.

## Ücretsiz yayınlama (GitHub Pages)

Bilgisayarınızın açık kalması gerekmez. `.github/workflows/yayinla.yml` yarım saatte bir veriyi çeker, tahmini hesaplar ve siteyi yeniler.

1. github.com'da **Public** (herkese açık) boş bir depo açın; ana dalın adı `main` olsun.
2. Depoda **Settings > Pages > Build and deployment > Source** için **GitHub Actions** seçin.
3. **Add file > Upload files** ile bu klasörün *içindekileri* sürükleyin (`.github` klasörü dahil) ve **Commit changes** deyin.
4. **Actions** sekmesinde çalışmanın bitmesini bekleyin. Site adresi: `https://KULLANICI.github.io/DEPO/`; karne: `.../tahmin-karnesi.html`.

- Telefona bildirim için: **Settings > Secrets and variables > Actions > New repository secret**, ad `BILDIRIM`, değer `https://ntfy.sh/zor-bir-ad`. Aynı adı ntfy uygulamasında izleyin.
- Yedek zamanlayıcı: **Settings > Environments** altında `bekleme` ortamı ve 30 dakikalık *Wait timer* gerekir. `nobetci.yml` her 30 dakikada siteyi günceller ve kendini yeniden başlatır.
- Depo herkese açık olduğu için kod ve veriler de görünür. Parola ya da gizli bildirim adresi koymayın.
- Günün dondurulan tahmini depoya kaydedilir; kaydın tarihi GitHub'da da görünür.
- Bilgisayarınızda ayrıca `surekli` çalıştırmayın; iki ayrı günlük kayıt oluşur.
- Site satış ya da ticari hizmet içinse GitHub Pages uygun değildir; AFAD ve Kandilli verisi için de önce izin alın.

## Veri kaynakları (hepsi `guncelle` ile tazelenir)

| Kaynak | Ne için | Kaynak çökerse |
|---|---|---|
| USGS | Modelin asıl kataloğu | Eldeki katalogla sürer |
| AFAD (yedekler: Kandilli, EMSC) | Son depremler; USGS'te henüz olmayan M4,5+ kayıtlar 3 gün geçici eklenir | Sırayla Kandilli ve EMSC'ye geçer |
| GFZ Potsdam (yedek: NOAA SWPC) | Günlük manyetik etkinlik (Ap) | NOAA'ya geçer; ikisi de yoksa yalnızca manyetiksiz sonuç verilir |
| EMSC | M3+ depremler: `kucuk_depremler.csv` (M3,5+, modelde) ve `volkan_depremleri.csv` (magma göstergesi) | Eldeki dosyayla sürer |
| USGS (dünya) | M6+ depremler: `dunya_m6.csv`, panelde son 30 gün | Eldeki dosyayla sürer |
| `insar_gerinim.csv` | İsteğe bağlı InSAR gerinim haritası (enlem,boylam,gerinim; nanogerinim/yıl) | GNSS ile sürer |

AFAD'ın küçük depremleri `afad_arsiv.csv` dosyasında birikir. Model bunları henüz kullanmaz; yeterince veri birikince daha düşük büyüklüklerle eğitim denenebilir.
AFAD ve USGS büyüklükleri aynı ölçek değildir; geçici kayıtlar bu yüzden kısa süre tutulur.

Her kaynağın son çekildiği an `kaynak_durumu.json` dosyasında ve sitenin üstünde görünür.

Sabit veriler: `volkanlar.json` (14 genç volkan), `efsm20.json` (Basili vd. 2022, INGV, doi:10.13127/efsm20, CC BY 4.0).
MTA Diri Fay Haritası (2026) kullanılmaz: yazılı izin olmadan çoğaltılması, değiştirilmesi ve yayımlanması yasaktır.

## Geçmiş tahminler sayfası

`site/gecmis.html`: 2003'ten beri haftalık geriye dönük tahminler (`arsiv_gecmis.json`, `sina` komutuyla yenilenir) ve `gunluk/` klasöründeki canlı kayıtlar; yanında gerçekten olan depremler.

## Tahmin karnesi

- Her günün ilk hesabı `gunluk/` klasöründe dondurulur; `kayit_defteri.csv` dosyasındaki özet zinciri sonradan değişikliği ele verir.
- M5+ depremler, yalnızca kendilerinden önceki son tahminle eşleştirilir.
- `site/tahmin-karnesi.html` web sitesine olduğu gibi konabilir ya da `<iframe>` ile gömülebilir; ham veri `site/karne.json`.
- Sayfa tutanlarla birlikte kaçanları ve boşa çıkan uyarıları da gösterir. Yalnızca tutanları yayımlamak okuyucuyu yanıltır.

## Yöntem

1. **Katalog:** USGS, M4,5+, 1990'dan bugüne, derinliği 60 km'ye kadar.
2. **ETAS:** Her deprem yenilerini tetikler; üstüne arka plan eklenir.
3. **Küçük depremler:** EMSC'nin M3,5+ kayıtlarından yer yoğunluğu. Arka planın yaklaşık %62'si; 2020–2026 testinde katkısı +0,13 (%95 aralık 0,05–0,19).
   M3,5–4,4 depremler ayrıca tetikleyici sayılır; çarpanlarını veri belirler (katkı +0,15, aralık 0,10–0,18). Tahmin penceresinde olacak küçük depremler de canlandırılır.
   **GNSS:** Nevada Geodetic Laboratory (MIDAS) istasyon hızlarından gerinim haritası. Arka plana hangi oranda katılacağını veri belirler (küçük depremler eklendikten sonra %0).
4. **Fay parçaları:** 23 parça; son kırılma ve tekrar aralığından BPT modeliyle kırılma olasılığı.
5. **Gerilim aktarımı (`gerilim.py`):** Komşu kırılmaların Coulomb gerilimi fayın "saatini" ileri ya da geri alır. İki kırılma arası birikim 30 bar varsayılır.

6. **Birlikte kırılma (`birlesik.py`):** Kırık, komşu parçaya onun doluluğuyla orantılı bir olasılıkla geçer; oran listedeki geçmiş depremlerden kestirilir (bugün %32).
   Parçaların toplam kırılma olasılığı değişmez. Sınama: 2023 üçlüsü için M7,7 (gerçek 7,8), 1939 için M7,8.
7. **M7+ sonrası:** İlk 7 günün artçı üretkenliği 2 kat alınır. Çarpan 2020 öncesi dünya depremlerinden öğrenildi, 2020 sonrası dünya depremlerinde sınandı.
8. **Listede olmayan faylar:** EFSM20'de en büyük depremi M6,7+ olan 103 fay. Hız = 0,5 x moment hızı / en büyük depremin momenti; 0,5 bir varsayımdır.
9. **Sıra etkisi:** Parça i kırılırsa komşu j'nin 5 yıllık olasılığının nasıl değiştiği, Coulomb gerilimiyle.
10. **Açık fay kaynakları (`fay_kaynak.py`):** GEM ve EFSM20 günde bir denetlenir. GEM değişirse haritadaki çizgiler yenilenir; EFSM20 değişirse yalnız haber verilir, sınanmadan hesaba girmez.
11. **Ay gelgiti (`gelgit.py`):** Ay ve Güneş konumundan günlük gelgit aralığı; hız exp(0,018 z) ile çarpılır (±0,010). Türkiye (1.304 deprem) ve dünya (8.652 bağımsız sığ M5,5+) birlikte öğrenildi. 2020–2026 Türkiye katkısı 0,0008 (%95 aralık -0,0007–0,0018); dünyada M6+ için işaret ters. Kanıtlanmış değil. Öğrenme: `gelgit_ogren.py`.
12. **Ek etkenler (sayfada açık gelir, düğmeyle kapatılır; karne ve kayıtlar etkensiz tutulur):** manyetik etkinlik ve magma göstergesi (`magma.py`). Magma akışını günlük ölçen ağ olmadığı için gösterge, 14 genç volkanın 40 km çevresinde son 30 gündeki M3+ deprem artışıdır.
   Magma göstergesinin 2020–2026 katkısı +0,05 (%95 aralık -0,01–0,16); 2025 Santorini dönemi çıkarılınca +0,01. İkisi de kanıtlanmış değil; manyetik katsayı sıfırdan ayırt edilemiyor.

Bütün formüller: `site/yontem.html`.

Yeni bir M6,5+ depremde kırılan yüzey, merkez üssüne en yakın parça ve büyüklüğün gerektirdiği uzunlukla **otomatik tahmin edilir**;
panelde "geçici" yazar. Büyük depremlerde gerçek kırık çok daha uzun olabilir (2023 M7,8'de otomatik tahmin Erkenek'i kaçırıyor).
Ölçülen kırık yayımlanınca `fay_parcalari.json` dosyasına yılı ve atımı ekleyin, `LISTE_TARIHI` değerini ilerletin.

## Doğrulama

- Karne (2020-2026, geriye dönük): 130 adet M5+ depremin 18'ine %5 ve üstü olasılık verilmişti. Haftalık M5+ olasılığı ortalama %19,0 verildi, haftaların %19,5'inde oldu.
- Bölge genelinde hangi haftada M5+ olacağını neredeyse ayırt edemiyor: AUC 2020–2026'da 0,48; 2008–2026'da 0,59. Modelden üretilen yapay kataloglarda, yani model kusursuz olsaydı, değer 0,55 çıkıyor; 7 yıllık örnekte 0,45–0,62 arasında oynuyor.
- Aynı yerde zamanlama (en az 1 saat önceki bilgiyle, 2008–2026): bütün M5+ depremler 0,74 (%95 aralık 0,64–0,81); 2023 ve Santorini dışında 0,67 (0,61–0,73); ilk M5+ depremler 0,58 (0,51–0,65); ilk M6+ depremler 0,52 (0,28–0,75, yalnız 15 deprem).
- Saatlik tazelemenin günlüğe göre kazancı: M4,5+ deprem başına 1,81 (0,33–3,22); 2023 ve Santorini dışında 0,56 (0,25–0,89).
- Sayı: 374 M4,5+ bekledi, 555 oldu. 2023 ve 2025 dizileri dışındaki 301 haftada 240 bekledi, 247 oldu.
- Ek etkenler (`python turkiye_deprem.py faktor`, `faktor_testi.json`): manyetik etkinlik, gelgit, mevsim ve gün uzunluğunun katkısı gösterilemedi.

- `gerilim.py`, Okada çözümüyle 600'er noktada karşılaştırıldı: yanal atımlı kaynaklarda ortanca fark %2–5, işaret uyumu %99,7 ve üstü;
  normal ve oblik kaynaklarda ortanca fark %7–10, işaret uyumu %98.
- 2023 M7,8'in Çardak fayına etkisi: batı ve orta kesim yükleniyor, doğu kesim rahatlıyor; M7,5'in merkezinde yaklaşık +0,9 bar.
- 2020–2026 haftalık testi: GNSS, fay parçaları ve gerilim aktarımı tek tek eklendiğinde bilgi kazancındaki değişimlerin %95 aralığı 0'ı içeriyor.
  Yani haftalık tahmini iyileştirdikleri gösterilemedi. Asıl kazanç artçı modelinden geliyor.
- Testte fay parametreleri bugünkü yayınlardan alındı; bu, fay modülüne hafif bir avantaj sağlar.

- Uzun süreli tahmin (`uzun_sinama.json`, 2003–2026): 1 yıllık M6+ için ortalama %58 verildi, yılların %46'sında oldu; M7+ için %13 verildi, %12,5'inde oldu. Hangi yılın hareketli geçeceğini ayırt edemiyor.
- 5 yıllık M7+ için ortalama %50 verildi, birbirine binen 20 denemenin %60'ında oldu; örnek az.
- Veri testleri: `veri_testi.json`.

## Zamanlama (`zamanlama.py`, `zamanlama_testi.json`)

- Haritadaki “Şu anki hareketlilik” katmanı, 50 km çevrenin anlık ETAS hızının arka plan hızına oranıdır.
- **Öncü depremler:** 2005'ten beri 128 ilk M5+ depremin 41'inden önceki 24 saatte 30 km içinde M3+ deprem vardı (%32; aynı yerlerde sıradan günde %2). Tersine, M3,0–3,4 bir depremden sonra 7 günde 50 km içinde M5+ olma oranı %0,27.
- ETAS her depremi olası öncü sayar. Ayrı bir öncü çekirdeği (büyüklük x yaş dilimi) ek katkı sağlamadı: 0,04 (-0,02–0,12).
- Denenip alınmayanlar: küçük deprem artışı, hızlanma, sessizleşme, b değeri, küme özellikleri, EEPAS, dünya etkinliği, modelin kendi hatasından düzeltme, parça ağırlıkları. Öğrenme yalnız önceki yıllarda, sınama 2014–2026'da; 90 günlük bloklarla yeniden örnekleme.
- M2+ depremler (EMSC, 165.197 kayıt) de denendi; M3+ kullanmaya göre iyileşme görülmedi.

## Dünya testi (`dunya.py`)

`dunya_m6.csv`: USGS, 1990–2026, 5.549 adet M6+ deprem. Panelde yalnızca Türkiye gösterilir; dünya verisi sınama ve kıyas içindir.
Dosya her `guncelle` ile tazelenir; dünya testi yalnızca `python dunya.py` çalıştırılınca yeniden hesaplanır.

- **Manyetik etkinlik:** işe yarar etki bulunmadı.
- **Uzak tetikleme (1.500 km ötesi, M6+):** artış görülmedi. Daha küçük depremler sınanmadı.
- **Dünya artçı davranışı:** üç biçimde denendi, hiçbirinin katkısı Türkiye 2020–2026 testinde kanıtlanmadı; modele alınmadı.
- **Kıyas:** M7+ depremden sonra 7 gün, 100 km içinde M6+ görülme oranı dünyada %40; çarpansız model %22 veriyordu, çarpanla %41.
- Magma ve manto akışı için günlük, dünya çapında ölçüm yoktur; yalnızca volkan çevresindeki deprem artışı dolaylı gösterge olarak sınandı.

## Bilinen eksikler

- Birlikte kırılma yalnızca listedeki, uç uca gelen ve aynı tür kayan parçalar arasında hesaplanır.
- Manto akışı, su basıncı ve sismik dalgaların anlık etkisi yok.
- 1992 Erzincan gibi listede ayrı parça olmayan eski depremlerin yükü hesaba girmiyor.
- Kırılma tarihi bilinmeyen faylar yalnızca ortalama hızlarıyla hesaba giriyor.

Kaynaklar: USGS ComCat; Nevada Geodetic Laboratory; GEM Global Active Faults (CC BY-SA 4.0); Natural Earth.

## Sürüm 8.1'de düzeltilen yanlışlar

- Tahmin süresi içinde olacak M3,5–4,4 depremler canlandırılmıyordu; özellikle uzun sürelerde olasılıklar düşük çıkıyordu (1 yıllık M6+ %48 yerine %58).
- Manyetik katsayı, küçük depremlerin katkısı hesaba katılmadan öğreniliyordu ve yapay olarak büyümüştü (-0,13; düzeltilince -0,04 ± 0,03).
- Canlı EMSC verisinde ve magma göstergesinde 60 km'den derin depremler ayıklanmıyordu.
- M7+ bir depremden hemen sonra hesap belleği taşırabiliyordu; iş parçalara bölündü.

## Sürüm 8.2

- Zamanlama ölçüldü: aynı yerdeki başarı, kuramsal üst sınır, tazeleme sıklığının etkisi. Ayrıntı: `zamanlama_testi.json`.
- Haritaya “Şu anki hareketlilik” katmanı, siteye öncü deprem ve zamanlama bölümleri eklendi.
- Olasılık hesabı değişmedi: denenen hiçbir yeni işaret M5+ depremlerde doğrulanmadı.

## Dünya köşesi (sürüm 8.3, `dunya_kose.py`, `kose/`)

- 3B küre: son 30 günün M5+ depremleri (USGS) oldukları derinlikte, derinlik 3 kat büyütülmüş; etkin volkanlar (NASA EONET'teki açık kayıtlar, USGS HANS alarmları).
- Ülke bilgisi: 1990'dan beri son M6+, en büyük deprem ve M6+ sayısı (`ulke_deprem.json`). Kıyıdan en çok 200 km açıktaki deprem en yakın ülkeye yazılır. Türkiye dışında olasılık hesaplanmaz.
- Yakınlaşınca yalnızca Türkiye ve 40 km açığındaki hücrelerin olasılığı görünür.
- Magma akışı canlı ölçülmez; manto ve çekirdek ölçekli çizimdir.

## 10 ve 20 yıllık süreler (sürüm 8.4)

- M7+ için bugün 10 yılda yaklaşık %72, 20 yılda %92 (harita alanının tamamı).
- Geriye dönük sınama: 2003–2017 başlangıçlı, birbirine binen 15 adet 10 yıllık denemede ortalama %75 verildi, hepsinde oldu. 20 yıl için sınama yapılamıyor.
- `tarihi_sinama.json`: USGS kataloğunda 1904–2026 arasında bölgede 29 adet M6,95+ sığ deprem var. Ayrı 10 yıllık 12 dönemin 11'inde, 20 yıllık 6 dönemin 6'sında M7+ oldu; en uzun ara 14,4 yıl.
- Model 1990 sonrasına göre ayarlı olduğu için uzun sürelerde M7+ olasılığını düşük veriyor olabilir. Kanıtı az olduğundan yapay bir düzeltme eklenmedi.

## 50 ve 100 yıllık süreler (sürüm 8.5)

- Beklenen sayı (harita alanı, 100 yıl): M6+ 105, M7+ 14. 1904–2026 kataloğunun hızıyla 107 ve 24. M6+ uyuyor; M7+ düşük, çünkü her fay parçası en çok bir kez kırılıyor ve model 1990 sonrasına göre ayarlı.
- Bu süreler geriye dönük sınanamaz. 100 yılda her parçanın bir kezden çok kırılma olasılığı hesaba katılmaz.
- Magma ve manyetik etkenleri sayfada açık gelir. Katkıları kanıtlanmış değildir; etkensiz sonuç yanında yazar.

## CSEP testleri ve yalnız ETAS (sürüm 8.7, `csep_testi.py`)

- **Geçmiş sınav** (`python turkiye_deprem.py csep`, birkaç dakika): 2020'den bugüne 365 hafta; her hafta yalnızca önceki veriyle 100.000 canlandırma. N, S, PL (Savran vd. 2020), M (Serafini vd. 2024), T (Rhoades vd. 2011; ayrıca 4 haftalık blok aralığı). Sonuç `csep_testi.json`.
- **Sonuç, bütün sistem:** M5+ ve M6+ sayısı, haftalık N (p=0,53), M (0,25) ve PL (0,78) geçti; S sınırda (0,054; başka tohumlarla 0,047–0,074); toplam M4,5+ sayısı kaldı (374 beklendi, 555 oldu, p=0,001). Fark 2023 ve 2025 dizilerinin başladığı haftalarda.
- **Yalnız ETAS:** fay, GNSS, küçük deprem ve M7+ çarpanı olmadan ayrıca eğitilir. Bütün sistem ona göre deprem başına 0,34 kazandırıyor (%95 aralık 0,18–0,42). Sitede “Yalnız ETAS” düğmesiyle haritası görülür.
- **Doğrulama:** N, S ve PL 16 haftada, M bir haftada, T yapay veride pyCSEP 0.8.2 ile karşılaştırıldı; N, S ve PL'de en büyük fark 0,0008, M ve T de uyuşuyor. Canlandırmanın kendisi “gerçek” sayılınca testler en çok %2,5 oranında yanlış kaldı.
- **Canlı sınav:** günlük kayda 1 günlük tahmin (üç model, hücre hızları) eklenir; süresi dolunca N, S, M, T hesaplanır. En az 10 adet M4,5+ deprem olmadan sonuç verilmez.
- **Sınır:** 2020–2026 dönemi, hangi verinin sisteme gireceğine karar verirken de kullanıldı; bağımsız kanıt canlı sınavdır.
- **Ek etkenler sınavda (sürüm 8.8):** katsayılar her yılın başında yalnızca önceki veriden öğrenilir (magma 2010'dan haftalık, manyetik 1991'den, gelgit Türkiye 1991 + dünya 1990'dan; `gelgit_yillik.json`, üretimi `python gelgit_ogren.py dunya_m5.csv.gz yillik`). Etkensiz sisteme göre deprem başına kazanç (4 haftalık blok %95 aralığı): magma 0,069 (-0,032–0,203), manyetik -0,0004 (-0,007–0,004), gelgit 0,0036 (-0,0006–0,0055), üçü birlikte 0,073 (-0,031–0,212). 2023 ve 2025 dizileri çıkarılınca 0,017 / -0,006 / 0,0001 / 0,011; hepsinin aralığı 0'ı içeriyor. Kanıtlanmış değil. Günlük canlı kayda etkenli hız da yazılır.
