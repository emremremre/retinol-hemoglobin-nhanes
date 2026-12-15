# Ön kayıt: Besin biyobelirteçleri ile klinik laboratuvar değerleri arasında şekil taraması (NHANES)

Yazılma: 11.12.2026. Bu dosya, aşağıdaki çiftlerin hiçbirinde biyobelirteç ile sonuç arasındaki ilişkiye bakılmadan önce yazıldı. Analizden önce SHA-256 özeti `HIPOTEZ_onkayit.sha256` dosyasına kaydedilecek ve bu dosya sonradan değiştirilmeyecek. Ön kayıtta olmayan her analiz sonuç dosyalarında "sonradan" diye etiketlenecek.

## Amaç

Ana projede (`../../NOTLAR.md`) serum C vitamini ile serum ürik asit arasında ters U biçiminde bir ilişki bulundu. Yayımlanmış çalışmalar bu ilişkiyi doğrusal varsaydığı için düşük uçtaki yükselen kol gözden kaçmıştı. Bu tarama aynı yöntemi genelleştiriyor: NHANES'te besin biyobelirteçleri ile yaygın klinik laboratuvar değerleri arasındaki ilişkilerde, doğrusal ya da log-doğrusal bir modelin yakalayamayacağı şekilleri (U, ters U, eşik ya da plato) sistemli biçimde arıyor.

## Hipotez ve öngörü

- **Genel hipotez:** Literatürde çoğunlukla doğrusal modellenen biyobelirteç–laboratuvar ilişkilerinin bir kısmı monoton değildir (U ya da ters U) ya da bir eşikten sonra düzleşir.
- **Öngörü:** Bu bir keşif taramasıdır; hangi çiftte şekil çıkacağına dair önceden bir öngörü yok. Tek kesin öngörü pozitif kontrol içindir: yöntem C vitamini–ürik asit çiftinde ters U'yu yakalamalıdır.
- Keşifte aday çıkan bir çift, ancak bağımsız döngülerde aynı şekil tekrarlanırsa "tekrarlanan aday" sayılır. Yeni ve tekrarlanan bir aday çıkarsa ayrıntılı analize geçilmez; aday olarak bildirilir, karar Emre'nindir.

## Veri setleri

- **Keşif:** NHANES 2003-2004 (C) + 2005-2006 (D). Tasarım serbestlik derecesi 30 (60 PSU, 30 tabaka).
- **Tekrar:** biyobelirtecin ölçüldüğü, keşifle örtüşmeyen en yakın döngüler:

| Biyobelirteç | Tekrar seti | Not |
|---|---|---|
| C vitamini | 2017-2018 (J) | 2007-2016 arasında ölçülmedi |
| 25(OH)D | 2015-2016 + 2017-2018 (I+J) | LC-MS/MS; 2003-2006 değerleri LC-MS/MS eşdeğeri (LBDVIDMS) |
| Serum folat | 2015-2016 + 2017-2018 (I+J) | 2017-2018'de alt örneklem, kendi ağırlığı WTFOL2YR kullanılır; yöntem farklı (LC-MS/MS) |
| B12 vitamini | 2011-2012 + 2013-2014 (G+H) | 2015-2018'de ölçülmedi; bu döngülerde CRP yok |
| Beta-karoten, retinol, alfa-tokoferol | 2017-2018 (J) | 2007-2016 arasında ölçülmedi |
| Ferritin (yalnız kontrol) | 2015-2016 + 2017-2018 (I+J) | Yalnız 20-49 yaş kadınlar |

## Çift listesi (41 tarama çifti + 1 bilinen eşik kontrolü)

**Biyobelirteçler (7):** serum C vitamini (`vic`, mg/dL), serum 25(OH)D (`vitd`, nmol/L), serum folat (`fol`, nmol/L), serum B12 vitamini (`b12`, pg/mL), toplam beta-karoten (trans + cis, `bkar`, µg/dL), retinol (A vitamini, `retinol`, µg/dL), alfa-tokoferol (E vitamini, `atoc`, µg/dL).

**Sonuçlar (6):** serum ürik asit (`ua`), C-reaktif protein (`crp`, mg/L; 2003-2006'da standart, 2015-2018'de yüksek duyarlıklı ölçüm), ALT (`alt`), HbA1c (`hba1c`), eGFR (`egfr`, CKD-EPI 2021, ırk terimsiz), hemoglobin (`hb`).

**Tarama çiftleri:** 7 × 6 = 42 çiftten B12–CRP çıkarıldı (B12'nin tekrar döngülerinde CRP ölçülmedi, tekrar mümkün değil). Kalan **41 çift** tek bir aile olarak FDR düzeltmesine girer. C vitamini–ürik asit çifti bu listede **pozitif kontroldür**: yöntem onu yakalamalıdır, ama yeni bulgu sayılmaz.

**Bilinen eşik kontrolü (FDR ailesi dışında):** ferritin–hemoglobin, yalnız 20-49 yaş gebe olmayan kadınlarda (NHANES 2003-2006'da ferritin yalnız bu grupta ölçüldü). Demir eksikliğinde hemoglobinin düşük ferritinde hızla yükselip sonra düzleştiği bilinir. Bu çift, yöntemin eşik şeklini de yakalayıp yakalamadığını gösterir.

**Listeden bilerek çıkarılanlar ve nedeni:**
- Trigliserit ve HDL: yağda çözünen vitaminler ve karotenoidler kanda lipoproteinlerle taşınır, bu yüzden lipid sonuçlarıyla ilişkileri büyük ölçüde taşıma etkisidir. D vitamini–lipid şekilleri ise çok çalışılmıştır. Çift bütçesi (~40) yüzünden lipid sonuçları ve lökosit dışarıda bırakıldı.
- Selenyum: 2005-2006'da ölçülmedi; tekrar yalnız tam kan (farklı ortam) ya da alt örneklemle mümkün.
- Ferritin tarama biyobelirteci olarak alınmadı: keşif döngülerinde yalnız 20-49 yaş kadınlarda ölçüldü (n ≈ 1.900) ve akut faz proteini olduğu için CRP ile ilişkisi kendiliğinden vardır.
- RBC folat yerine serum folat seçildi: RBC folat hematokrit ile hesaplanır, hemoglobin sonucuyla mekanik olarak bağlıdır.

## Dahil etme

- 20 yaş ve üstü, gebe olmayan (RIDEXPRG ≠ 1), MEC ağırlığı > 0 (2017-2018 folat için WTFOL2YR > 0).
- Biyobelirteç ve sonuç ölçülmüş, bütün karıştırıcılar eksiksiz (yaş, cinsiyet, etnik köken, gelir/yoksulluk oranı, BMI, kotinin, kreatinin; beta-karoten ve alfa-tokoferol için ayrıca total kolesterol ve trigliserit).
- Ferritin kontrolü: ayrıca kadın ve 20-49 yaş.
- Sonuca göre dışlama yapılmaz (örneğin CRP > 10 mg/L olanlar çıkarılmaz).

## Ölçek kuralı (envanterden, ilişkiye bakmadan)

Keşif setinde ağırlıklı çarpıklığı 2'den büyük olan değişken log ölçeğinde analiz edilir (`envanter.txt`):
- Biyobelirteçler: C vitamini (0,86), 25(OH)D (0,71), retinol (0,81) **ham**; folat (21,5), B12 (49,2), beta-karoten (5,4), alfa-tokoferol (2,3), ferritin (13,7) **log**.
- Sonuçlar: ürik asit (0,46), eGFR (−0,64), hemoglobin (−0,32) **ham**; CRP (10,2), ALT (34,2), HbA1c (4,5) **log**.

## Model

Her çift için, anket ağırlıklı en küçük kareler:

sonuç ~ RCS5(biyobelirteç) + RCS4(yaş) + kadın + etnik köken (RIDRETH1, 4 gösterge, referans Hispanik olmayan beyaz) + gelir/yoksulluk oranı + RCS4(BMI) + log(kotinin) + aktif sigara göstergesi (kotinin ≥ 3 ng/mL) + RCS4(eGFR) + döngü göstergeleri

- RCS5: 5 düğümlü kısıtlı kübik spline, düğümler analiz örnekleminde biyobelirtecin (analiz ölçeğinde) ağırlıksız 5., 27,5., 50., 72,5. ve 95. yüzdelikleri. Taban fonksiyonu ana projedeki `rcs_taban` ile aynı.
- RCS4: 4 düğüm, 5., 35., 65., 95. yüzdelikler. Karıştırıcılar esnek alınıyor, çünkü yaşın ya da BMI'nin doğrusal olmayan etkisi biyobelirtece kayıp sahte bir eğrilik üretebilir.
- Sonuç eGFR iken eGFR karıştırıcı olarak girmez.
- Beta-karoten ve alfa-tokoferol modellerine total kolesterol (doğrusal) ve log trigliserit eklenir (lipid taşınması düzeltmesi).
- Ferritin kontrolünde cinsiyet terimi yoktur.
- Ağırlık: MEC ağırlığı (2017-2018 folat için WTFOL2YR), set içindeki döngü sayısına bölünür.
- Varyans: SDMVSTRA/SDMVPSU ile Taylor doğrusallaştırması (ana projedeki `anket_wls`). Serbestlik derecesi d = PSU sayısı − tabaka sayısı. Güven aralıkları t(d) dağılımına dayanır.

## Şekil testi

1. **Doğrusallıktan sapma (birincil test):** spline'ın 3 doğrusal olmayan katsayısının birlikte sıfır olduğu hipotezine düzeltilmiş Wald F testi: F = (W/3)·(d − 2)/d, serbestlik dereceleri (3, d − 2).
2. **Kollar:** tahmin edilen eğri f üzerinde, analiz örnekleminde biyobelirtecin ağırlıksız yüzdelikleri P5, P25, P75, P95 ile:
   - alt kol L = f(P25) − f(P5)
   - üst kol U = f(P95) − f(P75)
   - her biri için %95 güven aralığı (t(d)). Birim başına eğimler: sL = L/(P25 − P5), sU = U/(P95 − P75).
3. **Kiriş sapması (etki büyüklüğü):** [P5, P95] aralığında 50 noktalı ızgarada, eğrinin f(P5) ile f(P95)'i birleştiren doğrudan en büyük mutlak sapması, sonucun ağırlıklı standart sapmasına bölünür (analiz ölçeğinde).

## Çoklu test

41 tarama çiftinin doğrusallıktan sapma p değerlerine Benjamini-Hochberg FDR düzeltmesi uygulanır, eşik q < 0,05.

## Keşif sınıflandırması (önceden)

- **DOĞRUSAL:** q ≥ 0,05.
- **İŞARET DEĞİŞİMİ (U ya da ters U):** q < 0,05; L ve U'nun güven aralıkları sıfırı içermiyor ve işaretleri zıt. L > 0, U < 0 ise ters U; L < 0, U > 0 ise U.
- **EŞİK / PLATO:** q < 0,05; işaret değişimi değil; kollardan tam biri sıfırı dışlıyor, diğerinin güven aralığı sıfırı içeriyor ve onun birim başına eğimi anlamlı kolunkinin üçte birinden küçük (|s_düz| < |s_anlamlı| / 3).
- **MONOTON EĞRİSEL:** q < 0,05 ve yukarıdakilerin hiçbiri değil (eğri bükülüyor ama yön değiştirmiyor ve düzleşmiyor). Log dönüşümüyle çoğunlukla yakalanır, aday sayılmaz.
- **ADAY:** sınıf İŞARET DEĞİŞİMİ ya da EŞİK / PLATO ve kiriş sapması ≥ 0,05 SD.

## Tekrar kararı (önceden)

Her aday, kendi tekrar setinde aynı modelle (düğümler ve yüzdelikler tekrar setinin kendi dağılımından) yeniden kestirilir. Tekrar setindeki doğrusallıktan sapma p değerlerine, pozitif kontrol hariç aday sayısı üzerinden Holm düzeltmesi uygulanır.

- **TEKRARLANDI:** Holm düzeltilmiş p < 0,05 VE keşifteki sınıf aynı yönlerle tekrar ediyor (işaret değişiminde L ve U yine sıfırı dışlıyor ve işaretleri keşiftekiyle aynı; eşikte aynı kol aynı işaretle sıfırı dışlıyor ve diğer kolun birim eğimi onun üçte birinden küçük).
- **KISMEN (yön tutarlı):** TEKRARLANDI değil, ama işaret değişiminde L ve U'nun nokta tahminleri keşifle aynı işaretli; eşikte anlamlı kol aynı işaretle sıfırı dışlıyor ve düz kolun birim eğimi anlamlı kolunkinden küçük.
- **TEKRARLANMADI:** diğer durumlar.

Tekrarlanan her aday için şeklin bilinip bilinmediği PubMed'de aranır (E-utilities, `tool=evrimsel_tip_tarama`, e-posta yok). Arama: biyobelirteç adı AND sonuç adı AND (nonlinear OR non-linear OR "U-shaped" OR "J-shaped" OR "inverted U" OR threshold OR plateau OR spline). Başlık ve özetler okunur. Karar: **bilinen** (aynı şekil yayımlanmış), **kısmen bilinen** (şekil başka bir toplulukta ya da yalnız dilimlerle gösterilmiş), **yeni** (bulunamadı).

## Kontrollerin başarı ölçütü

- **Pozitif kontrol (C vitamini–ürik asit):** keşifte q < 0,05 ve sınıf İŞARET DEĞİŞİMİ (ters U). Tutmazsa yöntem bu büyüklükteki şekiller için duyarsız demektir; tarama sonucu bu çekinceyle yazılır.
- **Bilinen eşik kontrolü (ferritin–hemoglobin):** keşifte doğrusallıktan sapma p < 0,05 ve alt kol L > 0 ve sıfırı dışlıyor. Sınıfı ayrıca raporlanır.

## Analizden önce bildiklerim (açıklık için)

- C vitamini–ürik asit ilişkisinin şeklini biliyorum (ana proje: 2003-2006'da ters U, 2017-2018'de yükselen kol zayıf). Bu yüzden yeni bulgu sayılmıyor.
- Envanterde yalnız tek değişkenli dağılımlara ve örneklem sayılarına baktım (`envanter.txt`, `kod/envanter.py`). Hiçbir biyobelirteç–sonuç ilişkisine bakmadım.
- Literatürden genel olarak bildiklerim: D vitamininde 50-75 nmol/L üstünde düzleşen ilişkiler sık bildiriliyor (ör. PTH ile); ileri böbrek hastalığında retinol yükselir (RBP4 böbrekten atılır); çok yüksek B12 karaciğer hastalığı ve böbrek yetmezliğiyle birlikte görülür; ferritin akut faz proteinidir. Bu şekiller çıkarsa büyük olasılıkla "bilinen" sayılacak.

## Örneklem sayıları (envanter)

- Keşif (2003-2006): çift başına yaklaşık 7.700-7.800 kişi (beta-karoten çiftlerinde ~7.450). Ferritin kontrolü: 1.909 kadın.
- Tekrar: C vitamini, beta-karoten, retinol, alfa-tokoferol ~3.700-4.170 (2017-2018); 25(OH)D ~8.700 ve folat ~7.050 (2015-2018); B12 ~9.150 (2011-2014). Ferritin kontrolü: ~2.190 kadın.
- Tekrar setleri daha küçük olduğu için (özellikle tek döngülü 2017-2018) gerçek ama küçük şekiller TEKRARLANDI yerine KISMEN çıkabilir.

## Bilinen sınırlar

- Kesitsel veri; neden-sonuç kanıtlamaz. Ters nedensellik olasıdır (ör. böbrek işlevi C vitamini ve B12 düzeyini etkiler).
- Sabit yüzdeliklere dayanan kol ölçütü, tepe noktası P5'in altında ya da P95'in üstünde olan şekilleri kaçırabilir.
- Karıştırıcı listesi bilinçli olarak kısa tutuldu (alkol, ilaçlar, takviye kullanımı, açlık durumu yok). Bir aday çıkarsa bunlar ayrıntılı analizin konusudur.
- 2003-2006 ile tekrar döngüleri arasında bazı ölçüm yöntemleri değişti (CRP, folat). Düğümler ve kollar her setin kendi yüzdeliklerinden alındığı için şekil karşılaştırması birim farkından etkilenmez, ama yöntem değişikliği şekli değiştirebilir.
