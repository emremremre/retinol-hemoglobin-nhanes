# Ön kayıt: NHANES 1999-2018 laboratuvar değişkenleri arasında doğrusal olmayan şekil taraması (geniş tarama)

Yazılma: 11.12.2026. Bu belge, değişkenler arasındaki hiçbir ilişkiye bu veri setinde bakılmadan yazıldı. SHA-256 özeti `HIPOTEZ_genis_onkayit.sha256` dosyasına analizden önce kaydedilir.

## 1. Amaç

İlk tarama (`HIPOTEZ_onkayit.md`) 7 beslenme biyobelirteci ile 6 klinik sonuç arasındaki 41 çifte bakmıştı. Bu tarama aynı soruyu bütün evrene genişletir: NHANES'in 1999-2018 arasındaki 10 sürekli döngüsünde yetişkinlerin genelinde ölçülmüş 64 sürekli değişkenin bütün yönlü çiftlerinde, literatürde genellikle doğrusal modellenen ilişkiler arasında U, ters U ve eşik/plato biçimli olanlar aranır. Amaç keşif ve tekrardır; bulunan adaylar yayın kararı için değil, ayrıntılı ön kayıtlı sınamaya aday göstermek için raporlanır.

## 2. Daha önce bakılanlar (açıklama)

- İlk taramanın 41 çifti 2003-2006'da keşif ve 2011-2018 döngülerinde tekrar olarak incelendi (`SONUC.md`). Retinol–hemoglobin eşiği ayrıca 1999-2002'de ayrıntılı sınandı (`SONUC_retinol_hb.md`). Bu ilişkilerin şekli bilinmektedir; bu çiftler taramada kalır ama sonuç tablosunda "önceden görüldü" diye işaretlenir.
- Ana proje C vitamini–ürik asit ilişkisini birçok döngüde ve NHANES III'te inceledi. Ana projenin diğer hipotez denemeleri (H1, H3-H6) de bazı çiftlere bakmış olabilir.
- Bu tarama için yalnız tek değişkenli envanter çıkarıldı (`envanter_genis.txt`): döngü başına örneklem sayısı, ortanca, tabandaki yığılma payı ve ağırlıklı çarpıklık. Aşağıdaki log ve yığılma kuralları bu çıktıya dayanır.

## 3. Veri

- Döngüler: 1999-2000 (A), 2001-2002 (B), 2003-2004 (C), 2005-2006 (D), 2007-2008 (E), 2009-2010 (F), 2011-2012 (G), 2013-2014 (H), 2015-2016 (I), 2017-2018 (J). Yükleme kodu `kod/genis_yukle.py`.
- **Keşif seti: A, C, E, G, I. Tekrar seti: B, D, F, H, J.** Döngüler dönüşümlü bölündü. Böylece her ölçüm yöntemi dönemi iki sette de temsil edilir ve tekrar, keşiften bağımsız katılımcılarla yapılır.
- Örneklem: 20 yaş ve üstü, gebe olmayan, muayene (MEC) ağırlığı sıfırdan büyük katılımcılar. Her çift için çiftin iki değişkeni ve bütün karıştırıcılar dolu olan kişiler alınır.
- Ağırlık: döngünün 2 yıllık MEC ağırlığı, o analizde kullanılan döngü sayısına bölünür. Değişkenlerden biri bir döngüde alt örneklemde ölçüldüyse (tiroid testleri A, B, F, G; metaller H, I; folat J) o döngüde alt örneklem ağırlığı kullanılır. İki değişken aynı döngüde farklı alt örneklem ağırlıkları gerektiriyorsa o döngü o çiftten çıkarılır.
- Varyans: tabaka (SDMVSTRA) ve PSU (SDMVPSU) ile Taylor doğrusallaştırması; serbestlik derecesi PSU sayısı eksi tabaka sayısı; güven aralıkları t dağılımıyla.

## 4. Değişkenler (64)

Biyokimya: albümin, BUN, kalsiyum, glukoz (açlık değil), serum demiri, fosfor, total bilirubin, total protein, trigliserid (açlık değil), ürik asit, globulin, ALT, AST, GGT, ALP, LDH, sodyum, potasyum, klorür, bikarbonat, total kolesterol.
Tam kan sayımı: lökosit, nötrofil, lenfosit, monosit, eozinofil, eritrosit, hemoglobin, MCV, MCH, MCHC, RDW, trombosit, MPV.
Diğer klinik: HDL, HbA1c, CRP (mg/L; 1999-2010 standart, 2015-2018 yüksek duyarlı), idrar albümin/kreatinin oranı, sistolik ve diyastolik kan basıncı (okumaların ortalaması), BMI, eGFR (CKD-EPI 2021; kreatinin 1999-2000'de 1,013×+0,147, 2005-2006'da −0,016+0,978× ile düzeltilir), TSH, serbest T4, PTH.
Metaller (tam kan): kurşun, kadmiyum, civa, selenyum, manganez.
Beslenme: 25(OH)D, serum folat, eritrosit folatı, B12, homosistein, metilmalonik asit, retinol, alfa-tokoferol, gama-tokoferol, beta-karoten (trans + cis), likopen, lutein + zeaksantin, beta-kriptoksantin, C vitamini.

Yaş, cinsiyet, etnik köken, gelir ve kotinin değişken olarak taranmaz; yalnız karıştırıcıdır.

## 5. Dönüşümler ve kurallar (envantere dayanır, ilişkiye bakılmadan)

- **Log kuralı:** Ağırlıklı çarpıklığı 2'den büyük olan değişkenler log ölçeğinde alınır (hem x hem y olarak): BUN, glukoz, bilirubin, trigliserid, ALT, AST, GGT, ALP, LDH, lökosit, nötrofil, lenfosit, monosit, eozinofil, RDW, HbA1c, CRP, albümin/kreatinin oranı, TSH, serbest T4, PTH, kurşun, kadmiyum, civa, selenyum, manganez, serum folatı, B12, homosistein, metilmalonik asit, alfa-tokoferol, gama-tokoferol, beta-karoten, lutein, beta-kriptoksantin. Sıfır değer içeren değişkende log(x + en küçük pozitif değerin yarısı) kullanılır.
- **Taban yığılması kuralı:** Herhangi bir döngüde gözlemlerin %2'si ya da fazlası değişkenin en küçük değerinde toplanıyorsa (ölçüm alt sınırı ya da kaba yuvarlama) değişken "taban yığılmalı" sayılır: bilirubin (%2,5), CRP (%4,9), eozinofil (%6,1), civa (%16), kadmiyum (%27). Bu değişkenler x olarak yalnız o döngünün en küçük değerinin üstündeki gözlemlerle kullanılır; y olarak kullanılmaz, çünkü tabana yığılmış bir sonuç sahte bir düzleşme üretir.
- **Uç değer:** Her çiftte x, analiz örnekleminin 0,5. ve 99,5. yüzdeliklerinin dışında kalan gözlemler çıkarılarak kullanılır (dönüşümden sonra). y kırpılmaz.
- **Tanımsal çiftler dışarıda:** Biri ötekinden hesaplanan ya da ötekinin bileşeni olan değişkenler arasındaki çiftler taranmaz: (1) hemoglobin, eritrosit, MCV, MCH, MCHC, RDW kendi aralarında; (2) lökosit, nötrofil, lenfosit, monosit, eozinofil kendi aralarında; (3) total protein, albümin, globulin kendi aralarında; (4) total kolesterol–HDL.
- Bir çiftin keşif ve tekrar setlerinde ortak en az bir döngüsü olmalı ve her sette en az 1.000 kişi kalmalıdır; aksi halde çift taranmaz.

## 6. Model

Her yönlü çift (x → y) için ağırlıklı en küçük kareler:
y ~ RCS5(x) + RCS4(yaş) + kadın + etnik köken (4 gösterge) + gelir/yoksulluk oranı + RCS4(BMI) + log kotinin + sigara (kotinin ≥ 3 ng/mL) + RCS4(eGFR) + döngü göstergeleri.
x ya da y BMI ise BMI, eGFR ise eGFR karıştırıcılardan çıkarılır. RCS5 düğümleri x'in ağırlıksız 5, 27,5, 50, 72,5, 95. yüzdelikleri; RCS4 düğümleri 5, 35, 65, 95. yüzdelikler.

## 7. Keşif aşaması

- Doğrusallık testi: 3 doğrusal olmayan spline teriminin birlikte sıfır olduğu, düzeltilmiş Wald F testi. Bütün çiftler üzerinden Benjamini-Hochberg FDR; q < 0,05 doğrusal olmayan sayılır.
- Kollar: alt kol L = f(P25) − f(P5), üst kol U = f(P95) − f(P75), %95 güven aralıklarıyla; birim eğimler sL ve sU. Kiriş sapması: P5-P95 aralığında eğrinin P5-P95 kirişinden en büyük uzaklığı, y'nin ağırlıklı standart sapmasına bölünmüş.
- Sınıflar (ilk taramayla aynı): q ≥ 0,05 DOĞRUSAL. İki kol anlamlı ve zıt işaretli: L > 0 ise TERS U, L < 0 ise U. Bir kol anlamlı, öteki kolun güven aralığı sıfırı içeriyor ve düz kolun birim eğimi anlamlı kolunkinin üçte birinden küçük: EŞİK/PLATO (alt kol ya da üst kol). Geri kalan: MONOTON EĞRİSEL.
- **Aday:** q < 0,05, sınıfı U, TERS U ya da EŞİK, ve kiriş sapması ≥ 0,05 SD.
- **Kırılma noktası:** Her aday için keşif setinde y ~ x + (x − c)₊ + karıştırıcılar modeli, c x'in ağırlıksız 10, 12,5, …, 90. yüzdeliklerinde denenerek ağırlıklı hata kareler toplamını en küçük yapan c seçilir.
- **Sıfır kalibrasyonu (karar dışı):** Her çift için, y'nin x'e doğrusal bağlı olduğu model (x doğrusal + bütün karıştırıcılar) keşif setinde kurulur; kalıntılar döngü içinde karıştırılıp tahmin edilen değerlere eklenerek yapay bir y üretilir ve bütün keşif aşaması bu yapay y ile tekrarlanır. Yapay verilerde çıkan aday sayısı, gerçek aday sayısının ne kadarının yöntemin kendi yanlış pozitiflerinden gelebileceğini gösterir.

## 8. Tekrar aşaması

- Tekrar setinde keşifte bulunan c sabit tutularak y ~ x + (x − c)₊ + karıştırıcılar modeli kurulur. b₁ kırılmanın altındaki eğim, b₁ + b₂ üstündeki eğim, b₂ eğim değişimidir; hepsi Taylor varyansıyla sınanır.
- Bütün adaylar üzerinden b₂'nin p değerine Holm düzeltmesi uygulanır (α = 0,05). Diğer koşullar nominal p < 0,05 ile sınanır.
- c tekrar setinde x'in 5.-95. yüzdelikleri dışında kalıyorsa çift "sınanamadı" sayılır.
- **TERS U / U:** b₂ Holm ile anlamlı ve keşifteki eğrilikle aynı yönde (TERS U'da b₂ < 0, U'da b₂ > 0), alt eğim keşifteki alt kolla aynı işarette anlamlı ve üst eğim zıt işarette anlamlı → TEKRARLANDI. b₂ Holm ile anlamlı ve doğru yönde ama kollardan biri anlamsız → KISMEN. Diğer → TEKRARLANMADI.
- **EŞİK (alt kol):** b₂ Holm ile anlamlı ve b₁'e zıt işaretli, b₁ keşifteki alt kolla aynı işarette anlamlı ve |b₁ + b₂| < |b₁| / 2 → TEKRARLANDI. b₂ ve b₁ koşulları tutuyor ama düzlük koşulu tutmuyor → KISMEN. Diğer → TEKRARLANMADI.
- **EŞİK (üst kol):** b₂ Holm ile anlamlı ve b₁ + b₂ ile aynı işarette, b₁ + b₂ keşifteki üst kolla aynı işarette anlamlı ve |b₁| < |b₁ + b₂| / 2 → TEKRARLANDI. Düzlük koşulu tutmuyorsa KISMEN. Diğer → TEKRARLANMADI.

## 9. Yöntem kayması sınaması (tekrarlananlar için, ön kayıtlı)

Bazı değişkenlerin ölçüm yöntemi döngüler arasında değişti (ör. folat 2007'de, bazı biyokimya testleri 2017'de). Farklı yöntem dönemleri x'in farklı bölgelerinde toplanırsa birleştirilmiş veride sahte bir eğrilik oluşabilir. Bu yüzden TEKRARLANDI ya da KISMEN çıkan her çiftte keşif ve tekrar, x ve y her döngü içinde ağırlıklı z-puanına çevrilerek (log dönüşümünden sonra) yinelenir. Bu sınamada sınıfı ya da tekrar kararı düşen çift "yöntem kayması şüphesi" diye işaretlenir. Ayrıca tekrar setinde b₂ her döngüde ayrı hesaplanır ve keşifle aynı işaretli döngü sayısı raporlanır.

## 10. Pozitif kontroller (önceden beklenen)

| Çift | Beklenen | Gerekçe |
|---|---|---|
| B12 → metilmalonik asit | EŞİK (alt kol), negatif | B12 düşükken MMA hızla yükselir, yeterli düzeyde düzleşir |
| serum folatı → homosistein | EŞİK (alt kol), negatif | Folat yeterli düzeye gelince homosistein platoya iner |
| 25(OH)D → PTH | EŞİK (alt kol), negatif | D vitamini yeterli düzeye gelince PTH baskılanması durur |
| C vitamini → ürik asit | TERS U | Ana projenin bulgusu |
| retinol → hemoglobin | EŞİK (alt kol), pozitif | İlk taramanın bulgusu (kısmen görülmüş veri) |

Bir kontrol, aday çıkıp beklenen sınıfta TEKRARLANDI kararı alırsa geçmiş sayılır. İlk üç kontrolden ikisi geçmezse tarama yönteminin duyarlılığı yetersiz sayılır ve bu sonuçta açıkça yazılır.

## 11. Yenilik değerlendirmesi

TEKRARLANDI çıkan her çift için PubMed'de iki otomatik sayım yapılır (E-utilities, tool=evrimsel_tip_tarama, e-posta yok): (1) x terimleri VE y terimleri; (2) bunlara ek olarak şekil terimleri (nonlinear, non-linear, threshold, plateau, U-shaped, J-shaped, inverted U, spline, curvilinear, dose-response, breakpoint, saturation). Şekil sayımı düşük olan ve etki büyüklüğü (kiriş sapması) yüksek olan çiftlerin başlıkları ve özetleri elle okunur. Bu okuma bir yenilik yargısıdır, analiz değildir. "Yeni" hükmü yalnız şekil literatürü bulunamayan, tanımsal ya da ders kitabı düzeyinde bilinen bir ilişki olmayan çiftlere verilir.

## 12. Raporlama

Bütün çiftlerin keşif sonuçları, sıfır kalibrasyonu, adayların tekrar sonuçları, yöntem kayması sınaması ve pozitif kontroller `SONUC_genis.md` ve `sonuc_genis/` klasöründe raporlanır. Olumsuz sonuçlar da yazılır. Ön kayıtta olmayan her analiz "sonradan" diye etiketlenir. Bulunan adaylar için ayrıntılı analiz yapılmaz; ayrı bir ön kayıt gerekir.
