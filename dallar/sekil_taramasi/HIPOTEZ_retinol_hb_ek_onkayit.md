# Ek ön kayıt: Retinol–hemoglobin eşiği takviye kullanımıyla açıklanıyor mu, alt gruplarda ve NHANES III'te görülüyor mu?

Yazılma: 11.12.2026, 23:01 (+03:00). Bu dosya, `HIPOTEZ_retinol_hb_onkayit.md` ön kaydının (SHA-256 1ad64dfa…a456da2) devamıdır. Aşağıdaki modellerin hiçbiri çalıştırılmadan, takviye kullanımı ya da alt gruplar içinde retinol ile hemoglobin arasındaki ilişkiye bakılmadan ve NHANES III'te (1988-1994) retinol ile hemoglobin arasındaki ilişkiye hiç bakılmadan önce yazıldı. SHA-256 özeti analizden önce `HIPOTEZ_retinol_hb_ek_onkayit.sha256` dosyasına kaydedilecek ve dosya sonradan değiştirilmeyecek. Ön kayıtta olmayan her analiz sonuç dosyasında "sonradan" diye etiketlenir.

## Şu ana kadar bildiklerim

İlk ön kayıtlı analizin sonuçları (`SONUC_retinol_hb.md`) biliniyor. Hemoglobin, retinolün 5. ile 25. yüzdeliği arasında yükseliyor, üstünde düzleşiyor. CRP ile esnek düzeltmeden sonra (M1) alt kol K'de +0,44 g/dL (%95 GA +0,30/+0,58), T'de +0,32 (+0,10/+0,53), B'de +0,36 (+0,26/+0,45). Lökosit, alkol, albümin ve GGT eklenince (M2) alt kol %27-40 küçüldü; sonradan yapılan ayrıştırmada bu küçülmenin büyük kısmı albüminden geliyordu.

Bu ek analizde kullanılacak takviye değişkenleri ile retinol ya da hemoglobin arasındaki hiçbir ilişkiye bakmadım. Alt gruplarda retinol–hemoglobin ilişkisine bakmadım. NHANES III verisini daha önce yalnız ana oturum C vitamini–ürik asit doğrulaması için kullandı; bu dosyayı yazan ben NHANES III'te retinol ile hemoglobin arasındaki ilişkiye bakmadım. Envanterde (`envanter_retinol_ek.txt`) yalnız tek değişkenli dağılımlara, eksikliklere ve örneklem sayılarına baktım.

## Hipotezler

- **H-takviye (alternatif açıklama):** Eşik, takviye kullanımının izidir. Takviye kullananların hem retinolü daha yüksek olabilir (A vitamini içeren multivitaminler) hem de hemoglobini (demir içeren multivitaminler, genel olarak daha sağlıklı yaşam). Bu durumda düşük retinollü grupta takviye kullanmayanlar birikir ve hemoglobin farkı takviyeden gelir. Öngörü: takviye kullanımı modele eklenince alt kol en az yarı yarıya küçülür ya da kaybolur; takviye kullanmayanlarda eşik görülmez.
- **H-alt grup (değiştirici):** Eşik yalnız bir alt gruba aittir. En olası aday doğurganlık çağındaki kadınlardır; bu grupta hem retinol hem hemoglobin daha düşüktür ve demir eksikliği yaygındır. Öngörü: eşik kadınlarda ya da 20-49 yaşta var, erkeklerde ya da 50 yaş üstünde yok, ve iki grubun alt kolu arasındaki fark anlamlı.
- **H-retinol (aday):** Eşik takviyeden bağımsızdır, cinsiyet ve yaş gruplarında aynı yönde görülür ve dördüncü bağımsız sette (NHANES III, 1988-1994) de vardır.

## Veri setleri

- **K, T, B:** ilk ön kayıttakiyle aynı (K = 2003-2006, ağırlık WTMEC2YR/2; T = 2017-2018, WTMEC2YR; B = 1999-2002, WTMEC4YR).
- **D3 (dördüncü bağımsız set, yeni):** NHANES III, 1988-1994, iki faz birlikte. Ağırlık WTPFEX6 (MEC muayene ağırlığı, altı yıllık; bölme yok). Varyans SDPSTRA6 / SDPPSU6 ile Taylor doğrusallaştırması, df = 98 PSU − 49 tabaka = 49, t dağılımı. Dosyalar ana projenin `veri/nhanes3/` klasöründen yalnız okunur; ayrıştırma ana projenin `kod/nhanes3_oku.py` okuyucusuyla yapılır (değiştirilmez).

## Değişkenler

**Takviye (K, T, B):**
- `tak_any`: son 30 günde herhangi bir besin takviyesi kullandı mı (DSD010: 1 → 1, 2 → 0, reddetti/bilmiyor → eksik). Dosyalar: 1999-2000 DSQFILE1, 2001-2002 DSQ1_B, 2003-2006 DSQ1_C ve DSQ1_D, 2017-2018 DSQTOT_J.
- `tak_A`: kullandığı takviyelerden en az biri A vitamini ya da karotenoid içeriyor mu. Kişinin ürün kayıtları (DSQFILE2, DSQ2_B, DSQ2_C, DSQ2_D, DSQIDS_J) NHANES takviye veritabanına (DSPI ürün, DSII içerik) bağlanır; içerik adında "VITAMIN A", "CAROT" ya da "RETIN" geçen ürün A içeren sayılır. Takviye kullanmayan → 0. Kullanan ve en az bir ürünü A içeren → 1. Kullanan, hiçbir eşleşen ürünü A içermeyen, ama en az bir ürünü veritabanında eşleşmeyen → eksik.

**NHANES III (D3):**
- Retinol: VAP (serum A vitamini, µg/dL; 888 eksik). Hemoglobin: HGP (g/dL; 88888 eksik).
- Yaş HSAGEIR, cinsiyet HSSEX, gebelik MAPF12R (1 = gebe; dışlanır), gelir/yoksulluk oranı DMPPIR (888888 eksik), BMI BMPBMI (8888 eksik), kotinin COP (ng/mL; 8888 ve 88888 eksik).
- Etnik köken DMARETHN, sürekli NHANES kodlarının anlamına eşlenir: Hispanik olmayan beyaz (referans), Hispanik olmayan siyah, Meksika kökenli, diğer. NHANES III'te "diğer Hispanik" ayrı bir grup olmadığı için bu gösterge düşer.
- Kreatinin CEP (8888 eksik), ana projenin NHANES III analizindeki kalibrasyonla: 0,960 × CEP − 0,184 (Selvin ve ark. 2007). eGFR CKD-EPI 2021, ırk terimi yok.
- CRP: NHANES III'te düşük duyarlıklı ölçüm. Envantere göre örneklemin %66'sı tespit sınırının altında (0,21 mg/dL kodu). Bu yüzden RCS4(log CRP) yapılamaz; CRP üç kategoriyle girer: tespit sınırı altı (< 2,2 mg/L, referans), 2,2-9,9 mg/L, ≥ 10 mg/L.
- Takviye: HAX1A ("son bir ayda vitamin/mineral aldı mı", 1 evet, 2 hayır, 8/9 eksik). A içeren takviye bilgisi bu analizde kullanılmaz.
- M2-III için: lökosit WCP, albümin AMP, alkol DRPNALCO (bir günlük diyet, g/gün). GGT (GGPSI) envantere göre M1 örnekleminin %21'inde eksik ve ilk analizdeki ayrıştırmada katkısı sıfıra yakındı; bu yüzden M2-III'e girmez.
- Faz göstergesi (faz 2), sürekli döngülerdeki döngü göstergesinin karşılığı olarak modele girer.

## Dahil etme

İlk ön kayıtla aynı: 20 yaş ve üstü, gebe olmayan, ağırlık > 0, retinol ve hemoglobin ölçülmüş, temel karıştırıcılar eksiksiz, retinol > 0, CRP ölçülmüş. Her model kendi örnekleminde çalışır (takviye modelinde takviye değişkeni eksik olanlar çıkar). Karşılaştırma için M0 her zaman aynı örneklemde yeniden kestirilir.

Envanterdeki örneklemler (M1): K 7.783, T 4.156, B 7.109, D3 13.478. Takviye kullanmayan: K 3.864, T 1.801, B 3.632. Alt gruplar K'de 3.786-3.997, T'de 1.861-2.295, B'de 3.386-3.723 kişi; her alt grupta bütün PSU ve tabakalar temsil ediliyor.

## Modeller

Sonuç hemoglobin (g/dL). Retinol ham ölçekte, RCS5 (düğümler o örneklemin ağırlıksız 5, 27,5, 50, 72,5, 95. yüzdelikleri). M0 ve M1 ilk ön kayıttaki tanımlardır.

**(a) Takviye, K, T ve B'de:**
- **TAK1 (birincil):** M1 + `tak_any`.
- **TAK2 (ikincil):** M1 + `tak_A`.
- **TAK0 (ikincil):** M1, yalnız takviye kullanmayanlarda (`tak_any` = 0).

**(b) Alt gruplar, K, T ve B'de:** M1 ayrı ayrı erkeklerde, kadınlarda, 20-49 yaşta ve 50 yaş ve üstünde. Her alt grupta düğümler ve yüzdelikler o alt grubun kendi dağılımından alınır. Cinsiyet alt grubunda cinsiyet terimi sabit olduğu için düşer.

**Heterojenlik testi:** Tam M1 örnekleminde, M1'e grup göstergesi (cinsiyet için zaten modelde; yaş grubu için "50 ve üstü" göstergesi eklenir) ve grup × retinol spline etkileşimi (4 terim, tam örneklemin düğümleriyle) eklenir. İki grubun alt kolu arasındaki fark, tam örneklemin P5 ve P25'i arasında, etkileşim terimlerinin doğrusal birleşimi olarak t testiyle sınanır (kadın − erkek; 50+ − 20-49).

**(c) NHANES III (D3):**
- **M0-III:** RCS5(retinol) + RCS4(yaş) + kadın + etnik köken + gelir/yoksulluk oranı + RCS4(BMI) + log kotinin + sigara göstergesi (kotinin ≥ 3) + RCS4(eGFR) + faz 2 göstergesi. Kısacası M0'ın aynısı.
- **M1-III (birincil):** M0-III + CRP kategorileri (2 gösterge).
- **S1-III (ikincil):** M1-III, yalnız CRP tespit sınırı altında olanlarda (< 2,2 mg/L; S1'deki ≤ 5 mg/L sınırından daha sıkı).
- **TAK1-III (ikincil):** M1-III + HAX1A göstergesi.
- **M2-III (ikincil):** M1-III + lökosit + alkol + alkol içme göstergesi (> 0) + albümin.
- **Alt gruplar (ikincil):** M1-III erkek, kadın, 20-49, 50+.

## Ölçütler ve durum

İlk ön kayıtla aynı. Her (model, set, alt grup) için: 3 doğrusal olmayan spline katsayısına düzeltilmiş Wald F testi (p), L = f(P25) − f(P5), U = f(P95) − f(P75), %95 GA, birim eğimler, küçülme a = 1 − L_model / L_M0 (aynı örneklemde M0).

- **EŞİK KALIR:** p < 0,05, sınıf "EŞİK/PLATO (alt kol)" ve a < 0,5.
- **ZAYIFLADI:** EŞİK KALIR değil, ama L > 0 ve GA sıfırı dışlıyor.
- **AÇIKLANDI:** L'nin GA'sı sıfırı içeriyor ya da L ≤ 0.

Alt gruplarda örneklem yarıya indiği için doğrusallıktan sapma testinin gücü düşer. Bu nedenle alt grup kararında asıl ölçüt alt kolun yönü ve güven aralığıdır; EŞİK KALIR ile ZAYIFLADI arasındaki fark alt gruplarda karar değiştirmez.

## Karar kuralları (önceden)

**(a) Takviye, birincil (TAK1, K ve T):**
- **TAKVİYEYLE AÇIKLANMIYOR:** TAK1, K'de ve T'de EŞİK KALIR.
- **TAKVİYEYLE AÇIKLANIYOR:** TAK1, K'de ve T'de AÇIKLANDI.
- **KISMEN:** diğer durumlar.
B'de TAK1 bağımsız kontrol olarak raporlanır. TAK2 ve TAK0 aynı kurallarla raporlanır ama birincil kararı değiştirmez. TAK0 iki büyük sette (K ve B) AÇIKLANDI çıkarsa, bu birincil karardan bağımsız olarak "takviye kullanmayanlarda görülmüyor" diye ayrıca yazılır.

**(b) Alt gruplar (M1, K ve B; T raporlanır):**
- **TUTARLI:** dört alt grubun hepsinde, K'de ve B'de, durum AÇIKLANDI değil (L > 0 ve GA sıfırı dışlıyor).
- **BİR ALT GRUBA SINIRLI:** en az bir alt grupta durum hem K'de hem B'de AÇIKLANDI.
- **BELİRSİZ:** diğer durumlar.
- Heterojenlik: alt kol farkının p değeri hem K'de hem B'de < 0,05 ise "ETKİ DEĞİŞTİRİCİ VAR" (hangi grup lehine olduğu yazılır), aksi halde "anlamlı fark yok".

**(c) NHANES III (M1-III):**
- EŞİK KALIR → "dördüncü bağımsız sette doğrulandı".
- ZAYIFLADI → "yön tutarlı, eşik biçimi doğrulanamadı".
- AÇIKLANDI → "doğrulanmadı".
M0-III, S1-III, TAK1-III, M2-III ve alt gruplar aynı kurallarla raporlanır, kararı değiştirmez.

**Genel:** İlk ön kayıtta "yayın adayı ölçütleri tuttu" kararı verildi. Bu ek analizden sonra bulgu ancak (1) takviye kararı TAKVİYEYLE AÇIKLANIYOR değilse, (2) alt grup kararı BİR ALT GRUBA SINIRLI değilse ve (3) NHANES III kararı "doğrulanmadı" değilse yayın adayı olarak kalır. (2) tutmazsa bulgu "yalnız şu alt grupta görülen bir ilişki" olarak yeniden tanımlanır; (1) ya da (3) tutmazsa yayın adayı olmaktan çıkar ve olumsuz sonuç olarak yazılır.

## Çoklu karşılaştırma

Karar yalnız yukarıdaki birincil sınamalara dayanır. İkincil modeller ve alt gruplar tanımlayıcıdır; düzeltme yapılmaz, sonuç dosyasında bu açıkça yazılır.

## Bilinen sınırlar

- Takviye bilgisi son 30 güne aittir; uzun süreli kullanım ya da geçmişte bırakılan kullanım bilinmiyor. A vitamini dozu hesaplanmaz, yalnız var/yok.
- NHANES III'te CRP düşük duyarlıklıdır; iltihap düzeltmesi sürekli döngülerdekinden kabadır. Kalan iltihap karıştırıcılığı NHANES III'te daha fazla olabilir; S1-III bunun için var.
- NHANES III'te retinol tam sayı olarak raporlanır (µg/dL); düğümler ve yüzdelikler buna göre hesaplanır.
- Alt grup analizi alt örneklem üzerinde yapılır (bütün PSU ve tabakalar temsil edildiği için alan (domain) tahmininden farkı ihmal edilebilir düzeydedir).
- Kesitsel veri; neden-sonuç kanıtlamaz.
