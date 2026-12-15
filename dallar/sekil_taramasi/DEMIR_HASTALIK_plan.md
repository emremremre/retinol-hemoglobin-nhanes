# Plan: retinol–hemoglobin ilişkisi demir durumu ve genel hastalıkla birlikte açıklanıyor mu?

Yazılma: 15.12.2026. Bu dosya ve kod, gerçek analizden önce SHA-256 ile mühürlenir (`DEMIR_HASTALIK_plan.sha256`) ve sonra değiştirilmez.

## Bu planın sınırı

Bu bir **sağlamlık kontrolüdür, yeni bir doğrulama testi değildir.** Dört veride de alt kol önceden biliniyor (+0,44, +0,32, +0,36, +0,38 g/dL). Plan herkese açık bir yere kaydedilmedi; yalnız burada mühürlendi. Makalede de böyle yazılacak.

Plan yazılmadan önce bilinenler:
- CRP düzeltmesi alt kolu %3-13 küçültüyor.
- Albümin tek başına %19-28 küçültüyor.
- Transferrin doygunluğu (doğrusal) %9-19 küçültüyor.
- Transferrin doygunluğu %16 ve üstünde olanlarda alt kol yaklaşık yarıya iniyor; 1999-2002 ve NHANES III'te sıfırdan farklı, öteki ikisinde değil.
- Hastalık göstergeleri (kişinin sağlık değerlendirmesi, hastane yatışı, kronik hastalıklar, kilo kaybı) bu ilişkide hiç denenmedi. Ferritin yalnız NHANES III'te bir sınırlama olarak kullanıldı. Demir, albümin ve hastalık **birlikte** hiç denenmedi. Bu planın doldurduğu boşluk bu.

Plan yazılırken bakılanlar: yeni değişkenlerin kodları, eksikleri ve retinol gruplarına göre dağılımı (`demir_hastalik_ornek.txt`). Bu adımda hemoglobin ve RDW değerleri silindi. Kod uydurma hemoglobinle sınandı (`demir_hastalik_sahte.txt`).

## Soru

Olası itiraz: retinolü düşük olanlar daha çok demir eksikliği yaşıyor, daha hasta ve daha kötü besleniyor; hemoglobinleri bu yüzden düşük. Doğruysa demir, albümin ve hastalık ölçümleri modele birlikte girince alt kol büyük ölçüde kaybolmalı; sağlıklı ve demiri yeterli kişilerde görülmemeli.

## Veri

- **Birleşik tahmin:** 2017-2018, 1999-2002 ve NHANES III. Bu üçünde transferrin doygunluğu ve ferritin bütün yetişkinlerde ölçülmüş.
- **2003-2006:** demir yalnız 20-59 yaş kadınlarda ölçüldüğü için birleşik tahmine ve karara girmez. Bu sette yalnız albümin ve hastalık düzeltmesi yapılır ve ayrıca raporlanır.
- Örneklem kuralları makaledeki birincil modelle aynı. Yeni değişkenlerden biri eksikse kişi çıkarılır; bütün modeller aynı kişilerde kurulur.

## Modeller

Ölçü makaledekiyle aynı: L = f(P25) − f(P5), hemoglobin, g/dL. Retinol noktaları (P5, P25, P75, P95) her setin tam örnekleminden alınır ve bütün modellerde aynı tutulur.

- **M1:** makaledeki birincil model (CRP düzeltmeli), aynı kişilerde yeniden kurulur.
- **TAM (birincil):** M1 + transferrin doygunluğu (4 düğümlü spline) + log ferritin (4 düğümlü spline) + albümin + log akyuvar + kişinin sağlık değerlendirmesi (5 basamak) + son bir yılda hastane yatışı + diyabet, kalp hastalığı, inme, kanser (yalnız deri kanseri hariç), süregen akciğer hastalığı, karaciğer hastalığı (NHANES III'te sorulmamış) + en yüksek kiloya göre kayıp (%5-10, %10-20, %20 ve üstü).
- **R (ikincil):** M1; yalnız sağlıklı ve demiri yeterli olanlar. Sağlığı iyi ve üstü, yukarıdaki hastalıkların hiçbiri yok, hastane yatışı yok, albümin ≥ 3,5 g/dL, CRP ≤ 10 mg/L, kilo kaybı < %10, eGFR ≥ 60, transferrin doygunluğu ≥ %16, ferritin ≥ 30 ng/mL.
- **Ayrıştırma (bilgi için):** yalnız demir; yalnız albümin; yalnız hastalık ve akyuvar.

Üç setin sonucu, M1'in ters varyans ağırlıklarıyla birleştirilir; aynı ağırlıklar öteki modellere de uygulanır. R kendi ağırlıklarıyla birleştirilir.

## Karar kuralı (birleşik alt kol)

Küçülme = 1 − TAM / M1.

| Karar | Koşul | Makaleye etkisi |
|---|---|---|
| KALIYOR | TAM'ın %95 alt sınırı > 0 ve küçülme < %50 | Sağlamlık kontrolü olarak eklenir |
| KISMEN | Koşullardan yalnız biri sağlanıyor | Özete ve sonuca girer: ilişkinin büyük bölümü demir, protein ve hastalık durumuyla paylaşılıyor |
| AÇIKLANIYOR | Alt sınır ≤ 0 ve küçülme ≥ %50 | Ana mesaj değişir: ilişki büyük olasılıkla demir ve hastalık durumunun izi |

İkincil karar (R): alt sınır > 0 ise "sağlıklı ve demiri yeterli olanlarda da var"; değilse ve tahmin M1'in yarısından büyükse "yön aynı, kesin değil"; ikisi de değilse "görülmüyor".

Ayrıca her modelde raporlanır, karara girmez: üst kol U, doğrusallıktan sapma testi, alt ve üst kol eğimlerinin farkı (S), RDW için aynı modeller, 2003-2006.

## Uydurma veriyle sınama

Retinolün etkisi yokken karar 30 denemede 27 kez "AÇIKLANIYOR", 3 kez "KISMEN" çıktı, hiç "KALIYOR" çıkmadı. Gerçek etki olup karıştırıcı olmayınca 30'da 30 "KALIYOR". Gerçek etki ile güçlü karıştırıcı birlikteyken çoğunlukla "KISMEN". R tahmininin standart sapması 0,08-0,09 g/dL; yani gerçek etki 0,17 g/dL'den küçükse R bunu çoğu kez sıfırdan ayıramaz.

## Önceden kabul edilen sınırlar

- A vitamini demirin depolardan salınmasını etkilediği için demir ölçümleri nedensel yolun üstünde olabilir. Bu durumda TAM modeli fazla düzeltir. "KALIYOR" güçlü, "AÇIKLANIYOR" ise iki anlamlıdır: demir karıştırıcı ya da aracı olabilir; kesitsel veri bunları ayırmaz.
- Albümin hem beslenmeyi hem iltihabı hem kanın sulanmasını yansıtır; onun için de fazla düzeltme olabilir.
- Hastalık soruları kişinin beyanı. Yalnız ölçülmüş olanlar sınanıyor.
