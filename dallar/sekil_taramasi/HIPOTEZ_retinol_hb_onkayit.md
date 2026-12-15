# Ön kayıt: Retinol–hemoglobin eşiği iltihapla açıklanıyor mu? (NHANES)

Yazılma: 11.12.2026. Emre'nin kararıyla, şekil taramasında (`SONUC.md`) tekrarlanan tek adayın ayrıntılı analizi. Bu dosya aşağıdaki düzeltilmiş modellerin hiçbiri çalıştırılmadan ve 1999-2002 verisinde retinol ile hemoglobin arasındaki ilişkiye bakılmadan önce yazıldı. SHA-256 özeti analizden önce `HIPOTEZ_retinol_hb_onkayit.sha256` dosyasına kaydedilecek, dosya sonradan değiştirilmeyecek. Ön kayıtta olmayan her analiz "sonradan" diye etiketlenir.

## Arka plan ve bildiklerim

Şekil taramasında, 20 yaş üstü ABD'li yetişkinlerde serum retinol (A vitamini) ile hemoglobin arasında eşik biçiminde bir ilişki bulundu. Hemoglobin, retinolün 5. yüzdeliğinden 25. yüzdeliğine kadar yükseliyor (keşifte 35→48 µg/dL arası +0,48 g/dL, %95 GA +0,34/+0,61), üstünde düzleşiyor (P75→P95 arası −0,03 g/dL). Aynı şekil 2017-2018'de tekrarlandı (+0,37 g/dL, GA +0,16/+0,57). Bu bölge A vitamini eksikliği sınırının (20 µg/dL) çok üstünde.

Bu iki sonucu biliyorum. Aynı taramada retinol ile CRP arasında da aynı bölgede eşik çıktı: CRP retinolün düşük ucunda keskin biçimde yüksek. Bu analizde kullanılacak düzeltilmiş modelleri hiç çalıştırmadım. 1999-2002 verisinde retinol ile hemoglobin arasındaki ilişkiye bakmadım. Envanterde (`envanter_retinol.txt`) yalnız tek değişkenli dağılımlara ve örneklem sayılarına baktım.

## Hipotezler

- **H-iltihap (alternatif açıklama):** Eşik iltihabın izidir. İltihap hem retinolü (negatif akut faz yanıtı) hem hemoglobini (iltihap kansızlığı) düşürür. Öngörü: CRP için esnek düzeltme yapılınca alt kol en az yarı yarıya küçülür ya da kaybolur.
- **H-retinol (aday):** Eşik iltihaptan bağımsızdır. Öngörü: CRP düzeltmesinden sonra alt kol anlamlı kalır, en fazla yarısını kaybeder, şekil eşik olarak kalır. Daha önce hiç bakılmamış 1999-2002 verisinde de aynı şekil görülür.
- İkincil alternatifler: alkol ve karaciğer hastalığı (GGT), protein durumu ve kan sulanması (albümin; plazma hacmi artınca hem retinol hem hemoglobin yoğunluğu düşer), iltihabın başka bir göstergesi (lökosit).

## Veri setleri

- **K (keşif):** NHANES 2003-2004 + 2005-2006. Ağırlık WTMEC2YR/2. df = 30.
- **T (tekrar):** NHANES 2017-2018. Ağırlık WTMEC2YR. df = 15.
- **B (bağımsız, ilk kez bakılacak):** NHANES 1999-2000 + 2001-2002. Ağırlık WTMEC4YR (NCHS'nin bu iki döngü için önerdiği ağırlık; bölme yok). 1999-2000 kreatinini NCHS önerisiyle kalibre edilir: 1,013 × Scr + 0,147. df = 57 PSU − 28 tabaka = 29.

## Dahil etme

Şekil taramasıyla aynı: 20 yaş ve üstü, gebe olmayan, ağırlık > 0, retinol ve hemoglobin ölçülmüş, temel karıştırıcılar eksiksiz. Her model, eksik değişkenleri olan kişiler çıkarılmış kendi örnekleminde çalışır. Karşılaştırma yapılan taban model (M0) her zaman aynı örneklemde yeniden kestirilir.

Envanterdeki örneklemler: K 7.783 (CRP tam), T 4.156, B 7.109. M2 (alkol eksikliği yüzünden) K 7.454, T 3.860, B 6.880.

## Modeller

Sonuç hemoglobin (g/dL, ham). Retinol ham ölçekte, 5 düğümlü kısıtlı kübik spline (düğümler örneklemin 5, 27,5, 50, 72,5, 95. yüzdelikleri).

- **M0 (taban, taramadaki model):** RCS5(retinol) + RCS4(yaş) + kadın + etnik köken (4 gösterge) + gelir/yoksulluk oranı + RCS4(BMI) + log kotinin + sigara göstergesi (kotinin ≥ 3 ng/mL) + RCS4(eGFR) + döngü.
- **M1 (birincil):** M0 + RCS4(log CRP). CRP mg/L; 1999-2006'da standart, 2017-2018'de yüksek duyarlıklı ölçüm.
- **M2 (genişletilmiş):** M1 + lökosit (doğrusal) + alkol (g/gün, doğrusal) + alkol içme göstergesi (> 0 g/gün) + albümin (doğrusal) + log GGT.
- **S1 (duyarlılık):** M1, yalnız CRP ≤ 5 mg/L olanlarda (BRINDA'daki iltihapsız referans grubu).
- **S2 (duyarlılık):** M1, yalnız eGFR ≥ 60 olanlarda.
- **Mekanizma (açıklayıcı, karar kuralına girmez):** M1 + transferrin doygunluğu (doğrusal), yalnız T ve B'de. K'de transferrin doygunluğu yalnız 12-49 yaş kadın alt örnekleminde ölçüldü, bu yüzden K'de yapılmaz. Bu model, eşiğin demir taşınması üzerinden işleyip işlemediğine dair ipucu verir. Demir yolu A vitamininin bilinen etki yollarından biri olduğundan aracı (mediator) olabilir; bu yüzden karar kuralına girmez.

Varyans, şekil taramasıyla aynı: SDMVSTRA/SDMVPSU ile Taylor doğrusallaştırması, df = PSU − tabaka, t dağılımı (`sekil.py`, `analiz.py`).

## Ölçütler

Her (model, set) için:
- Doğrusallıktan sapma: spline'ın 3 doğrusal olmayan katsayısına düzeltilmiş Wald F testi, p.
- Alt kol L = f(P25) − f(P5), üst kol U = f(P95) − f(P75), %95 GA; birim eğimler sL, sU.
- **Küçülme** a = 1 − L_model / L_M0, M0 aynı örneklemde.
- Sınıf, şekil taramasındaki kurallarla (q yerine bu p ile).

Her (model, set) için durum:
- **EŞİK KALIR:** p < 0,05, sınıf "EŞİK/PLATO (alt kol)" (L > 0 ve GA sıfırı dışlıyor, U'nun GA'sı sıfırı içeriyor, |sU| < |sL|/3) VE küçülme a < 0,5.
- **ZAYIFLADI:** EŞİK KALIR değil, ama L > 0 ve GA sıfırı dışlıyor.
- **AÇIKLANDI:** L'nin GA'sı sıfırı içeriyor ya da L ≤ 0.

## Karar kuralı (önceden)

**Birincil (M1):**
- **İLTİHAPLA AÇIKLANMIYOR:** M1, K'de ve T'de EŞİK KALIR.
- **İLTİHAPLA AÇIKLANIYOR:** M1, K'de ve T'de AÇIKLANDI.
- **KISMEN:** diğer durumlar.

**Bağımsız doğrulama (B):** M0 ve M1 B'de raporlanır. M1 B'de EŞİK KALIR ise "bağımsız sette doğrulandı"; ZAYIFLADI ise "yön tutarlı"; AÇIKLANDI ise "doğrulanmadı".

**Yayın adayı sayılması için hepsi gerekir:** (1) birincil karar İLTİHAPLA AÇIKLANMIYOR; (2) B'de M1 ile EŞİK KALIR; (3) M2 ve S1, K'de ve B'de AÇIKLANDI değil. Bunlardan biri tutmazsa bulgu yayın adayı sayılmaz; "iltihap, kronik hastalık ya da kan sulanması ile açıklanabilen bir ilişki" olarak olumsuz sonuç yazılır.

Sonuç ne çıkarsa çıksın literatür değerlendirmesi değişmez: A vitamini eksikliği ile kansızlık arasındaki bağ biliniyor. Yenilik ancak normal aralıktaki eşik şeklinde olabilir.

## Bilinen sınırlar

- Kesitsel veri; neden-sonuç kanıtlamaz. Ters yön de mümkün (ör. kansızlığa yol açan kronik hastalık retinolü de düşürür).
- İltihap yalnız CRP ve lökositle ölçülüyor. İkinci akut faz proteini (AGP) bu döngülerde yok ya da yalnız küçük bir alt örneklemde.
- Retinol bağlayıcı protein (RBP4) ölçülmedi. Karaciğer A vitamini depoları bilinmiyor.
- Demir durumu (ferritin) keşif setinde yalnız genç kadınlarda var; demir eksikliği karıştırıcısı tam düzeltilemiyor.
- Diyet alkolü tek günlük kayıttan geliyor ve gürültülü.
