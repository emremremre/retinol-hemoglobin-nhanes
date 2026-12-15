# Ön kayıt: Retinol → RDW eşiği iltihap ve demir durumuyla açıklanıyor mu?

Yazılma: 11.12.2026, analizden önce. Bu dosyanın SHA-256 özeti `HIPOTEZ_retinol_rdw_onkayit.sha256` dosyasına kaydedilir. Analiz kodu özet tutmazsa çalışmaz.

## Neden

Geniş şekil taramasında (ön kayıt `HIPOTEZ_genis_onkayit.md`, sonuç `SONUC_genis.md`) serum retinolü ile kırmızı hücre dağılım genişliği (RDW) arasında bir eşik şekli çıktı. Retinol düşük-normal aralıkta (5. yüzdelikten 25. yüzdeliğe) yükselirken RDW yaklaşık %2 düşüyor; kırılma noktası yaklaşık 41 µg/dL, üstünde eğri düz. Bu şekil, aynı veride bulunan retinol–hemoglobin eşiğiyle aynı bölgede ve aynı biyolojik yönde (kırmızı hücre yapımı). Taramada CRP, albümin ve demir durumu düzeltilmemişti. İltihap hem retinolü düşürür hem RDW'yi yükseltir; demir eksikliği RDW'nin en güçlü belirleyicisidir. Bu ön kayıt, şeklin bu iki açıklamayla ortadan kalkıp kalkmadığını ve daha önce hiç bakılmamış bir veri setinde (NHANES III) tekrarlanıp tekrarlanmadığını sınar.

## Daha önce bakılanlar

- Geniş taramada retinol → RDW, 1999-2000 ve 2003-2004 (keşif) ile 2001-2002, 2005-2006 ve 2017-2018 (tekrar) döngülerinde, CRP ve demir düzeltmesi olmadan görüldü: eşik (alt kol), keşifte q = 0,001, alt kol log RDW −0,021 (−0,031/−0,011), tekrarda menteşe testi Holm p = 2 × 10⁻⁴. Yani aşağıdaki K, T ve B setlerinin hepsi bu ilişki için görülmüş veridir; bu setlerde yapılan analiz yalnız "iltihap ya da demir açıklıyor mu" sorusunu yanıtlar, bağımsız doğrulama sayılmaz.
- Retinol–hemoglobin ilişkisi bütün setlerde (NHANES III dahil) ayrıntılı incelendi (`SONUC_retinol_hb.md`, `SONUC_retinol_hb_ek.md`).
- NHANES III'te yalnız şu kontrol yapıldı: 20 yaş ve üstünde RDW (RWP), transferrin doygunluğu (PXP) ve ferritin (FRP) için geçerli değer sayıları ve eksik kodları (RWP 88888, PXP ve FRP 8888). Retinol ile RDW'nin birlikte geçerli olduğu kişi sayısı 15.783. NHANES III'te retinol–RDW ilişkisine hiç bakılmadı.

## Veri

- **K 2003-2006** (2003-2004 ve 2005-2006), **T 2017-2018**, **B 1999-2002** (1999-2000 ve 2001-2002): retinol–hemoglobin analiziyle aynı dosyalar, ek olarak tam kan sayımı dosyalarından RDW (LBXRDW, %).
- **D3 NHANES III (1988-1994)**: ek analizdeki okuyucu (`veri_yukle_ret_ek.nhanes3`), ek olarak RWP (RDW, %) ve PXP (transferrin doygunluğu, %).
- Örneklem: 20 yaş ve üstü, gebe olmayan, MEC ağırlığı pozitif, retinol, RDW ve temel karıştırıcıları eksiksiz olan yetişkinler. Ağırlık birleştirilen döngü sayısına bölünür. Varyans Taylor doğrusallaştırmasıyla (strata, PSU), serbestlik derecesi PSU − strata, güven aralıkları t dağılımıyla.

## Model

- **Sonuç:** log RDW (geniş taramadaki log kuralıyla aynı). Etkiler log birimiyle verilir; okumayı kolaylaştırmak için yaklaşık yüzde fark olarak da yazılır.
- **Maruziyet:** retinol (µg/dL), 5 düğümlü kısıtlı kübik spline (5, 27,5, 50, 72,5, 95. yüzdelikler).
- **M0 (taban):** yaş (RCS4), cinsiyet, etnik köken, gelir/yoksulluk oranı, BMI (RCS4), log kotinin ve sigara göstergesi, eGFR (RCS4), döngü göstergeleri. Retinol–hemoglobin analizindeki taban modelle aynı.
- **M1 (birincil):** M0 + log CRP (RCS4). NHANES III'te CRP tespit sınırı (2,1 mg/L) yüzünden sürekli alınamaz; orada ek analizdeki gibi üç kategori kullanılır: tespit sınırı altı (referans), sınırın üstü ile 10 mg/L arası, 10 mg/L ve üstü.
- **M2:** M1 + lökosit, alkol (g/gün ve alkol içiyor göstergesi), albümin, log GGT.
- **S1:** M1, yalnız CRP ≤ 5 mg/L (NHANES III'te CRP tespit sınırı altı).
- **S2:** M1, yalnız eGFR ≥ 60.
- **DEMİR:** M1 + transferrin doygunluğu (RCS4, 5/35/65/95). Transferrin doygunluğu olmayan kişiler bu modelden çıkar; küçülme aynı örneklemdeki M0'a göre hesaplanır. Not: A vitamini demir kullanımını etkilediği için demir durumu bir karıştırıcı değil aracı da olabilir. Bu modelde küçülme "demir açıklıyor" ile "retinol demir üzerinden etkiliyor" ayrımını yapamaz.
- **S3 (rapor, karar yok):** M1, yalnız anemisi olmayanlar (Hb kadında ≥ 12, erkekte ≥ 13 g/dL).

## Ölçüler

- Alt kol L = f(P25) − f(P5), üst kol U = f(P95) − f(P75), retinolün ilgili setteki yüzdelikleri, log RDW biriminde, %95 GA.
- Doğrusal olmama: retinol spline'ının doğrusal olmayan terimleri için düzeltilmiş Wald F.
- Sınıf: ilk taramadaki kural (`sekil.sinif`), p < 0,05.
- Küçülme = 1 − L / L_M0, L_M0 aynı örneklemde taban modelin alt kolu.

## Durum kuralı (her set × model)

- **EŞİK KALIR:** sınıf "EŞİK/PLATO (alt kol)", L < 0 ve küçülme < %50.
- **ZAYIFLADI:** EŞİK KALIR değil ama L'nin GA'sı tamamen sıfırın altında.
- **AÇIKLANDI:** ikisi de değil.

## Kararlar

1. **Birincil (iltihap):** K ve T setlerinde M1 ikisi de EŞİK KALIR → "iltihapla açıklanmıyor"; ikisi de AÇIKLANDI → "iltihapla açıklanıyor"; diğer durumlar → "kısmen".
2. **Bağımsız doğrulama:** D3 NHANES III'te M1 EŞİK KALIR → "bağımsız sette doğrulandı"; ZAYIFLADI → "yön tutarlı"; AÇIKLANDI → "doğrulanmadı".
3. **Demir:** DEMİR modeli, transferrin doygunluğu olan setlerin en az yarısında AÇIKLANDI ise → "demir durumuyla açıklanıyor ya da demir üzerinden işliyor". Aksi halde → "demir durumundan bağımsız".
4. **Makaleye girme koşulu:** Birincil karar "iltihapla açıklanmıyor" ve bağımsız doğrulama "bağımsız sette doğrulandı" ise retinol → RDW, retinol–hemoglobin makalesine ikincil bulgu olarak eklenebilir. Metinde geniş taramada bulunduğu ve bu ön kaydın bulunmasından sonra yazıldığı açıkça belirtilir. Koşul tutmazsa bulgu makalede en çok bir cümleyle, olumsuz sonuç olarak geçer. Son karar Emre'nindir.

## Raporlama

Bütün set × model sonuçları (geçen ve geçmeyen) `sonuc/retinol_rdw.csv` dosyasına ve `SONUC_retinol_rdw.md` raporuna yazılır. Bu ön kayıtta olmayan her analiz "sonradan" diye işaretlenir.
