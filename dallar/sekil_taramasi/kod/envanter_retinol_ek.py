"""Ek ön kayıttan önce envanter: takviye değişkenleri, alt grup örneklemleri, NHANES III değişkenleri.
Retinol ile hemoglobin arasındaki hiçbir ilişkiye bakılmaz (yalnız sayılar, eksiklik ve dağılımlar).
Kullanım: python -I envanter_retinol_ek.py > ../envanter_retinol_ek.txt
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402
import veri_yukle_ret_ek as E  # noqa: E402
import analiz_retinol_hb as H  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")


def agirlikli_pay(d, s):
    m = d[s].notna()
    return float(np.average(d.loc[m, s], weights=d.loc[m, "w"])) if m.any() else np.nan


def psu_say(d):
    return d.groupby(["strata", "psu"]).ngroups, d.strata.nunique()


print("Takviye eşleştirme: DSPI/DSII (NHANES takviye veritabanı). A içeren = içerik adında VITAMIN A / CAROT / RETIN.")
ic = E.a_icerik()
print(f"  veritabanı ürünü {len(ic)}, A/karotenoid içeren {int(ic.a.sum())}")

for set_adi, (kodlar, n) in H.SETLER.items():
    ham = E.yukle(kodlar)
    d = H.orneklem(ham, n, "M1")
    print(f"\n=== {set_adi}: M1 örneklemi n={len(d)}")
    print(f"  DSD010 dağılımı (ham, bu örneklemde): {d.merge(ham[['SEQN']], on='SEQN').shape[0]} satır")
    print(f"  tak_any: eksik {int(d.tak_any.isna().sum())}, kullanan {int((d.tak_any == 1).sum())}, "
          f"kullanmayan {int((d.tak_any == 0).sum())}, ağırlıklı kullanım payı %{100*agirlikli_pay(d, 'tak_any'):.1f}")
    kul = d[d.tak_any == 1]
    print(f"  kullananlarda ürün kaydı olmayan {int(kul.tak_urun.isna().sum())}, en az bir ürünü veritabanında "
          f"eşleşmeyen {int(kul.tak_eslesmeyen.astype("boolean").fillna(False).sum())}")
    print(f"  tak_A: eksik {int(d.tak_A.isna().sum())}, A içeren kullanan {int((d.tak_A == 1).sum())}, "
          f"ağırlıklı pay %{100*agirlikli_pay(d, 'tak_A'):.1f}")
    for ad, m in [("erkek", d.kadin == 0), ("kadın", d.kadin == 1), ("20-49", d.yas <= 49), ("50+", d.yas >= 50)]:
        alt = d[m]
        p, t = psu_say(alt)
        print(f"  alt grup {ad:6s} n={len(alt):5d}  PSU={p} tabaka={t}  retinol P5/P25/P50={np.percentile(alt.retinol, [5, 25, 50]).round(1).tolist()}")
    p, t = psu_say(d[d.tak_any == 0])
    print(f"  takviye kullanmayan n={int((d.tak_any == 0).sum())} PSU={p} tabaka={t}")

print("\n=== NHANES III (1988-1994), yetişkin, laboratuvar dosyası")
h = E.nhanes3()
print(f"  satır {len(h)}")
for s in ["yas", "retinol", "hb", "crp", "scr", "pir", "bmi", "kot", "w_mec", "tak_any"]:
    print(f"  {s:8s} ölçülen {int(h[s].notna().sum())}")
d = h[(h.yas >= 20) & (~h.gebe)]
print(f"  20+ yaş, gebe değil: {len(d)}")
d = d[d.w_mec > 0]
print(f"  MEC ağırlığı > 0: {len(d)}")
d = d.dropna(subset=["retinol", "hb"])
print(f"  retinol ve Hb ölçülmüş: {len(d)}")
d = d.dropna(subset=S.KARIS)
print(f"  temel karıştırıcılar tam (M0): {len(d)}")
d = d[d.retinol > 0]
print(f"  retinol > 0: {len(d)}")
d1 = d.dropna(subset=["crp"])
print(f"  CRP ölçülmüş (M1): {len(d1)}")
p, t = psu_say(d1)
print(f"  PSU={p} tabaka={t} -> df={p - t}; faz 1/2: {(d1.dongu == 'F1').sum()}/{(d1.dongu == 'F2').sum()}")
print(f"  retinol P1/5/25/50/75/95/99 = {np.percentile(d1.retinol, [1, 5, 25, 50, 75, 95, 99]).round(1).tolist()}")
print(f"  hb      P1/5/25/50/75/95/99 = {np.percentile(d1.hb, [1, 5, 25, 50, 75, 95, 99]).round(1).tolist()}")
crp = d1.crp
print(f"  CRP (mg/L): tespit sınırı altı (2.1 kodu) %{100*(crp <= 2.1).mean():.1f}; 2.2-9.9 %{100*((crp > 2.1) & (crp < 10)).mean():.1f}; "
      f">=10 %{100*(crp >= 10).mean():.1f}; >5 %{100*(crp > 5).mean():.1f}")
print(f"  CRP en sık değerler (mg/L): {crp.value_counts().head(5).round(2).to_dict()}")
print(f"  takviye (HAX1A): eksik {int(d1.tak_any.isna().sum())}, kullanan {int((d1.tak_any == 1).sum())}, "
      f"kullanmayan {int((d1.tak_any == 0).sum())}")
print(f"  ırk (sekil kodu): {d1.etnik.value_counts().sort_index().to_dict()}; kadın {int(d1.kadin.sum())}; 20-49 {int((d1.yas <= 49).sum())}")
print(f"  retinol < 20 µg/dL (eksiklik eşiği): {int((d1.retinol < 20).sum())}")
for s in ["wbc", "alb", "ggt", "alkol"]:
    print(f"  {s:6s} M1 örnekleminde ölçülen {int(d1[s].notna().sum())}  P1/5/50/95/99 = {d1[s].quantile([.01, .05, .5, .95, .99]).round(2).tolist()}")
m2 = d1.dropna(subset=["wbc", "alb", "ggt", "alkol"])
print(f"  M2-III örneklemi (wbc, albümin, GGT, alkol tam; GGT>0): {int((m2.ggt > 0).sum())}")
print(f"  CRP tespit altı örneklem (S1-III): {int((d1.crp <= 2.1).sum())}")
