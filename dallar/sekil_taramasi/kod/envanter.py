"""Ön kayıttan önce envanter: değişkenler var mı, dağılımları, örneklem sayıları.
İlişkiye (biyobelirteç ~ sonuç) BAKMAZ: yalnız tek değişkenli özetler ve sayımlar.

Kullanım: python -I envanter.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import veri_yukle as V  # noqa: E402

BIYO = ["vic", "vitd", "fol", "b12", "bkar", "retinol", "atoc", "ferritin"]
SONUC = ["ua", "crp", "alt", "hba1c", "egfr", "hb"]
KARIS = ["yas", "kadin", "etnik", "pir", "bmi", "kot", "scr"]
SETLER = {"kesif_CD": ["C", "D"], "tekrar_IJ": ["I", "J"], "tekrar_J": ["J"], "tekrar_GH": ["G", "H"]}


def wq(x, w, q):
    s = np.argsort(x)
    cw = np.cumsum(w[s]) / w.sum()
    return np.interp(q, cw, x[s])


def wskew(x, w):
    m = np.average(x, weights=w)
    s = np.sqrt(np.average((x - m) ** 2, weights=w))
    return np.average(((x - m) / s) ** 3, weights=w)


def temel(d):
    d = d[(d.yas >= 20) & (~d.gebe) & (d.w_mec > 0)]
    return d.dropna(subset=KARIS)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    for ad, kod in SETLER.items():
        ham = V.yukle(kod)
        d = temel(ham)
        print(f"\n=== {ad} ({'+'.join(kod)}): toplam {len(ham)}, 20+/gebe değil/ağırlık>0/karıştırıcı tam {len(d)}")
        for v in BIYO + SONUC:
            if v not in d or d[v].notna().sum() == 0:
                print(f"  {v:9s} YOK")
                continue
            x = d[v].dropna()
            w = d.loc[x.index, "w_mec"].values
            xv = x.values
            pos = xv > 0
            sk_log = wskew(np.log(xv[pos]), w[pos]) if pos.sum() > 10 else np.nan
            q = wq(xv, w, [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99])
            print(f"  {v:9s} n={len(xv):5d}  min={xv.min():.4g} max={xv.max():.4g} <=0:{(~pos).sum():3d}  "
                  f"P1/5/25/50/75/95/99=" + "/".join(f"{t:.3g}" for t in q) +
                  f"  çarpıklık ham={wskew(xv, w):+.2f} log={sk_log:+.2f}  farklı değer={len(np.unique(xv))}")
        # çift sayıları
        print("  Çift n (biyobelirteç ve sonuç ölçülmüş, karıştırıcılar tam; 20-49 kadın ferritin için):")
        for b in BIYO:
            if b not in d or d[b].notna().sum() == 0:
                continue
            dd = d if b != "ferritin" else d[(d.kadin == 1) & (d.yas <= 49)]
            satir = []
            for s in SONUC:
                n = int((dd[b].notna() & dd[s].notna()).sum()) if s in dd else 0
                satir.append(f"{s}={n}")
            print(f"    {b:9s} " + " ".join(satir))
        print(f"  PSU sayısı={d.groupby(['strata','psu']).ngroups}, tabaka={d.strata.nunique()}")
        if "J" in kod:
            j = d[d.dongu == "J"]
            print(f"  J serum folat: ölçülen {j.fol.notna().sum()}, WTFOL2YR>0 {int((j.w_fol > 0).sum())}, "
                  f"ölçülüp ağırlığı 0/eksik {int((j.fol.notna() & ~(j.w_fol > 0)).sum())}")
        for v in ["kot", "pir"]:
            print(f"  {v}: eksik (temelden önce, 20+) {int(ham[(ham.yas>=20)][v].isna().sum())}")
