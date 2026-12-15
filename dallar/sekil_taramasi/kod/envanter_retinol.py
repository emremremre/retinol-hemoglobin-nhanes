"""Retinol–hemoglobin ön kaydından önce envanter: değişkenler, eksiklik, dağılımlar. İlişkiye BAKMAZ.
Kullanım: python -I envanter_retinol.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import veri_yukle_ret as R  # noqa: E402
import sekil as S  # noqa: E402

SETLER = {"kesif_CD": (["C", "D"], 2), "tekrar_J": (["J"], 1), "bagimsiz_AB": (["A", "B"], 1)}
EK = ["crp", "wbc", "alb", "ggt", "alkol", "tsat"]

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    for ad, (kod, n) in SETLER.items():
        ham = R.yukle(kod)
        d = S.orneklem(ham, "retinol", "hb", n)
        print(f"\n=== {ad}: retinol+hb+temel karıştırıcılar tam n={len(d)}; PSU={d.groupby(['strata','psu']).ngroups}, "
              f"tabaka={d.strata.nunique()}, döngüler={sorted(d.dongu.unique())}")
        w = d.w.values
        for v in ["retinol", "hb"] + EK:
            x = d[v]
            m = x.notna().values
            if m.sum() == 0:
                print(f"  {v:8s} YOK")
                continue
            q = np.percentile(x[m], [1, 5, 25, 50, 75, 95, 99])
            print(f"  {v:8s} ölçülen {m.sum():5d} (%{100*m.mean():.1f})  P1/5/25/50/75/95/99=" + "/".join(f"{t:.3g}" for t in q)
                  + f"  min={x[m].min():.3g}")
        c = d.crp.dropna()
        print(f"  CRP > 5 mg/L payı (ağırlıksız): %{100*(c > 5).mean():.1f}, > 10: %{100*(c > 10).mean():.1f}")
        tam = d.dropna(subset=["crp"])
        print(f"  M1 örneklemi (CRP tam): {len(tam)};  M2 (+wbc, alb, ggt, alkol tam): "
              f"{len(d.dropna(subset=['crp','wbc','alb','ggt','alkol']))};  CRP<=5: {int((tam.crp <= 5).sum())};  "
              f"eGFR>=60 & CRP tam: {int((tam.egfr >= 60).sum())};  TSAT tam: {len(tam.dropna(subset=['tsat']))}")
