"""SONRADAN (ön kayıtta yok): M2'deki küçülmeyi hangi değişken yapıyor?
M1'e M2 değişkenleri tek tek eklenir; aynı M2 örnekleminde. Ayrıca sonuç yerine albümin konarak
"kan sulanması" yolunun izi aranır (albümin ~ retinol şekli, yalnız bilgi).

Kullanım: python -I retinol_m2_ayristir.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import sekil as S  # noqa: E402
import veri_yukle_ret as R  # noqa: E402
import analiz_retinol_hb as AR  # noqa: E402

EKLER = {"+ lökosit": ["wbc"], "+ alkol": ["alkol", "alkol_var"], "+ albümin": ["alb"], "+ log GGT": ["log_ggt"],
         "M2 (hepsi)": ["wbc", "alkol", "alkol_var", "alb", "log_ggt"]}

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    print("SONRADAN: M2 ayrıştırması, retinol -> hemoglobin, L = f(P25)-f(P5) (g/dL). Küçülme M1'e göre, aynı örneklem.")
    for set_adi, (kod, n) in AR.SETLER.items():
        ham = R.yukle(kod)
        d = AR.orneklem(ham, n, "M2")
        X2, y, x, sadlar, t = AR.tasarim(d, "M2")
        X1, *_ = AR.tasarim(d, "M1")
        r1 = AR.olc(d, X1, y, x, sadlar, t)
        print(f"\n{set_adi} n={len(d)}  M1: L {AR.f(r1['L'], r1['L_alt'], r1['L_ust'])}  U {AR.f(r1['U'], r1['U_alt'], r1['U_ust'])}")
        for ad, cols in EKLER.items():
            X = X1.copy()
            for c in cols:
                X[c] = X2[c]
            r = AR.olc(d, X, y, x, sadlar, t)
            print(f"  {ad:12s} L {AR.f(r['L'], r['L_alt'], r['L_ust'])}  U {AR.f(r['U'], r['U_alt'], r['U_ust'])}  "
                  f"küçülme %{100*(1 - r['L']/r1['L']):+.0f}")
        # albümin ~ retinol (M1 karıştırıcılarıyla), yalnız şekil bilgisi
        d2 = d.copy()
        d2["hb"] = d2["alb"]
        Xa, ya, xa, sa, ta = AR.tasarim(d2, "M1")
        ra = AR.olc(d2, Xa, ya, xa, sa, ta)
        print(f"  [albümin ~ retinol] L {AR.f(ra['L'], ra['L_alt'], ra['L_ust'])} g/dL  U {AR.f(ra['U'], ra['U_alt'], ra['U_ust'])}  p={ra['p']:.1e}")
