"""Yöntem denetimi: gerçek sonuç değerleri KULLANILMADAN, bilinen şekilli sentetik sonuçla.
Biyobelirteç (x), karıştırıcılar ve anket tasarımı gerçek keşif örnekleminden; sonuç sentetik.

Kullanım: python -I sentetik_test.py [tekrar_sayisi]
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import sekil as S  # noqa: E402
import veri_yukle as V  # noqa: E402

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    rng = np.random.default_rng(20261211)
    ham = V.yukle(S.KESIF)
    for b, tasiyici in [("vic", "ua"), ("b12", "hb")]:
        d0 = S.orneklem(ham, b, tasiyici, 2)
        x = np.log(d0[b].values) if b in S.LOG_BIYO else d0[b].values
        P5, P50, P95 = np.percentile(x, [5, 50, 95])
        z = (x - P50) / (P95 - P5)
        psu_id = (d0.strata.astype(int) * 10 + d0.psu.astype(int)).values
        sekiller = {
            "doğrusal": 0.3 * z,
            "ters U": -0.8 * z ** 2 + 0.1 * z,
            "eşik (alt kolda yükselip düzleşen)": 0.4 * np.minimum(x - np.percentile(x, 20), 0) / (P95 - P5) * 4,
            "sıfır": 0 * z,
        }
        print(f"\n== {b} (n={len(d0)}) taşıyıcı örneklem {tasiyici}, {R} tekrar, gürültü SD 1 + PSU etkisi SD 0,15 + yaş etkisi")
        for ad, g in sekiller.items():
            sayac = {}
            pler = []
            for _ in range(R):
                psu_etki = {k: rng.normal(0, 0.15) for k in np.unique(psu_id)}
                y = (g + 0.02 * d0.yas.values + np.array([psu_etki[k] for k in psu_id])
                     + rng.normal(0, 1, len(d0)))
                d = d0.copy()
                d[tasiyici] = y
                r = S.analiz(d, b, tasiyici)
                snf = S.sinif(r, r["p"])
                sayac[snf] = sayac.get(snf, 0) + 1
                pler.append(r["p"])
            pler = np.array(pler)
            print(f"  {ad:36s} p<0,05 oranı {np.mean(pler < 0.05):.2f}  sınıflar: "
                  + ", ".join(f"{k} {v}" for k, v in sorted(sayac.items(), key=lambda t: -t[1])))
