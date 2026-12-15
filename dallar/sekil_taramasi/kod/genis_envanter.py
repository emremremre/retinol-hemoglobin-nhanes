"""Geniş tarama envanteri: ilişkiye bakmadan, tek değişkenli özetler.
Her değişken için döngü başına n (20+ yaş, gebe değil, ağırlık > 0), ortanca, tabandaki yığılma payı,
ağırlıklı çarpıklık (tüm döngüler). Ön kayıttaki log ve LOD kuralları bu çıktıya dayanır.
Kullanım: python -I genis_envanter.py <cikti.txt>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd

import genis_yukle as G


def carpiklik(x, w):
    m = np.average(x, weights=w)
    s = np.sqrt(np.average((x - m) ** 2, weights=w))
    return float(np.average(((x - m) / s) ** 3, weights=w))


if __name__ == "__main__":
    d, alt = G.hepsi()
    d = d[(d.yas >= 20) & (~d.gebe) & (d.w_mec > 0)]
    satir = []
    satir.append(f"Toplam 20+ yaş, gebe olmayan, MEC ağırlıklı: {len(d)}")
    satir.append("PSU/tabaka döngü başına: " + ", ".join(
        f"{k}:{g.psu.nunique()}/{g.strata.nunique()}" for k, g in d.groupby("dongu")))
    satir.append("")
    satir.append(f"{'değişken':<11} {'çarp.':>6} {'tabanpay':>8}  döngü: n (ortanca) [alt örneklem ağırlığı]")
    ozet = []
    for v in G.DEGISKENLER:
        if v not in d:
            continue
        parca, xs, ws, taban = [], [], [], 0.0
        for k in G.DONGULER:
            g = d[d.dongu == k]
            wcol = alt.get((k, v))
            w = g[wcol] if wcol else g.w_mec
            ok = g[v].notna() & (w > 0)
            if ok.sum() < 200:
                continue
            x = g.loc[ok, v].astype(float).values
            xs.append(x)
            ws.append(w[ok].values / 1.0)
            pay = float(np.mean(x == x.min()))
            taban = max(taban, pay)
            parca.append(f"{k}:{ok.sum()} ({np.median(x):.3g})" + (f" [{wcol[2:]}]" if wcol else ""))
        if not xs:
            continue
        x = np.concatenate(xs)
        w = np.concatenate(ws)
        c = carpiklik(x, w)
        ozet.append(dict(degisken=v, carpiklik=c, taban_pay=taban, min=float(x.min()),
                         donguler="".join(p.split(":")[0] for p in parca)))
        satir.append(f"{v:<11} {c:6.2f} {taban:8.3f}  " + "  ".join(parca))
    open(sys.argv[1], "w", encoding="utf-8").write("\n".join(satir) + "\n")
    pd.DataFrame(ozet).to_csv(sys.argv[1].replace(".txt", ".csv"), index=False)
    print("\n".join(satir))
