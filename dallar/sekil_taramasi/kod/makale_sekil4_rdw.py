"""Makale taslağı Şekil 4: retinol ve RDW, dört dönem, M1 ve M1 + transferrin doygunluğu (sonuç dosyalarından; yeni analiz yok).
Kullanım: python -I makale_sekil4_rdw.py <sonuc_klasoru> <cikti_klasoru>
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

LACI, TURKUAZ = "#1f2c5c", "#00a98f"
SET_AD = {"D3 1988-1994": "NHANES III 1988–1994 (independent)", "B 1999-2002": "1999–2002",
          "K 2003-2006": "2003–2006", "T 2017-2018": "2017–2018"}
SIRA = ["K 2003-2006", "T 2017-2018", "B 1999-2002", "D3 1988-1994"]
MODEL = [("M1", "Primary model (M1)", LACI), ("DEMİR", "M1 + transferrin saturation", TURKUAZ)]

if __name__ == "__main__":
    k, out = sys.argv[1], sys.argv[2]
    e = pd.read_csv(os.path.join(k, "retinol_rdw_egriler.csv"))
    fig, eks = plt.subplots(1, 4, figsize=(13, 3.5), sharey=True)
    for ax, s in zip(eks, SIRA):
        for m, ad, renk in MODEL:
            g = e[(e.set == s) & (e.model == m)]
            yz = lambda v: 100 * (np.exp(v) - 1)  # noqa: E731
            ax.fill_between(g.x, yz(g.alt), yz(g.ust), color=renk, alpha=0.15, lw=0)
            ax.plot(g.x, yz(g.fark), color=renk, lw=2, label=ad)
        ax.axhline(0, color="#999999", lw=0.6)
        ax.axvline(20, color=TURKUAZ, lw=0.9, ls="--")
        ax.axvline(30, color=TURKUAZ, lw=0.9, ls=":")
        ax.set_xlim(15, 95)
        ax.set_title(SET_AD[s], fontsize=10)
        ax.set_xlabel("Serum retinol (µg/dL)", fontsize=9)
        ax.tick_params(labelsize=8)
    eks[0].set_ylabel("RDW difference from median (%)", fontsize=9)
    eks[0].legend(fontsize=7.5, frameon=False, loc="upper right")
    fig.suptitle("Figure 4. Red cell distribution width by serum retinol, with 95% confidence bands. In 2003–2006 "
                 "transferrin saturation was measured only in women aged 20–59 years.", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "figure4_rdw.png"), dpi=200)
