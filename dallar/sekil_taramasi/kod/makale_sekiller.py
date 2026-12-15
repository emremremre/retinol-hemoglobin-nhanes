"""Retinol–hemoglobin makale taslağı için İngilizce şekiller (sonuç dosyalarından; yeni analiz yok).
Kullanım: python -I makale_sekiller.py <sonuc_klasoru> <cikti_klasoru>
Şekil 1: dört dönemde M1 eğrisi. Şekil 2: modellere göre alt kol. Şekil 3: alt gruplara göre alt kol.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

LACI, KOYU, TURKUAZ, GRI = "#1f2c5c", "#141d3f", "#00a98f", "#9aa0b4"
SET_AD = {"D3 1988-1994": "NHANES III 1988–1994", "B 1999-2002": "1999–2002", "K 2003-2006": "2003–2006 (discovery)",
          "T 2017-2018": "2017–2018 (replication)"}
SIRA = ["K 2003-2006", "T 2017-2018", "B 1999-2002", "D3 1988-1994"]

if __name__ == "__main__":
    k, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    e1 = pd.read_csv(os.path.join(k, "retinol_hb_egriler.csv"))
    e2 = pd.read_csv(os.path.join(k, "retinol_hb_ek_egriler.csv"))
    r1 = pd.read_csv(os.path.join(k, "retinol_hb.csv"))
    r2 = pd.read_csv(os.path.join(k, "retinol_hb_ek.csv"))

    # Şekil 1
    fig, eks = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
    for ax, s in zip(eks, SIRA):
        if s.startswith("D3"):
            g = e2[(e2.set == s) & (e2.model == "M1") & (e2.alt == "hepsi")].rename(columns={"alt_s": "lo"})
        else:
            g = e1[(e1.set == s) & (e1.model == "M1")].rename(columns={"alt": "lo"})
        ax.fill_between(g.x, g.lo, g.ust, color=LACI, alpha=0.15, lw=0)
        ax.plot(g.x, g.fark, color=LACI, lw=2)
        ax.axhline(0, color="#999999", lw=0.6)
        ax.axvline(20, color=TURKUAZ, lw=0.9, ls="--")
        ax.axvline(30, color=TURKUAZ, lw=0.9, ls=":")
        ax.set_xlim(15, 95)
        ax.set_title(SET_AD[s], fontsize=10)
        ax.set_xlabel("Serum retinol (µg/dL)", fontsize=9)
        ax.tick_params(labelsize=8)
    eks[0].set_ylabel("Hemoglobin difference from median (g/dL)", fontsize=9)
    fig.suptitle("Figure 1. Hemoglobin by serum retinol, primary model (M1), 5th–95th percentile of retinol with "
                 "95% confidence band. Dashed line: deficiency cutoff (20 µg/dL); dotted line: insufficiency cutoff "
                 "(about 30 µg/dL).", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "figure1_curves.png"), dpi=200)

    # Şekil 2: modeller
    MOD = [("M0", "Base model (M0)"), ("M1", "+ CRP, primary (M1)"), ("S1", "CRP-normal subsample (S1)"),
           ("S2", "eGFR ≥ 60 (S2)"), ("TAK1", "+ supplement use"), ("TAK0", "Supplement non-users"),
           ("MEK", "+ transferrin saturation"), ("M2", "+ WBC, alcohol, albumin, GGT (M2)")]
    tum = pd.concat([r1[["set", "model", "L", "L_alt", "L_ust"]],
                     r2[r2.alt == "hepsi"][["set", "model", "L", "L_alt", "L_ust"]]]).drop_duplicates(["set", "model"])
    fig, eks = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True, sharex=True)
    for ax, s in zip(eks, SIRA):
        y = 0
        etiket = []
        for m, ad in MOD:
            r = tum[(tum.set == s) & (tum.model == m)]
            etiket.append(ad)
            if len(r):
                r = r.iloc[0]
                renk = LACI if m == "M1" else (GRI if m == "M0" else TURKUAZ)
                ax.errorbar(r.L, -y, xerr=[[r.L - r.L_alt], [r.L_ust - r.L]], fmt="o", color=renk, ms=4.5,
                            capsize=2, lw=1.2)
            y += 1
        ax.axvline(0, color="#999999", lw=0.6)
        ax.set_title(SET_AD[s], fontsize=10)
        ax.set_xlabel("Lower arm, P5 → P25 of retinol (g/dL)", fontsize=8.5)
        ax.tick_params(labelsize=8)
    eks[0].set_yticks([-i for i in range(len(MOD))])
    eks[0].set_yticklabels([a for _, a in MOD], fontsize=8)
    fig.suptitle("Figure 2. Lower arm of the retinol–hemoglobin curve under each model, with 95% confidence "
                 "intervals. Missing points: model not available in that period.", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "figure2_models.png"), dpi=200)

    # Şekil 3: alt gruplar
    ALT = [("erkek", "Men"), ("kadın", "Women"), ("20-49", "Age 20–49"), ("50+", "Age ≥ 50")]
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    y = 0
    ytik, yad = [], []
    renkler = dict(zip(SIRA, [LACI, TURKUAZ, "#6b7bb3", GRI]))
    isaret = dict(zip(SIRA, ["o", "s", "D", "^"]))
    for a, ad in ALT:
        for j, s in enumerate(SIRA):
            r = r2[(r2.set == s) & (r2.model == "M1") & (r2.alt == a)]
            if len(r):
                r = r.iloc[0]
                ax.errorbar(r.L, -(y + j * 0.18), xerr=[[r.L - r.L_alt], [r.L_ust - r.L]], fmt=isaret[s],
                            color=renkler[s], ms=4.5, capsize=2, lw=1.1, label=SET_AD[s] if y == 0 else None)
        ytik.append(-(y + 0.27))
        yad.append(ad)
        y += 1
    ax.set_yticks(ytik)
    ax.set_yticklabels(yad, fontsize=9)
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_xlabel("Lower arm, P5 → P25 of retinol within subgroup (g/dL)", fontsize=9)
    ax.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4)
    ax.set_title("Figure 3. Lower arm by sex and age (M1), four periods, 95% confidence intervals", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "figure3_subgroups.png"), dpi=200)
