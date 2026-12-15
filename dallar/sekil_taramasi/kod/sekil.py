"""Şekil taraması: tek bir (biyobelirteç, sonuç, veri seti) için model, doğrusallık testi, kollar, sınıf.
Ön kayıt: ../HIPOTEZ_onkayit.md (SHA-256 ../HIPOTEZ_onkayit.sha256).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import veri_yukle as V  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import analiz as A  # noqa: E402
import analiz_artefakt as AA  # noqa: E402  (rcs_taban)

LOG_BIYO = {"fol", "b12", "bkar", "atoc", "ferritin"}
LOG_SONUC = {"crp", "alt", "hba1c"}
LIPID_DUZELT = {"bkar", "atoc"}
KARIS = ["yas", "kadin", "etnik", "pir", "bmi", "kot", "scr", "egfr"]

KESIF = ["C", "D"]
TEKRAR = {"vic": ["J"], "vitd": ["I", "J"], "fol": ["I", "J"], "b12": ["G", "H"],
          "bkar": ["J"], "retinol": ["J"], "atoc": ["J"], "ferritin": ["I", "J"]}

DUGUM5 = [5, 27.5, 50, 72.5, 95]
DUGUM4 = [5, 35, 65, 95]


def orneklem(ham, b, o, n_dongu, kontrol=False):
    d = ham[(ham.yas >= 20) & (~ham.gebe)].copy()
    w = d.w_fol if b == "fol" else d.w_mec
    d["w"] = w / n_dongu
    d = d[d.w > 0]
    gerek = KARIS + [b, o] + (["tc", "tg"] if b in LIPID_DUZELT else [])
    d = d.dropna(subset=gerek)
    if kontrol:
        d = d[(d.kadin == 1) & (d.yas <= 49)]
    d = d[d[b] > 0]
    if o in LOG_SONUC:
        d = d[d[o] > 0]
    return d.reset_index(drop=True)


def rcs_ekle(X, ad, x, yuzde):
    t = np.percentile(x, yuzde)
    B = AA.rcs_taban(x, t)
    adlar = [f"{ad}_{i}" for i in range(B.shape[1])]
    for i, a in enumerate(adlar):
        X[a] = B[:, i]
    return adlar, t


def tasarim(d, b, o, kontrol=False):
    x = np.log(d[b].values) if b in LOG_BIYO else d[b].values.astype(float)
    X = pd.DataFrame({"sabit": np.ones(len(d))})
    sadlar, t = rcs_ekle(X, "s", x, DUGUM5)
    rcs_ekle(X, "yas", d.yas.values.astype(float), DUGUM4)
    if not kontrol:
        X["kadin"] = d.kadin.values
    for e in [1, 2, 4, 5]:
        X[f"etnik_{e}"] = (d.etnik.values == e).astype(float)
    X["pir"] = d.pir.values
    rcs_ekle(X, "bmi", d.bmi.values, DUGUM4)
    X["log_kot"] = np.log(d.kot.clip(lower=0.011).values)
    X["sigara"] = (d.kot.values >= 3).astype(float)
    if o != "egfr":
        rcs_ekle(X, "egfr", d.egfr.values, DUGUM4)
    if b in LIPID_DUZELT:
        X["tc"] = d.tc.values
        X["log_tg"] = np.log(d.tg.clip(lower=1).values)
    for k in sorted(d.dongu.unique())[1:]:
        X[f"dongu_{k}"] = (d.dongu.values == k).astype(float)
    # bütün değeri sabit sütunları at (ör. tek döngülü set)
    sabit_olmayan = [c for c in X.columns if c == "sabit" or X[c].std() > 0]
    X = X[sabit_olmayan]
    y = np.log(d[o].values) if o in LOG_SONUC else d[o].values.astype(float)
    return X, y, x, sadlar, t


def wald_f(b, V, adlar, df):
    bb = b[adlar].values
    VV = V.loc[adlar, adlar].values
    W = float(bb @ np.linalg.solve(VV, bb))
    q = len(adlar)
    F = W / q * (df - q + 1) / df
    p = float(stats.f.sf(F, q, df - q + 1))
    return F, p


def fark_agirlik(t, a, c, sadlar):
    """f(a) - f(c) için spline katsayılarına ağırlıklar."""
    B = AA.rcs_taban(np.array([a, c], dtype=float), t)
    return dict(zip(sadlar, B[0] - B[1]))


def analiz(d, b, o, kontrol=False):
    X, y, x, sadlar, t = tasarim(d, b, o, kontrol)
    bet, Vc, df, tek = A.anket_wls(X, y, d.w, d.strata, d.psu)
    F, p = wald_f(bet, Vc, sadlar[1:], df)
    P5, P25, P50, P75, P95 = np.percentile(x, [5, 25, 50, 75, 95])
    L = A.dogrusal_kombinasyon(bet, Vc, df, fark_agirlik(t, P25, P5, sadlar))
    U = A.dogrusal_kombinasyon(bet, Vc, df, fark_agirlik(t, P95, P75, sadlar))
    M = A.dogrusal_kombinasyon(bet, Vc, df, fark_agirlik(t, P75, P25, sadlar))
    # kiriş sapması
    g = np.linspace(P5, P95, 50)
    Bg = AA.rcs_taban(g, t)
    B5 = AA.rcs_taban(np.array([P5]), t)[0]
    sb = bet[sadlar].values
    fg = (Bg - B5) @ sb
    kiris = fg[-1] * (g - P5) / (P95 - P5)
    w = d.w.values
    sd = np.sqrt(np.average((y - np.average(y, weights=w)) ** 2, weights=w))
    sapma = float(np.max(np.abs(fg - kiris)) / sd)
    return dict(n=len(d), df=df, tek_psu=tek, F=F, p=p,
                L=L[0], L_alt=L[2], L_ust=L[3], L_p=L[4],
                U=U[0], U_alt=U[2], U_ust=U[3], U_p=U[4],
                M=M[0], M_alt=M[2], M_ust=M[3],
                sL=L[0] / (P25 - P5), sU=U[0] / (P95 - P75),
                P5=P5, P25=P25, P50=P50, P75=P75, P95=P95,
                sapma_sd=sapma, sd=sd, _bet=bet, _V=Vc, _t=t, _sadlar=sadlar)


def anlamli(lo, hi):
    return lo > 0 or hi < 0


def sinif(r, q):
    """Ön kayıttaki keşif sınıflandırması. q: FDR düzeltilmiş p (tekrarda düzeltilmiş p)."""
    if q >= 0.05:
        return "DOĞRUSAL"
    sigL, sigU = anlamli(r["L_alt"], r["L_ust"]), anlamli(r["U_alt"], r["U_ust"])
    if sigL and sigU and np.sign(r["L"]) != np.sign(r["U"]):
        return "TERS U" if r["L"] > 0 else "U"
    if sigL != sigU:
        s_anl, s_duz = (abs(r["sL"]), abs(r["sU"])) if sigL else (abs(r["sU"]), abs(r["sL"]))
        if s_duz < s_anl / 3:
            return "EŞİK/PLATO (" + ("alt kol" if sigL else "üst kol") + ")"
    return "MONOTON EĞRİSEL"


def aday_mi(snf, sapma):
    return (snf in ("TERS U", "U") or snf.startswith("EŞİK")) and sapma >= 0.05


def tekrar_karar(kesif, kesif_snf, r, p_holm):
    sigL, sigU = anlamli(r["L_alt"], r["L_ust"]), anlamli(r["U_alt"], r["U_ust"])
    if kesif_snf in ("TERS U", "U"):
        ayni_isaret = np.sign(r["L"]) == np.sign(kesif["L"]) and np.sign(r["U"]) == np.sign(kesif["U"])
        if p_holm < 0.05 and sigL and sigU and ayni_isaret:
            return "TEKRARLANDI"
        if ayni_isaret:
            return "KISMEN"
        return "TEKRARLANMADI"
    # eşik
    alt_kol = "alt kol" in kesif_snf
    s_anl_k, s_duz_k = ("L", "U") if alt_kol else ("U", "L")
    sig_anl = sigL if alt_kol else sigU
    sig_duz = sigU if alt_kol else sigL
    ayni = np.sign(r[s_anl_k]) == np.sign(kesif[s_anl_k])
    sa, sd = abs(r["s" + s_anl_k]), abs(r["s" + s_duz_k])
    if p_holm < 0.05 and sig_anl and ayni and not sig_duz and sd < sa / 3:
        return "TEKRARLANDI"
    if sig_anl and ayni and sd < sa:
        return "KISMEN"
    return "TEKRARLANMADI"


def egri(r, noktalar):
    """f(x) - f(P50) ve %95 GA, analiz ölçeğinde."""
    out = []
    for xv in noktalar:
        est, se, lo, hi, p = A.dogrusal_kombinasyon(r["_bet"], r["_V"], r["df"],
                                                     fark_agirlik(r["_t"], xv, r["P50"], r["_sadlar"]))
        out.append((xv, est, lo, hi))
    return out
