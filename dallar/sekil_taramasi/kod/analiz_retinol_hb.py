"""Retinol–hemoglobin eşiği iltihapla açıklanıyor mu? Ön kayıt: ../HIPOTEZ_retinol_hb_onkayit.md

Kullanım: python -I analiz_retinol_hb.py <cikti_klasoru>
Çıktılar: retinol_hb.csv (her model × set), retinol_hb_egriler.csv; özet stdout'a.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import veri_yukle_ret as R  # noqa: E402
import analiz as A  # noqa: E402

SETLER = {"K 2003-2006": (["C", "D"], 2), "T 2017-2018": (["J"], 1), "B 1999-2002": (["A", "B"], 1)}


def olc(d, X, y, x, sadlar, t):
    bet, Vc, df, _ = A.anket_wls(X, y, d.w, d.strata, d.psu)
    F, p = S.wald_f(bet, Vc, sadlar[1:], df)
    P5, P25, P50, P75, P95 = np.percentile(x, [5, 25, 50, 75, 95])
    L = A.dogrusal_kombinasyon(bet, Vc, df, S.fark_agirlik(t, P25, P5, sadlar))
    U = A.dogrusal_kombinasyon(bet, Vc, df, S.fark_agirlik(t, P95, P75, sadlar))
    return dict(n=len(d), df=df, F=F, p=p, L=L[0], L_alt=L[2], L_ust=L[3], U=U[0], U_alt=U[2], U_ust=U[3],
                sL=L[0] / (P25 - P5), sU=U[0] / (P95 - P75), P5=P5, P25=P25, P50=P50, P75=P75, P95=P95,
                _bet=bet, _V=Vc, _t=t, _sadlar=sadlar)


def tasarim(d, model):
    X, y, x, sadlar, t = S.tasarim(d, "retinol", "hb")
    if model in ("M1", "M2", "S1", "S2", "MEK"):
        S.rcs_ekle(X, "crp", np.log(d.crp.values), S.DUGUM4)
    if model == "M2":
        X["wbc"] = d.wbc.values
        X["alkol"] = d.alkol.values
        X["alkol_var"] = (d.alkol.values > 0).astype(float)
        X["alb"] = d.alb.values
        X["log_ggt"] = np.log(d.ggt.values)
    if model == "MEK":
        X["tsat"] = d.tsat.values
    return X, y, x, sadlar, t


def orneklem(ham, n_dongu, model):
    d = S.orneklem(ham, "retinol", "hb", n_dongu)
    d = d.dropna(subset=["crp"])
    if model == "M2":
        d = d.dropna(subset=["wbc", "alkol", "alb", "ggt"])
        d = d[d.ggt > 0]
    if model == "S1":
        d = d[d.crp <= 5]
    if model == "S2":
        d = d[d.egfr >= 60]
    if model == "MEK":
        d = d.dropna(subset=["tsat"])
    return d.reset_index(drop=True)


def durum(r, kucul):
    sinif = S.sinif(r, r["p"])
    L_anl = r["L_alt"] > 0
    if sinif == "EŞİK/PLATO (alt kol)" and r["L"] > 0 and kucul < 0.5:
        return sinif, "EŞİK KALIR"
    if L_anl:
        return sinif, "ZAYIFLADI"
    return sinif, "AÇIKLANDI"


def f(v, lo, hi):
    return f"{v:+.3f} ({lo:+.3f}/{hi:+.3f})"


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    cikti = sys.argv[1]
    os.makedirs(cikti, exist_ok=True)
    satir, egri, sonuc = [], [], {}
    for set_adi, (kod, n) in SETLER.items():
        ham = R.yukle(kod)
        modeller = ["M0", "M1", "M2", "S1", "S2"] + (["MEK"] if not set_adi.startswith("K") else [])
        for m in modeller:
            d = orneklem(ham, n, m)
            r0 = olc(d, *tasarim(d, "M0"))  # aynı örneklemde taban
            r = r0 if m == "M0" else olc(d, *tasarim(d, m))
            kucul = 1 - r["L"] / r0["L"]
            sinif, dur = durum(r, kucul)
            sonuc[(set_adi, m)] = dur
            satir.append(dict(set=set_adi, model=m, kucul=kucul, L0=r0["L"], sinif=sinif, durum=dur,
                              **{k: v for k, v in r.items() if not k.startswith("_")}))
            if m in ("M0", "M1"):
                for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
                    egri.append(dict(set=set_adi, model=m, x=xv, fark=est, alt=lo, ust=hi))
    t = pd.DataFrame(satir)
    t.to_csv(os.path.join(cikti, "retinol_hb.csv"), index=False)
    pd.DataFrame(egri).to_csv(os.path.join(cikti, "retinol_hb_egriler.csv"), index=False)

    print("Retinol -> hemoglobin. L = f(P25)-f(P5), U = f(P95)-f(P75), g/dL, %95 GA. Küçülme = 1 - L/L_M0 (aynı örneklem)")
    for _, s in t.iterrows():
        print(f"{s.set:12s} {s.model:3s} n={s.n:5d} p={s.p:.1e}  L {f(s.L, s.L_alt, s.L_ust)}  U {f(s.U, s.U_alt, s.U_ust)}  "
              f"küçülme %{100*s.kucul:+.0f}  P5-P25 {s.P5:.1f}-{s.P25:.1f}  {s.sinif} -> {s.durum}")

    K, T, B = (sonuc[(k, "M1")] for k in SETLER)
    if K == "EŞİK KALIR" and T == "EŞİK KALIR":
        birincil = "İLTİHAPLA AÇIKLANMIYOR"
    elif K == "AÇIKLANDI" and T == "AÇIKLANDI":
        birincil = "İLTİHAPLA AÇIKLANIYOR"
    else:
        birincil = "KISMEN"
    bagimsiz = {"EŞİK KALIR": "bağımsız sette doğrulandı", "ZAYIFLADI": "yön tutarlı",
                "AÇIKLANDI": "doğrulanmadı"}[B]
    yayin = (birincil == "İLTİHAPLA AÇIKLANMIYOR" and B == "EŞİK KALIR"
             and all(sonuc[(s, m)] != "AÇIKLANDI" for s in ["K 2003-2006", "B 1999-2002"] for m in ["M2", "S1"]))
    print(f"\nBirincil karar (M1, K ve T): {birincil}  [K: {K}, T: {T}]")
    print(f"Bağımsız set B (M1): {B} -> {bagimsiz}")
    print(f"Yayın adayı ölçütleri: {'TUTTU' if yayin else 'TUTMADI'}")
