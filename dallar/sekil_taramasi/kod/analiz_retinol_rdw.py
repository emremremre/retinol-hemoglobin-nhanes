"""Retinol -> RDW eşiği iltihap ve demir durumuyla açıklanıyor mu? Ön kayıt: ../HIPOTEZ_retinol_rdw_onkayit.md

Kullanım: python -I analiz_retinol_rdw.py <cikti_klasoru>
Ön kayıt dosyası kayıtlı SHA-256 ile eşleşmezse çalışmaz.
Çıktılar: retinol_rdw.csv (set × model), retinol_rdw_egriler.csv; özet stdout'a.
"""
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import veri_yukle as V  # noqa: E402
import veri_yukle_ret as R  # noqa: E402
import veri_yukle_ret_ek as E  # noqa: E402
import nhanes3_oku as N3  # noqa: E402
import analiz_retinol_hb as H  # noqa: E402

DAL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ONKAYIT = os.path.join(DAL, "HIPOTEZ_retinol_rdw_onkayit.md")
ONKAYIT_SHA = os.path.join(DAL, "HIPOTEZ_retinol_rdw_onkayit.sha256")
CRP_ALT = 2.15  # mg/L; NHANES III tespit sınırı altı 2,1 mg/L olarak kodlu
RDW_DOSYA = {"A": "LAB25", "B": "L25_B", "C": "L25_C", "D": "CBC_D", "J": "CBC_J"}
SETLER = {"K 2003-2006": (["C", "D"], 2), "T 2017-2018": (["J"], 1), "B 1999-2002": (["A", "B"], 1)}
D3 = "D3 1988-1994"
MODELLER = ["M0", "M1", "M2", "S1", "S2", "DEMİR", "S3"]


def onkayit_denetle():
    beklenen = open(ONKAYIT_SHA, encoding="utf-8").read().split()[0]
    gercek = hashlib.sha256(open(ONKAYIT, "rb").read()).hexdigest()
    if beklenen != gercek:
        sys.exit(f"Ön kayıt değişmiş: kayıtlı {beklenen}, dosya {gercek}. Çalışmıyor.")
    return gercek


def yukle(kodlar):
    parca = []
    for k in kodlar:
        d = R.dongu(k).merge(V.dosya_oku(RDW_DOSYA[k], ["LBXRDW"]).rename(columns={"LBXRDW": "rdw"}),
                             on="SEQN", how="left")
        parca.append(d)
    return pd.concat(parca, ignore_index=True)


def nhanes3():
    d = E.nhanes3()
    ek = N3.oku(E.N3_KLASOR, "lab", ["RWP", "PXP", "GGPSI"])
    ek.loc[ek.RWP >= 88888, "RWP"] = np.nan
    ek.loc[ek.PXP >= 8888, "PXP"] = np.nan
    ek.loc[ek.GGPSI >= 8888, "GGPSI"] = np.nan
    d = d.drop(columns=["ggt"]).merge(ek.rename(columns={"RWP": "rdw", "PXP": "tsat", "GGPSI": "ggt"}),
                                      on="SEQN", how="left")
    return d


def iii_mi(d):
    return d.dongu.astype(str).str.startswith("F").all()


def orneklem(ham, n_dongu, model):
    d = S.orneklem(ham, "retinol", "rdw", n_dongu).dropna(subset=["crp"])
    d = d[d.rdw > 0]
    iii = iii_mi(d)
    if model == "M2":
        d = d.dropna(subset=["wbc", "alkol", "alb", "ggt"])
        d = d[d.ggt > 0]
    if model == "S1":
        d = d[d.crp <= (CRP_ALT if iii else 5)]
    if model == "S2":
        d = d[d.egfr >= 60]
    if model == "DEMİR":
        d = d.dropna(subset=["tsat"])
        d = d[d.tsat > 0]
    if model == "S3":
        d = d.dropna(subset=["hb"])
        d = d[((d.kadin == 1) & (d.hb >= 12)) | ((d.kadin == 0) & (d.hb >= 13))]
    return d.reset_index(drop=True)


def tasarim(d, model):
    X, _, x, sadlar, t = S.tasarim(d, "retinol", "rdw")
    y = np.log(d.rdw.values)
    if model != "M0":
        if iii_mi(d):
            X["crp_orta"] = ((d.crp.values > CRP_ALT) & (d.crp.values < 10)).astype(float)
            X["crp_yuksek"] = (d.crp.values >= 10).astype(float)
        else:
            S.rcs_ekle(X, "crp", np.log(d.crp.values), S.DUGUM4)
    if model == "M2":
        X["wbc"] = d.wbc.values
        X["alkol"] = d.alkol.values
        X["alkol_var"] = (d.alkol.values > 0).astype(float)
        X["alb"] = d.alb.values
        X["log_ggt"] = np.log(d.ggt.values)
    if model == "DEMİR":
        S.rcs_ekle(X, "tsat", d.tsat.values.astype(float), S.DUGUM4)
    X = X[[c for c in X.columns if c == "sabit" or X[c].std() > 0]]
    return X, y, x, sadlar, t


def durum(r, kucul):
    sinif = S.sinif(r, r["p"])
    if sinif == "EŞİK/PLATO (alt kol)" and r["L"] < 0 and kucul < 0.5:
        return sinif, "EŞİK KALIR"
    if r["L_ust"] < 0:
        return sinif, "ZAYIFLADI"
    return sinif, "AÇIKLANDI"


def yuzde(v):
    return 100 * (np.exp(v) - 1)


def f(v, lo, hi):
    return f"{v:+.4f} ({lo:+.4f}/{hi:+.4f}) ≈ %{yuzde(v):+.1f}"


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    ozet = onkayit_denetle()
    cikti = sys.argv[1]
    os.makedirs(cikti, exist_ok=True)
    setler = [(ad, yukle(kod), n) for ad, (kod, n) in SETLER.items()] + [(D3, nhanes3(), 1)]
    satir, egri, sonuc = [], [], {}
    for set_adi, ham, n in setler:
        for m in MODELLER:
            d = orneklem(ham, n, m)
            if len(d) < 500:
                print(f"{set_adi} {m}: örneklem {len(d)}, çalıştırılmadı")
                sonuc[(set_adi, m)] = "VERİ YOK"
                continue
            r0 = H.olc(d, *tasarim(d, "M0"))
            r = r0 if m == "M0" else H.olc(d, *tasarim(d, m))
            kucul = 1 - r["L"] / r0["L"]
            sinif, dur = durum(r, kucul)
            sonuc[(set_adi, m)] = dur
            satir.append(dict(set=set_adi, model=m, kucul=kucul, L0=r0["L"], sinif=sinif, durum=dur,
                              **{k: v for k, v in r.items() if not k.startswith("_")}))
            if m in ("M0", "M1", "DEMİR"):
                for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
                    egri.append(dict(set=set_adi, model=m, x=xv, fark=est, alt=lo, ust=hi))
    t = pd.DataFrame(satir)
    t.to_csv(os.path.join(cikti, "retinol_rdw.csv"), index=False)
    pd.DataFrame(egri).to_csv(os.path.join(cikti, "retinol_rdw_egriler.csv"), index=False)

    print(f"Ön kayıt SHA-256 {ozet}")
    print("Retinol -> log RDW. L = f(P25)-f(P5), U = f(P95)-f(P75), %95 GA. Küçülme = 1 - L/L_M0 (aynı örneklem)")
    for _, s in t.iterrows():
        print(f"{s.set:12s} {s.model:5s} n={s.n:5d} p={s.p:.1e}  L {f(s.L, s.L_alt, s.L_ust)}  "
              f"U {f(s.U, s.U_alt, s.U_ust)}  küçülme %{100*s.kucul:+.0f}  P5-P25 {s.P5:.1f}-{s.P25:.1f}  "
              f"{s.sinif} -> {s.durum}")

    K, T = sonuc[("K 2003-2006", "M1")], sonuc[("T 2017-2018", "M1")]
    if K == "EŞİK KALIR" and T == "EŞİK KALIR":
        birincil = "İLTİHAPLA AÇIKLANMIYOR"
    elif K == "AÇIKLANDI" and T == "AÇIKLANDI":
        birincil = "İLTİHAPLA AÇIKLANIYOR"
    else:
        birincil = "KISMEN"
    d3 = sonuc[(D3, "M1")]
    bagimsiz = {"EŞİK KALIR": "BAĞIMSIZ SETTE DOĞRULANDI", "ZAYIFLADI": "YÖN TUTARLI",
                "AÇIKLANDI": "DOĞRULANMADI"}.get(d3, "VERİ YOK")
    demir = [sonuc[(s, "DEMİR")] for s in list(SETLER) + [D3] if sonuc[(s, "DEMİR")] != "VERİ YOK"]
    demir_karar = ("DEMİR DURUMUYLA AÇIKLANIYOR YA DA DEMİR ÜZERİNDEN İŞLİYOR"
                   if demir and sum(x == "AÇIKLANDI" for x in demir) >= len(demir) / 2
                   else "DEMİR DURUMUNDAN BAĞIMSIZ")
    makale = birincil == "İLTİHAPLA AÇIKLANMIYOR" and d3 == "EŞİK KALIR"
    print(f"\n1. Birincil karar (M1, K ve T): {birincil}  [K: {K}, T: {T}]")
    print(f"2. Bağımsız set NHANES III (M1): {d3} -> {bagimsiz}")
    print(f"3. Demir (DEMİR modeli, {len(demir)} set: {demir}): {demir_karar}")
    print(f"4. Makaleye girme koşulu: {'TUTTU' if makale else 'TUTMADI'}")
