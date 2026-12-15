"""SONRADAN (ön kayıtsız) analizler, fırsat dalının bağımsız literatür taramasından gelen önerilerle (11.12.2026).

1. Zhou ve ark. 2023 (medRxiv 10.1101/2023.06.02.23290861) doğrusal eğimini aynı veride yeniden üretmek:
   Hb ~ retinol (doğrusal), 15 yaş ve üstü, gebe olmayan; yaş, cinsiyet, etnik köken, gelir/yoksulluk oranı,
   log kotinin, döngü düzeltmeli. Keşif 1999-2002, tekrar 2003-2006 (Zhou'nun ayrımı). Zhou demir takviyesini de
   düzeltmiş; burada yerine "herhangi bir takviye" (DSD010) ile ikinci bir model var.
2. Demir durumuna göre katman: retinol -> Hb ve retinol -> log RDW, M1 (CRP düzeltmeli) modeli, yalnız transferrin
   doygunluğu >= %16 olanlarda (demir eksikliği olmayanlar). NHANES III'te ek olarak ferritin >= 30 ng/mL ve CRP
   tespit sınırı altı. 2003-2006'da demir paneli yalnız 20-59 yaş kadınlarda.
3. NHANES III'te eGFR >= 60 duyarlılık analizi (retinol -> Hb; 1999-2018 setlerinde ön kayıtlı S2 olarak yapılmıştı).

Kullanım: python -I sonradan_zhou_demir.py <cikti_klasoru>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402
import analiz as A  # noqa: E402
import analiz_retinol_hb as H  # noqa: E402
import analiz_retinol_rdw as Q  # noqa: E402
import veri_yukle_ret_ek as E  # noqa: E402
import nhanes3_oku as N3  # noqa: E402

T_KRIT = {}


def zhou(kodlar, agirlik_bol, takviye):
    ham = E.yukle(kodlar) if takviye else Q.yukle(kodlar)
    d = ham[(ham.yas >= 15) & (~ham.gebe)].copy()
    d["w"] = d.w_mec / agirlik_bol
    gerek = ["hb", "retinol", "yas", "kadin", "etnik", "pir", "kot", "strata", "psu"] + (["tak_any"] if takviye else [])
    d = d.dropna(subset=gerek)
    d = d[(d.w > 0) & (d.retinol > 0)].reset_index(drop=True)
    X = pd.DataFrame({"sabit": 1.0, "retinol": d.retinol.values, "yas": d.yas.values, "kadin": d.kadin.values,
                      "pir": d.pir.values, "log_kot": np.log(d.kot.clip(lower=0.011).values)})
    for e in [1, 2, 4, 5]:
        X[f"etnik_{e}"] = (d.etnik.values == e).astype(float)
    for k in sorted(d.dongu.unique())[1:]:
        X[f"dongu_{k}"] = (d.dongu.values == k).astype(float)
    if takviye:
        X["tak_any"] = d.tak_any.values
    bet, Vc, df, _ = A.anket_wls(X, d.hb.values.astype(float), d.w, d.strata, d.psu)
    est, se, lo, hi = A.dogrusal_kombinasyon(bet, Vc, df, {"retinol": 1.0})[:4]
    return dict(n=len(d), beta=est, alt=lo, ust=hi, df=df)


def nhanes3_demir():
    d = Q.nhanes3()
    fr = N3.oku(E.N3_KLASOR, "lab", ["FRP"])
    fr.loc[fr.FRP >= 8888, "FRP"] = np.nan
    return d.merge(fr.rename(columns={"FRP": "ferritin"}), on="SEQN", how="left")


def tasarim(d, sonuc):
    """M1: K/T/B'de log CRP spline, NHANES III'te CRP kategorileri."""
    X, _, x, sadlar, t = S.tasarim(d, "retinol", "hb")
    if Q.iii_mi(d):
        X["crp_orta"] = ((d.crp.values > Q.CRP_ALT) & (d.crp.values < 10)).astype(float)
        X["crp_yuksek"] = (d.crp.values >= 10).astype(float)
    else:
        S.rcs_ekle(X, "crp", np.log(d.crp.values), S.DUGUM4)
    X = X[[c for c in X.columns if c == "sabit" or X[c].std() > 0]]
    y = np.log(d.rdw.values) if sonuc == "rdw" else d.hb.values.astype(float)
    return X, y, x, sadlar, t


def katman(ham, n, sonuc, kosul):
    d = S.orneklem(ham, "retinol", sonuc, n).dropna(subset=["crp"])
    if sonuc == "rdw":
        d = d[d.rdw > 0]
    d = d[kosul(d)].reset_index(drop=True)
    if len(d) < 500:
        return None
    return H.olc(d, *tasarim(d, sonuc))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    cikti = sys.argv[1]
    satir = []
    print("SONRADAN. 1) Zhou 2023 eğiminin yeniden üretimi: Hb (g/dL) ~ retinol (µg/dL), doğrusal. Zhou: β = 0,009")
    for ad, kodlar, bol in [("keşif 1999-2002", ["A", "B"], 1), ("tekrar 2003-2006", ["C", "D"], 2)]:
        for tak in (False, True):
            r = zhou(kodlar, bol, tak)
            etiket = "+ takviye" if tak else "temel"
            satir.append(dict(analiz="zhou", set=ad, model=etiket, **r))
            print(f"  {ad:17s} {etiket:9s} n={r['n']:5d}  β = {r['beta']:.4f} ({r['alt']:.4f}/{r['ust']:.4f})")

    print("\n2) Demir durumuna göre katman, M1. L = f(P25)-f(P5); Hb g/dL, RDW log birim (≈ yüzde/100)")
    setler = [(ad, Q.yukle(kod), n) for ad, (kod, n) in Q.SETLER.items()] + [(Q.D3, nhanes3_demir(), 1)]
    katmanlar = [("hepsi", lambda d: np.ones(len(d), bool)),
                 ("TSAT ≥ %16", lambda d: d.tsat >= 16),
                 ("TSAT < %16", lambda d: d.tsat < 16),
                 ("ferritin ≥ 30 ve CRP tespit altı", lambda d: (d.get("ferritin", pd.Series(np.nan, index=d.index)) >= 30)
                  & (d.crp <= Q.CRP_ALT)),
                 ("eGFR ≥ 60", lambda d: d.egfr >= 60)]
    for set_adi, ham, n in setler:
        for sonuc in ("hb", "rdw"):
            for k_ad, kosul in katmanlar:
                if k_ad.startswith("ferritin") and not set_adi.startswith("D3"):
                    continue
                if k_ad == "eGFR ≥ 60" and not (set_adi.startswith("D3") and sonuc == "hb"):
                    continue
                r = katman(ham, n, sonuc, kosul)
                if r is None:
                    print(f"  {set_adi:12s} {sonuc:3s} {k_ad:32s} örneklem < 500")
                    continue
                snf = S.sinif(r, r["p"])
                satir.append(dict(analiz="katman", set=set_adi, model=f"{sonuc} | {k_ad}", n=r["n"], L=r["L"],
                                  L_alt=r["L_alt"], L_ust=r["L_ust"], U=r["U"], U_alt=r["U_alt"], U_ust=r["U_ust"],
                                  p=r["p"], sinif=snf))
                print(f"  {set_adi:12s} {sonuc:3s} {k_ad:32s} n={r['n']:5d} p={r['p']:.1e}  "
                      f"L {r['L']:+.3f} ({r['L_alt']:+.3f}/{r['L_ust']:+.3f})  U {r['U']:+.3f} ({r['U_alt']:+.3f}/{r['U_ust']:+.3f})  {snf}")
    pd.DataFrame(satir).to_csv(os.path.join(cikti, "sonradan_zhou_demir.csv"), index=False)
