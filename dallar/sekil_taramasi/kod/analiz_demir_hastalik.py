"""Retinol–hemoglobin ilişkisi demir durumu ve genel hastalıkla birlikte açıklanıyor mu? Plan: ../DEMIR_HASTALIK_plan.md

Kullanım (dal klasöründen):
    python -I kod/analiz_demir_hastalik.py ornek    # örneklem ve dağılımlar; hemoglobin ve RDW değerleri silinir
    python -I kod/analiz_demir_hastalik.py sahte    # bütün hat, UYDURMA hemoglobinle (kod kontrolü)
    python -I kod/analiz_demir_hastalik.py gercek   # gerçek analiz; plan ya da kod mühürle uyuşmazsa çalışmaz
Çıktı (gercek): sonuc/demir_hastalik.csv, sonuc/demir_hastalik_birlesik.csv; özet stdout'a.
"""
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import sekil as S  # noqa: E402
import analiz as A  # noqa: E402
import analiz_retinol_rdw as Q  # noqa: E402
import veri_demir_hastalik as D  # noqa: E402

DAL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUHUR = os.path.join(DAL, "DEMIR_HASTALIK_plan.sha256")
K, T, B, D3 = "K 2003-2006", "T 2017-2018", "B 1999-2002", "D3 1988-1994"
BIRLESIK = [T, B, D3]  # demirin bütün yetişkinlerde ölçüldüğü setler

# model -> (demir, albümin, hastalık); M1 = makaledeki birincil model (CRP düzeltmeli)
MODEL = {"M1": (0, 0, 0), "TAM": (1, 1, 1), "DEMIR": (1, 0, 0), "ALB": (0, 1, 0), "HASTALIK": (0, 0, 1)}


def yukle():
    return {K: (D.yukle(["C", "D"]), 2), T: (D.yukle(["J"]), 1), B: (D.yukle(["A", "B"]), 1), D3: (D.nhanes3(), 1)}


def orneklem(ham, n, ad):
    d = S.orneklem(ham, "retinol", "hb", n).dropna(subset=["crp", "rdw"] + D.SAGLIK_KOL)
    if ad in BIRLESIK:
        d = d.dropna(subset=D.DEMIR_KOL)
        d = d[(d.tsat > 0) & (d.ferritin > 0)]
    return d[(d.rdw > 0) & (d.wbc > 0)].reset_index(drop=True)


def taban(d):
    """M1: makaledeki birincil model."""
    X, _, x, sadlar, t = S.tasarim(d, "retinol", "hb")
    if Q.iii_mi(d):
        X["crp_orta"] = ((d.crp.values > Q.CRP_ALT) & (d.crp.values < 10)).astype(float)
        X["crp_yuksek"] = (d.crp.values >= 10).astype(float)
    else:
        S.rcs_ekle(X, "crp", np.log(d.crp.values), S.DUGUM4)
    return X, x, sadlar, t


def tasarim(d, demir=0, alb=0, hastalik=0):
    X, x, sadlar, t = taban(d)
    X = X.copy()
    if demir:
        S.rcs_ekle(X, "tsat", d.tsat.values.astype(float), S.DUGUM4)
        S.rcs_ekle(X, "fer", np.log(d.ferritin.values.astype(float)), S.DUGUM4)
    if alb:
        X["alb"] = d.alb.values
    if hastalik:
        X["log_wbc"] = np.log(d.wbc.values)
        for k in (2, 3, 4, 5):
            X[f"saglik_{k}"] = (d.saglik.values == k).astype(float)
        X["hastane"] = d.hastane.values
        for h in D.HASTALIK:
            X[h] = d[h].values
        for lo, hi in [(5, 10), (10, 20), (20, 1000)]:
            X[f"kayip_{lo}"] = ((d.kayip.values >= lo) & (d.kayip.values < hi)).astype(float)
    X = X[[c for c in X.columns if c == "sabit" or X[c].std() > 0]]
    return X, sadlar, t


def saglikli_demirli(d):
    """Sağlıklı (ana projenin SAGLIK_plan.md tanımı) ve demir deposu yeterli."""
    return ((d.saglik <= 3) & (d[D.HASTALIK].sum(axis=1) == 0) & (d.hastane == 0) & (d.alb >= 3.5) & (d.crp <= 10)
            & (d.kayip < 10) & (d.egfr >= 60) & (d.tsat >= 16) & (d.ferritin >= 30))


def olc(d, y, nokta, **ek):
    """nokta: (P5, P25, P75, P95), setin tam örnekleminden; bütün modellerde aynı retinol aralığı karşılaştırılır."""
    X, sadlar, t = tasarim(d, **ek)
    b, V, df, _ = A.anket_wls(X, y, d.w, d.strata, d.psu)
    P5, P25, P75, P95 = nokta
    wl, wu = S.fark_agirlik(t, P25, P5, sadlar), S.fark_agirlik(t, P95, P75, sadlar)
    ws = {s: 10 * (wl[s] / (P25 - P5) - wu[s] / (P95 - P75)) for s in sadlar}  # eğim farkı, her 10 µg/dL için
    F, p = S.wald_f(b, V, sadlar[1:], df)
    return {"n": len(d), "df": df, "p": p, "L": A.dogrusal_kombinasyon(b, V, df, wl),
            "U": A.dogrusal_kombinasyon(b, V, df, wu), "S": A.dogrusal_kombinasyon(b, V, df, ws)}


def birlestir(liste, agirlik_se):
    """Sabit ağırlık: M1'in ters varyansı; aynı ağırlık öteki modellere de uygulanır."""
    w = 1 / np.array(agirlik_se) ** 2
    b, se = np.array([t[0] for t in liste]), np.array([t[1] for t in liste])
    est, s = float((w @ b) / w.sum()), float(np.sqrt((w ** 2) @ (se ** 2)) / w.sum())
    return est, s, est - 1.96 * s, est + 1.96 * s, 2 * stats.norm.sf(abs(est / s))


def karar(m1, tam):
    """m1, tam: birleşik alt kol."""
    az = 1 - tam[0] / m1[0] < 0.5
    if tam[2] > 0 and az:
        return "KALIYOR"
    if tam[2] <= 0 and not az:
        return "AÇIKLANIYOR"
    return "KISMEN"


def karar_saglikli(m1, r):
    if r[2] > 0:
        return "SAĞLIKLI VE DEMİRİ YETERLİ OLANLARDA DA VAR"
    return "YÖN AYNI, KESİN DEĞİL" if r[0] >= 0.5 * m1[0] else "SAĞLIKLI VE DEMİRİ YETERLİ OLANLARDA GÖRÜLMÜYOR"


def analiz(ornekler, y_ler, modeller=tuple(MODEL) + ("R",)):
    """ornekler: {set: d}; y_ler: {set: y}. R = M1, yalnız sağlıklı ve demiri yeterli olanlar."""
    sonuc = {}
    for ad, d in ornekler.items():
        nokta = np.percentile(d.retinol.values, [5, 25, 75, 95])
        y = y_ler[ad]
        for m in modeller:
            if m == "R":
                if ad not in BIRLESIK:
                    continue
                ms = saglikli_demirli(d).values
                r = olc(d[ms].reset_index(drop=True), y[ms], nokta)
            else:
                demir, alb, has = MODEL[m]
                if demir and ad not in BIRLESIK:
                    continue
                r = olc(d, y, nokta, demir=demir, alb=alb, hastalik=has)
            sonuc[ad, m] = r
        if ad not in BIRLESIK and "TAM" in modeller:  # K: demir yok, albümin + hastalık
            sonuc[ad, "ALB+HASTALIK"] = olc(d, y, nokta, alb=1, hastalik=1)
    bir = {}
    for m in modeller:
        for o in ("L", "U", "S"):
            ref = m if m == "R" else "M1"
            bir[m, o] = birlestir([sonuc[a, m][o] for a in BIRLESIK], [sonuc[a, ref][o][1] for a in BIRLESIK])
    return sonuc, bir


def f(t, k=3):
    return f"{t[0]:+.{k}f} ({t[2]:+.{k}f} / {t[3]:+.{k}f})"


def yaz(sonuc, bir, sonuc_ad):
    print(f"\n== {sonuc_ad}. L = f(P25)-f(P5), U = f(P95)-f(P75), S = alt ve üst eğim farkı (her 10 µg/dL)")
    for m in list(MODEL) + ["R"]:
        kuc = "" if m in ("M1", "R") else f"  küçülme %{100 * (1 - bir[m, 'L'][0] / bir['M1', 'L'][0]):.0f}"
        print(f"{m:9s} BİRLEŞİK L {f(bir[m, 'L'])} p={bir[m, 'L'][4]:.1e}  U {f(bir[m, 'U'])}  S {f(bir[m, 'S'])}{kuc}")
        for ad in BIRLESIK:
            r = sonuc[ad, m]
            print(f"     {ad:13s} n={r['n']:5d} p={r['p']:.1e}  L {f(r['L'])}  U {f(r['U'])}  S {f(r['S'])}")
    print("2003-2006 (demir ölçümü yalnız 20-59 yaş kadınlarda; karara girmez)")
    for m in ("M1", "ALB", "HASTALIK", "ALB+HASTALIK"):
        r = sonuc[K, m]
        print(f"     {m:13s} n={r['n']:5d} p={r['p']:.1e}  L {f(r['L'])}  U {f(r['U'])}  S {f(r['S'])}")


def tablo(sonuc, bir, ad):
    s1 = [dict(sonuc=ad, set=a, model=m, n=r["n"], df=r["df"], p=r["p"],
               **{f"{o}{e}": r[o][i] for o in "LUS" for e, i in (("", 0), ("_se", 1), ("_alt", 2), ("_ust", 3))})
          for (a, m), r in sonuc.items()]
    s2 = [dict(sonuc=ad, model=m, olcu=o, tahmin=v[0], se=v[1], alt=v[2], ust=v[3], p=v[4],
               kucul=np.nan if m in ("M1", "R") else 1 - v[0] / bir["M1", o][0]) for (m, o), v in bir.items()]
    return s1, s2


def ornek_yaz(ornekler):
    print("Örneklem ve göstergeler; hemoglobin ve RDW değerleri okunduktan sonra silindi (yalnız eksiklik için kullanıldı)")
    for ad, d in ornekler.items():
        g = pd.cut(d.retinol, np.percentile(d.retinol, [0, 5, 25, 75, 95, 100]), include_lowest=True,
                   labels=["<P5", "P5-25", "P25-75", "P75-95", ">P95"])
        r = saglikli_demirli(d) if ad in BIRLESIK else pd.Series(False, index=d.index)
        print(f"\n{ad}: n={len(d)}, sağlıklı ve demiri yeterli n={int(r.sum())} "
              f"(retinol < P25 olan {int((r & (d.retinol < np.percentile(d.retinol, 25))).sum())})")
        st = {"albümin g/dL": d.alb, "sağlığı orta/kötü %": 100 * (d.saglik >= 4), "hastane yatışı %": 100 * d.hastane,
              "herhangi hastalık %": 100 * (d[D.HASTALIK].sum(axis=1) > 0), "kilo kaybı >=%10 %": 100 * (d.kayip >= 10),
              "transferrin doy. < 16 %": 100 * (d.tsat < 16).where(d.tsat.notna()),
              "ferritin < 30 %": 100 * (d.ferritin < 30).where(d.ferritin.notna())}
        for k, v in st.items():
            v = v.astype(float)
            if v.notna().mean() < 0.9:
                continue
            ort = [np.average(v[(g == q) & v.notna()], weights=d.w[(g == q) & v.notna()]) for q in g.cat.categories]
            print(f"  {k:26s}", "  ".join(f"{q} {o:5.1f}" for q, o in zip(g.cat.categories, ort)))


def sahte(ornekler, tohum=20261215, tekrar=30):
    rng = np.random.default_rng(tohum)
    for ad, etki, kar in [("A: retinolün etkisi yok; demir, albümin ve hastalık hemoglobini güçlü etkiliyor", 0.0, 1.0),
                          ("B: gerçek alt uç etkisi +0,30 g/dL; demir ve hastalık etkisiz", 0.3, 0.0),
                          ("C: ikisi birden", 0.3, 1.0)]:
        top = {"M1": [], "TAM": [], "R": []}
        kr = []
        for _ in range(tekrar):
            y = {}
            for a, d in ornekler.items():
                p5, p25 = np.percentile(d.retinol, [5, 25])
                yuk = (0.6 * np.log(d.tsat.clip(lower=1).fillna(25) / 25) + 0.25 * np.log(d.ferritin.clip(lower=1).fillna(60) / 60)
                       + 0.9 * (d.alb - 4.2) - 0.3 * (d.saglik >= 4) - 0.3 * d.hastane - 0.3 * (d.kayip >= 20))
                y[a] = (14 + etki * np.clip((d.retinol - p5) / (p25 - p5), 0, 1) + kar * yuk + rng.normal(0, 1.2, len(d))).values
            _, bir = analiz({a: ornekler[a] for a in BIRLESIK}, y, ("M1", "TAM", "R"))
            for m in top:
                top[m].append(bir[m, "L"][0])
            kr.append(karar(bir["M1", "L"], bir["TAM", "L"]))
        print(f"{ad}\n   ortalama L: M1 {np.mean(top['M1']):+.3f}, TAM {np.mean(top['TAM']):+.3f} (SS {np.std(top['TAM']):.3f}), "
              f"R {np.mean(top['R']):+.3f} (SS {np.std(top['R']):.3f}); kararlar {pd.Series(kr).value_counts().to_dict()}")


def muhur_kontrol():
    for satir in open(MUHUR, encoding="utf-8"):
        h, yol = satir.split()
        if hashlib.sha256(open(os.path.join(DAL, yol), "rb").read()).hexdigest() != h:
            sys.exit(f"Mühür uyuşmuyor: {yol}. Çalıştırılmadı.")
    print("Plan ve kod mühürle eşleşti")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    mod = sys.argv[1] if len(sys.argv) > 1 else "ornek"
    if mod == "gercek":
        muhur_kontrol()
    O = {a: orneklem(h, n, a) for a, (h, n) in yukle().items()}
    if mod != "gercek":
        for d in O.values():
            d.drop(columns=["hb", "rdw"], inplace=True)
            d["hb"] = 0.0  # tasarım işlevi sütunu ister, değeri kullanılmaz
    if mod == "ornek":
        ornek_yaz(O)
    elif mod == "sahte":
        sahte(O)
    elif mod == "gercek":
        t1, t2 = [], []
        for ad, y in [("hemoglobin (g/dL)", lambda d: d.hb.values.astype(float)),
                      ("log RDW (≈ yüzde/100)", lambda d: np.log(d.rdw.values.astype(float)))]:
            sonuc, bir = analiz(O, {a: y(d) for a, d in O.items()})
            yaz(sonuc, bir, ad)
            s1, s2 = tablo(sonuc, bir, ad.split()[0] if ad.startswith("hemo") else "rdw")
            t1 += s1
            t2 += s2
            if ad.startswith("hemoglobin"):
                k1, k2 = karar(bir["M1", "L"], bir["TAM", "L"]), karar_saglikli(bir["M1", "L"], bir["R", "L"])
        pd.DataFrame(t1).to_csv(os.path.join(DAL, "sonuc", "demir_hastalik.csv"), index=False)
        pd.DataFrame(t2).to_csv(os.path.join(DAL, "sonuc", "demir_hastalik_birlesik.csv"), index=False)
        print(f"\nBİRİNCİL KARAR (TAM): {k1}\nİKİNCİL KARAR (R): {k2}")
