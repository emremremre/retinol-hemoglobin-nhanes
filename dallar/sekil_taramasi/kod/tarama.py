"""Şekil taraması: keşif (2003-2006) + aday tekrarları. Ön kayıt: ../HIPOTEZ_onkayit.md

Kullanım: python -I tarama.py <cikti_klasoru>
Çıktılar: kesif.csv, tekrar.csv, egriler.csv; özet stdout'a.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402
import veri_yukle as V  # noqa: E402

BIYO = ["vic", "vitd", "fol", "b12", "bkar", "retinol", "atoc"]
SONUC = ["ua", "crp", "alt", "hba1c", "egfr", "hb"]
CIFTLER = [(b, o) for b in BIYO for o in SONUC if (b, o) != ("b12", "crp")]
POZ = ("vic", "ua")
KONTROL = ("ferritin", "hb")


def bh(p):
    p = np.asarray(p)
    n = len(p)
    sira = np.argsort(p)
    q = np.empty(n)
    onceki = 1.0
    for i in range(n - 1, -1, -1):
        j = sira[i]
        onceki = min(onceki, p[j] * n / (i + 1))
        q[j] = onceki
    return q


def holm(p):
    p = np.asarray(p)
    n = len(p)
    sira = np.argsort(p)
    out = np.empty(n)
    en = 0.0
    for i, j in enumerate(sira):
        en = max(en, min(1.0, (n - i) * p[j]))
        out[j] = en
    return out


def tablo_satiri(b, o, set_adi, r):
    return {k: v for k, v in dict(biyo=b, sonuc=o, set=set_adi, **r).items() if not k.startswith("_")}


def calistir_set(b, o, kodlar, kontrol=False):
    ham = V.yukle(kodlar)
    d = S.orneklem(ham, b, o, len(kodlar), kontrol)
    return S.analiz(d, b, o, kontrol)


def f(v, lo, hi):
    return f"{v:+.3f} ({lo:+.3f}/{hi:+.3f})"


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    cikti = sys.argv[1]
    os.makedirs(cikti, exist_ok=True)

    # 1) Keşif
    sonuc, ham_r = [], {}
    for b, o in CIFTLER:
        r = calistir_set(b, o, S.KESIF)
        ham_r[(b, o)] = r
        sonuc.append(tablo_satiri(b, o, "2003-2006", r))
    k = pd.DataFrame(sonuc)
    k["q"] = bh(k.p.values)
    k["sinif"] = [S.sinif(r, q) for r, q in zip(k.to_dict("records"), k.q)]
    k["aday"] = [S.aday_mi(s, a) for s, a in zip(k.sinif, k.sapma_sd)]
    k["rol"] = ["pozitif kontrol" if (b, o) == POZ else "" for b, o in zip(k.biyo, k.sonuc)]

    rk = calistir_set(*KONTROL, S.KESIF, kontrol=True)
    ham_r[KONTROL] = rk
    kont = tablo_satiri(*KONTROL, "2003-2006", rk)
    kont.update(q=np.nan, sinif=S.sinif(rk, rk["p"]), aday=False, rol="bilinen eşik kontrolü (FDR dışı)")
    k = pd.concat([k, pd.DataFrame([kont])], ignore_index=True)
    k.to_csv(os.path.join(cikti, "kesif.csv"), index=False)

    print("KEŞİF (2003-2006). L = f(P25)-f(P5), U = f(P95)-f(P75), analiz ölçeğinde, %95 GA")
    print(f"{'çift':16s} {'n':>5s} {'F':>6s} {'p':>9s} {'q':>9s} {'L':>26s} {'U':>26s} {'sapma':>6s}  sınıf")
    for _, s in k.sort_values("p").iterrows():
        isaret = " *ADAY*" if s.aday else ""
        print(f"{s.biyo + '~' + s.sonuc:16s} {s.n:5d} {s.F:6.2f} {s.p:9.2e} {s.q:9.2e} "
              f"{f(s.L, s.L_alt, s.L_ust):>26s} {f(s.U, s.U_alt, s.U_ust):>26s} {s.sapma_sd:6.3f}  {s.sinif}{isaret} {s.rol}")

    # 2) Tekrar: adaylar + iki kontrol
    adaylar = k[k.aday & (k.rol == "")]
    hedef = [(s.biyo, s.sonuc) for _, s in adaylar.iterrows()]
    tek = []
    for b, o in hedef + [POZ, KONTROL]:
        kodlar = S.TEKRAR[b]
        r = calistir_set(b, o, kodlar, kontrol=(b, o) == KONTROL)
        ham_r[(b, o, "tekrar")] = r
        tek.append(tablo_satiri(b, o, "+".join(kodlar), r))
    t = pd.DataFrame(tek)
    n_aday = len(hedef)
    t["p_holm"] = np.nan
    if n_aday:
        t.loc[: n_aday - 1, "p_holm"] = holm(t.p.values[:n_aday])
    t.loc[n_aday:, "p_holm"] = t.p.values[n_aday:]  # kontroller Holm ailesine girmez
    kararlar, kesif_sinif = [], []
    for i, s in t.iterrows():
        ks = k[(k.biyo == s.biyo) & (k.sonuc == s.sonuc)].iloc[0]
        kesif_sinif.append(ks.sinif)
        if ks.sinif in ("TERS U", "U") or ks.sinif.startswith("EŞİK"):
            kararlar.append(S.tekrar_karar(ks, ks.sinif, s, s.p_holm))
        else:
            kararlar.append("(keşifte aday değil)")
    t["kesif_sinif"] = kesif_sinif
    t["tekrar_sinif"] = [S.sinif(r, q) for r, q in zip(t.to_dict("records"), t.p_holm)]
    t["karar"] = kararlar
    t.to_csv(os.path.join(cikti, "tekrar.csv"), index=False)

    print(f"\nTEKRAR ({n_aday} aday, Holm; kontroller ayrı)")
    for _, s in t.iterrows():
        print(f"{s.biyo + '~' + s.sonuc:16s} {s.set:5s} n={s.n:5d} p={s.p:.2e} p_holm={s.p_holm:.2e} "
              f"L {f(s.L, s.L_alt, s.L_ust)}  U {f(s.U, s.U_alt, s.U_ust)}  sapma {s.sapma_sd:.3f}  "
              f"keşif: {s.kesif_sinif} -> tekrar sınıfı: {s.tekrar_sinif} => {s.karar}")

    # 3) Eğriler (şekil verisi): adaylar + kontroller, keşif ve tekrar
    satir = []
    for b, o in hedef + [POZ, KONTROL]:
        for etiket, r in [("kesif", ham_r[(b, o)]), ("tekrar", ham_r[(b, o, "tekrar")])]:
            g = np.linspace(r["P5"], r["P95"], 40)
            for xv, est, lo, hi in S.egri(r, g):
                satir.append(dict(biyo=b, sonuc=o, set=etiket, x=xv, fark=est, alt=lo, ust=hi,
                                  log_x=b in S.LOG_BIYO, log_y=o in S.LOG_SONUC))
    pd.DataFrame(satir).to_csv(os.path.join(cikti, "egriler.csv"), index=False)
    print(f"\nKeşif: {len(CIFTLER)} çift, q<0,05: {(k.q < 0.05).sum()}, aday (kontroller hariç): {n_aday}")
