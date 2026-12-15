"""Retinol–hemoglobin eşiği: takviye, alt gruplar ve NHANES III. Ön kayıt: ../HIPOTEZ_retinol_hb_ek_onkayit.md

Kullanım: python -I analiz_retinol_hb_ek.py <cikti_klasoru>
Ön kayıt dosyası kayıtlı SHA-256 ile eşleşmezse çalışmaz.
Çıktılar: retinol_hb_ek.csv, retinol_hb_ek_hetero.csv, retinol_hb_ek_egriler.csv; özet stdout'a.
"""
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sekil as S  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import veri_yukle_ret_ek as E  # noqa: E402
import analiz_retinol_hb as H  # noqa: E402
import analiz as A  # noqa: E402

DAL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ONKAYIT = os.path.join(DAL, "HIPOTEZ_retinol_hb_ek_onkayit.md")
ONKAYIT_SHA = os.path.join(DAL, "HIPOTEZ_retinol_hb_ek_onkayit.sha256")
CRP_ALT = 2.15  # mg/L; NHANES III'te tespit sınırı altı 0,21 mg/dL = 2,1 mg/L olarak kodlu

ALT_GRUPLAR = [("erkek", lambda d: d.kadin == 0), ("kadın", lambda d: d.kadin == 1),
               ("20-49", lambda d: d.yas <= 49), ("50+", lambda d: d.yas >= 50)]


def onkayit_denetle():
    beklenen = open(ONKAYIT_SHA, encoding="utf-8").read().split()[0]
    gercek = hashlib.sha256(open(ONKAYIT, "rb").read()).hexdigest()
    if beklenen != gercek:
        sys.exit(f"Ön kayıt değişmiş: kayıtlı {beklenen}, dosya {gercek}. Çalışmıyor.")
    return gercek


def sabitleri_at(X):
    return X[[c for c in X.columns if c == "sabit" or X[c].std() > 0]]


def tasarim(d, model):
    """K/T/B için M0/M1 (analiz_retinol_hb), D3 için M0-III/M1-III; ek sütunlar model adına göre."""
    iii = d.dongu.astype(str).str.startswith("F").all()
    if iii:
        X, y, x, sadlar, t = S.tasarim(d, "retinol", "hb")
        if model != "M0":
            X["crp_orta"] = ((d.crp.values > CRP_ALT) & (d.crp.values < 10)).astype(float)
            X["crp_yuksek"] = (d.crp.values >= 10).astype(float)
    else:
        X, y, x, sadlar, t = H.tasarim(d, "M0" if model == "M0" else "M1")
    if model == "TAK1":
        X["tak_any"] = d.tak_any.values
    if model == "TAK2":
        X["tak_A"] = d.tak_A.values
    if model == "M2":
        X["wbc"] = d.wbc.values
        X["alkol"] = d.alkol.values
        X["alkol_var"] = (d.alkol.values > 0).astype(float)
        X["alb"] = d.alb.values
    return sabitleri_at(X), y, x, sadlar, t


def orneklem(ham, n_dongu, model, alt=None):
    d = S.orneklem(ham, "retinol", "hb", n_dongu).dropna(subset=["crp"])
    if model in ("TAK1", "TAK0"):
        d = d.dropna(subset=["tak_any"])
    if model == "TAK0":
        d = d[d.tak_any == 0]
    if model == "TAK2":
        d = d.dropna(subset=["tak_A"])
    if model == "S1":
        d = d[d.crp <= CRP_ALT]
    if model == "M2":
        d = d.dropna(subset=["wbc", "alkol", "alb"])
    if alt is not None:
        d = d[alt(d)]
    return d.reset_index(drop=True)


def calistir(set_adi, ham, n, model, alt_ad=None, alt=None):
    d = orneklem(ham, n, model, alt)
    r0 = H.olc(d, *tasarim(d, "M0"))
    r = r0 if model == "M0" else H.olc(d, *tasarim(d, model))
    kucul = 1 - r["L"] / r0["L"]
    sinif, dur = H.durum(r, kucul)
    return dict(set=set_adi, model=model, alt=alt_ad or "hepsi", kucul=kucul, L0=r0["L"], sinif=sinif, durum=dur,
                **{k: v for k, v in r.items() if not k.startswith("_")}), r


def hetero(set_adi, ham, n, ad, g_fn):
    """Tam M1 örnekleminde grup × retinol spline etkileşimi; alt kol farkı (grup 1 − grup 0)."""
    d = orneklem(ham, n, "M1")
    X, y, x, sadlar, t = tasarim(d, "M1")
    g = g_fn(d).astype(float).values
    if "kadin" not in X.columns or ad != "kadın − erkek":
        X["grup"] = g
    gs = []
    for s in sadlar:
        X[f"g_{s}"] = g * X[s].values
        gs.append(f"g_{s}")
    bet, Vc, df, _ = A.anket_wls(X, y, d.w, d.strata, d.psu)
    P5, P25 = np.percentile(x, [5, 25])
    est, se, lo, hi, p = A.dogrusal_kombinasyon(bet, Vc, df, S.fark_agirlik(t, P25, P5, gs))
    return dict(set=set_adi, karsilastirma=ad, fark=est, alt=lo, ust=hi, p=p, n=len(d), df=df)


def f(v, lo, hi):
    return f"{v:+.3f} ({lo:+.3f}/{hi:+.3f})"


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sha = onkayit_denetle()
    cikti = sys.argv[1]
    os.makedirs(cikti, exist_ok=True)
    print(f"Ön kayıt SHA-256 eşleşti: {sha}")
    satir, het, egri = [], [], []

    setler = dict(H.SETLER)
    for set_adi, (kodlar, n) in setler.items():
        ham = E.yukle(kodlar)
        for m in ["M1", "TAK1", "TAK2", "TAK0"]:
            s, r = calistir(set_adi, ham, n, m)
            satir.append(s)
            if m == "TAK0":
                for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
                    egri.append(dict(set=set_adi, model=m, alt="hepsi", x=xv, fark=est, alt_s=lo, ust=hi))
        for ad, fn in ALT_GRUPLAR:
            s, r = calistir(set_adi, ham, n, "M1", ad, fn)
            satir.append(s)
            for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
                egri.append(dict(set=set_adi, model="M1", alt=ad, x=xv, fark=est, alt_s=lo, ust=hi))
        het.append(hetero(set_adi, ham, n, "kadın − erkek", lambda d: d.kadin == 1))
        het.append(hetero(set_adi, ham, n, "50+ − 20-49", lambda d: d.yas >= 50))

    D3 = "D3 1988-1994"
    h3 = E.nhanes3()
    for m in ["M0", "M1", "S1", "TAK1", "M2"]:
        s, r = calistir(D3, h3, 1, m)
        satir.append(s)
        if m in ("M0", "M1", "S1"):
            for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
                egri.append(dict(set=D3, model=m, alt="hepsi", x=xv, fark=est, alt_s=lo, ust=hi))
    for ad, fn in ALT_GRUPLAR:
        s, r = calistir(D3, h3, 1, "M1", ad, fn)
        satir.append(s)
        for xv, est, lo, hi in S.egri(r, np.linspace(r["P5"], r["P95"], 40)):
            egri.append(dict(set=D3, model="M1", alt=ad, x=xv, fark=est, alt_s=lo, ust=hi))
    het.append(hetero(D3, h3, 1, "kadın − erkek", lambda d: d.kadin == 1))
    het.append(hetero(D3, h3, 1, "50+ − 20-49", lambda d: d.yas >= 50))

    t = pd.DataFrame(satir)
    t.to_csv(os.path.join(cikti, "retinol_hb_ek.csv"), index=False)
    th = pd.DataFrame(het)
    th.to_csv(os.path.join(cikti, "retinol_hb_ek_hetero.csv"), index=False)
    pd.DataFrame(egri).to_csv(os.path.join(cikti, "retinol_hb_ek_egriler.csv"), index=False)

    print("Retinol -> hemoglobin. L = f(P25)-f(P5), U = f(P95)-f(P75), g/dL, %95 GA. Küçülme = 1 - L/L_M0 (aynı örneklem)")
    for _, s in t.iterrows():
        print(f"{s.set:12s} {s.model:4s} {s.alt:6s} n={s.n:5d} p={s.p:.1e}  L {f(s.L, s.L_alt, s.L_ust)}  "
              f"U {f(s.U, s.U_alt, s.U_ust)}  küçülme %{100*s.kucul:+.0f}  P5-P25 {s.P5:.1f}-{s.P25:.1f}  {s.sinif} -> {s.durum}")
    print("\nHeterojenlik (alt kol farkı, tam örneklemin P5-P25'i):")
    for _, s in th.iterrows():
        print(f"{s.set:12s} {s.karsilastirma:14s} fark {f(s.fark, s.alt, s.ust)}  p={s.p:.3f}")

    def dur(set_adi, model, alt="hepsi"):
        return t[(t.set == set_adi) & (t.model == model) & (t.alt == alt)].durum.iloc[0]

    K, T, B = list(setler)
    tk, tt = dur(K, "TAK1"), dur(T, "TAK1")
    if tk == "EŞİK KALIR" and tt == "EŞİK KALIR":
        a_karar = "TAKVİYEYLE AÇIKLANMIYOR"
    elif tk == "AÇIKLANDI" and tt == "AÇIKLANDI":
        a_karar = "TAKVİYEYLE AÇIKLANIYOR"
    else:
        a_karar = "KISMEN"
    print(f"\n(a) Takviye, birincil (TAK1, K ve T): {a_karar}  [K: {tk}, T: {tt}; B: {dur(B, 'TAK1')}]")
    if dur(K, "TAK0") == "AÇIKLANDI" and dur(B, "TAK0") == "AÇIKLANDI":
        print("    Ek: takviye kullanmayanlarda görülmüyor (TAK0, K ve B AÇIKLANDI)")
    print(f"    TAK2: K {dur(K, 'TAK2')}, T {dur(T, 'TAK2')}, B {dur(B, 'TAK2')}; "
          f"TAK0: K {dur(K, 'TAK0')}, T {dur(T, 'TAK0')}, B {dur(B, 'TAK0')}")

    alt_dur = {ad: (dur(K, "M1", ad), dur(B, "M1", ad)) for ad, _ in ALT_GRUPLAR}
    if all(k != "AÇIKLANDI" and b != "AÇIKLANDI" for k, b in alt_dur.values()):
        b_karar = "TUTARLI"
    elif any(k == "AÇIKLANDI" and b == "AÇIKLANDI" for k, b in alt_dur.values()):
        b_karar = "BİR ALT GRUBA SINIRLI"
    else:
        b_karar = "BELİRSİZ"
    print(f"(b) Alt gruplar (M1, K ve B): {b_karar}  {alt_dur}")
    for ad in ["kadın − erkek", "50+ − 20-49"]:
        pk = th[(th.set == K) & (th.karsilastirma == ad)].iloc[0]
        pb = th[(th.set == B) & (th.karsilastirma == ad)].iloc[0]
        etki = "ETKİ DEĞİŞTİRİCİ VAR" if pk.p < 0.05 and pb.p < 0.05 else "anlamlı fark yok"
        print(f"    Heterojenlik {ad}: {etki} (K p={pk.p:.3f}, fark {pk.fark:+.3f}; B p={pb.p:.3f}, fark {pb.fark:+.3f})")

    d3 = dur(D3, "M1")
    c_karar = {"EŞİK KALIR": "dördüncü bağımsız sette doğrulandı",
               "ZAYIFLADI": "yön tutarlı, eşik biçimi doğrulanamadı", "AÇIKLANDI": "doğrulanmadı"}[d3]
    print(f"(c) NHANES III (M1-III): {d3} -> {c_karar}")

    genel = a_karar != "TAKVİYEYLE AÇIKLANIYOR" and b_karar != "BİR ALT GRUBA SINIRLI" and c_karar != "doğrulanmadı"
    print(f"\nGenel: yayın adayı olarak {'KALIYOR' if genel else 'KALMIYOR'}")
