"""Geniş şekil taraması (ön kayıt: ../HIPOTEZ_genis_onkayit.md, SHA-256 ../HIPOTEZ_genis_onkayit.sha256).

Kullanım: python -I genis_tarama.py <cikti_klasoru> [--sentetik]
  --sentetik: değişkenleri döngü içinde karıştırıp bilinen iki şekil ekler (kod sınaması; gerçek ilişkilere bakmaz).
Aşamalar: veri hazırlığı -> keşif + sıfır kalibrasyonu (bütün çiftler) -> kırılma noktası + tekrar (adaylar)
-> yöntem kayması sınaması (tekrarlananlar) -> özet.
"""
import os
import sys
import time
from multiprocessing import Pool

BURASI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BURASI)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import genis_yukle as G  # noqa: E402
import sekil as S  # noqa: E402  (rcs_ekle, wald_f, fark_agirlik, sinif, aday_mi, anlamli; ana kodu yola ekler)
import analiz as A  # noqa: E402  (anket_wls, dogrusal_kombinasyon)

LOG = set("bun glukoz bilirubin tg alt ast ggt alp ldh lokosit notrofil lenfosit monosit eozinofil rdw hba1c crp "
          "acr tsh st4 pth kursun kadmiyum civa selenyum manganez folat b12 hsis mma atok gtok bkar lutein "
          "kripto".split())
TABAN = {"bilirubin", "crp", "eozinofil", "civa", "kadmiyum"}
GRUPLAR = [{"hb", "eritrosit", "mcv", "mch", "mchc", "rdw"}, {"lokosit", "notrofil", "lenfosit", "monosit", "eozinofil"},
           {"tprotein", "albumin", "globulin"}, {"tkol", "hdl"}]
KESIF = list("ACEGI")
TEKRAR = list("BDFHJ")
KONTROL = {("b12", "mma"): ("EŞİK/PLATO (alt kol)", -1), ("folat", "hsis"): ("EŞİK/PLATO (alt kol)", -1),
           ("vitd", "pth"): ("EŞİK/PLATO (alt kol)", -1), ("vic", "urik"): ("TERS U", 1),
           ("retinol", "hb"): ("EŞİK/PLATO (alt kol)", 1)}
ILK_B = ["vic", "vitd", "folat", "b12", "bkar", "retinol", "atok"]
ILK_S = ["urik", "crp", "alt", "hba1c", "hb", "egfr"]
ONCEDEN = {(b, s) for b in ILK_B for s in ILK_S if not (b == "b12" and s == "crp")}
MIN_N = 1000
YUZDE_C = list(np.arange(10, 90.01, 2.5))

VERI = None
ALT = None


# ---------------------------------------------------------------- veri
def hazirla():
    d, alt = G.hepsi()
    d = d[(d.yas >= 20) & (~d.gebe) & (d.w_mec > 0)].copy()
    for v in G.DEGISKENLER:
        x = d[v].astype(float)
        if v in LOG:
            pos = x[x > 0]
            ek = 0.0 if (x.dropna() > 0).all() else float(pos.min()) / 2
            x = np.log(x + ek)
        d["t_" + v] = x
        if v in TABAN:
            mn = d.groupby("dongu")[v].transform("min")
            d["taban_" + v] = d[v] == mn
    d["log_kot"] = np.log(d.kot.clip(lower=0.011))
    d["sigara"] = (d.kot >= 3).astype(float)
    return d.reset_index(drop=True), alt


def _baslat(yol):
    global VERI, ALT
    VERI, ALT = pd.read_pickle(yol)


def orneklem(x, y, kume, d=None):
    d = VERI if d is None else d
    d = d[d.dongu.isin(kume)]
    karis = ["yas", "kadin", "etnik", "pir", "kot"] + [k for k in ("bmi", "egfr") if k not in (x, y)]
    d = d.dropna(subset=["t_" + x, "t_" + y] + karis)
    parca = []
    for c, g in d.groupby("dongu"):
        wx, wy = ALT.get((c, x)), ALT.get((c, y))
        if wx and wy and wx != wy:
            continue
        wc = wx or wy
        g = g.assign(w=g[wc] if wc else g.w_mec)
        parca.append(g[g.w > 0])
    if not parca:
        return None
    d = pd.concat(parca)
    if x in TABAN:
        d = d[~d["taban_" + x]]
    lo, hi = np.percentile(d["t_" + x], [0.5, 99.5])
    d = d[(d["t_" + x] >= lo) & (d["t_" + x] <= hi)]
    d = d.assign(w=d.w / d.dongu.nunique())
    return d.reset_index(drop=True)


def karistirici(d, x, y):
    X = pd.DataFrame(index=d.index)
    S.rcs_ekle(X, "yas", d.yas.values.astype(float), S.DUGUM4)
    X["kadin"] = d.kadin.values
    for e in [1, 2, 4, 5]:
        X[f"etnik_{e}"] = (d.etnik.values == e).astype(float)
    X["pir"] = d.pir.values
    if "bmi" not in (x, y):
        S.rcs_ekle(X, "bmi", d.bmi.values.astype(float), S.DUGUM4)
    X["log_kot"] = d.log_kot.values
    X["sigara"] = d.sigara.values
    if "egfr" not in (x, y):
        S.rcs_ekle(X, "egfr", d.egfr.values.astype(float), S.DUGUM4)
    for k in sorted(d.dongu.unique())[1:]:
        X[f"dongu_{k}"] = (d.dongu.values == k).astype(float)
    return X


def _sabitsiz(X):
    return X[[c for c in X.columns if c == "sabit" or X[c].std() > 0]]


# ---------------------------------------------------------------- keşif
def kesif(d, x, y, yv=None):
    xv = d["t_" + x].values
    yv = d["t_" + y].values if yv is None else yv
    X = pd.DataFrame({"sabit": np.ones(len(d))})
    sadlar, t = S.rcs_ekle(X, "s", xv, S.DUGUM5)
    X = _sabitsiz(pd.concat([X, karistirici(d, x, y)], axis=1))
    bet, Vc, df, tek = A.anket_wls(X, yv, d.w, d.strata, d.psu)
    F, p = S.wald_f(bet, Vc, sadlar[1:], df)
    P5, P25, P50, P75, P95 = np.percentile(xv, [5, 25, 50, 75, 95])
    L = A.dogrusal_kombinasyon(bet, Vc, df, S.fark_agirlik(t, P25, P5, sadlar))
    U = A.dogrusal_kombinasyon(bet, Vc, df, S.fark_agirlik(t, P95, P75, sadlar))
    g = np.linspace(P5, P95, 50)
    import analiz_artefakt as AA
    Bg = AA.rcs_taban(g, t)
    B5 = AA.rcs_taban(np.array([P5]), t)[0]
    fg = (Bg - B5) @ bet[sadlar].values
    kiris = fg[-1] * (g - P5) / (P95 - P5)
    w = d.w.values
    sd = np.sqrt(np.average((yv - np.average(yv, weights=w)) ** 2, weights=w))
    return dict(n=len(d), df=df, F=F, p=p, L=L[0], L_alt=L[2], L_ust=L[3], U=U[0], U_alt=U[2], U_ust=U[3],
                sL=L[0] / (P25 - P5), sU=U[0] / (P95 - P75), P5=P5, P25=P25, P50=P50, P75=P75, P95=P95,
                sapma_sd=float(np.max(np.abs(fg - kiris)) / sd), sd=sd)


def _wls(X, y, w):
    sw = np.sqrt(w)
    b, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    return b


def sifir_y(d, x, y, tohum):
    """x'e doğrusal bağlı sıfır modeli: tahmin + döngü içinde karıştırılmış kalıntı."""
    X = pd.concat([pd.DataFrame({"sabit": np.ones(len(d)), "x": d["t_" + x].values}), karistirici(d, x, y)], axis=1)
    X = _sabitsiz(X).values
    yv = d["t_" + y].values
    b = _wls(X, yv, d.w.values)
    yh = X @ b
    e = yv - yh
    rng = np.random.default_rng(tohum)
    e2 = e.copy()
    for c in d.dongu.unique():
        i = np.where(d.dongu.values == c)[0]
        e2[i] = e[rng.permutation(i)]
    return yh + e2


def is_kesif(arg):
    i, x, y = arg
    out = dict(x=x, y=y)
    try:
        dk = orneklem(x, y, KESIF)
        dt = orneklem(x, y, TEKRAR)
        out["n_kesif"] = 0 if dk is None else len(dk)
        out["n_tekrar"] = 0 if dt is None else len(dt)
        if out["n_kesif"] < MIN_N or out["n_tekrar"] < MIN_N:
            out["durum"] = "yetersiz"
            return out
        out["kesif_dongu"] = "".join(sorted(dk.dongu.unique()))
        out["tekrar_dongu"] = "".join(sorted(dt.dongu.unique()))
        r = kesif(dk, x, y)
        out.update(r)
        rs = kesif(dk, x, y, yv=sifir_y(dk, x, y, i))
        out.update({k + "_0": rs[k] for k in ("p", "L", "L_alt", "L_ust", "U", "U_alt", "U_ust", "sL", "sU",
                                               "sapma_sd")})
        out["durum"] = "tamam"
    except Exception as e:  # noqa: BLE001
        out["durum"] = "hata: " + repr(e)[:120]
    return out


# ---------------------------------------------------------------- kırılma + tekrar
def mentese_X(d, x, y, c):
    xv = d["t_" + x].values
    X = pd.DataFrame({"sabit": np.ones(len(d)), "x": xv, "h": np.maximum(xv - c, 0)})
    return _sabitsiz(pd.concat([X, karistirici(d, x, y)], axis=1))


def kirilma(d, x, y):
    yv = d["t_" + y].values
    w = d.w.values
    en, ec = np.inf, None
    for c in np.percentile(d["t_" + x].values, YUZDE_C):
        X = mentese_X(d, x, y, c).values
        b = _wls(X, yv, w)
        rss = float(np.sum(w * (yv - X @ b) ** 2))
        if rss < en:
            en, ec = rss, c
    return float(ec)


def mentese_test(d, x, y, c):
    X = mentese_X(d, x, y, c)
    bet, Vc, df, _ = A.anket_wls(X, d["t_" + y].values, d.w, d.strata, d.psu)
    b1 = A.dogrusal_kombinasyon(bet, Vc, df, {"x": 1})
    b2 = A.dogrusal_kombinasyon(bet, Vc, df, {"h": 1})
    ust = A.dogrusal_kombinasyon(bet, Vc, df, {"x": 1, "h": 1})
    P5, P95 = np.percentile(d["t_" + x].values, [5, 95])
    # döngü başına b2 işareti
    isaret = {}
    for k, g in d.groupby("dongu"):
        Xk = mentese_X(g.reset_index(drop=True), x, y, c)
        bk = _wls(Xk.values, g["t_" + y].values, g.w.values)
        isaret[k] = float(np.sign(bk[list(Xk.columns).index("h")]))
    return dict(n=len(d), b1=b1[0], b1_alt=b1[2], b1_ust=b1[3], b1_p=b1[4], b2=b2[0], b2_alt=b2[2],
                b2_ust=b2[3], b2_p=b2[4], ust=ust[0], ust_alt=ust[2], ust_ust=ust[3], ust_p=ust[4],
                sinanabilir=bool(P5 < c < P95), dongu_isaret=isaret)


def is_tekrar(arg):
    x, y, d_ozel = arg
    out = dict(x=x, y=y)
    try:
        dk = orneklem(x, y, KESIF, d_ozel)
        dt = orneklem(x, y, TEKRAR, d_ozel)
        if d_ozel is not None:
            out["kesif_z"] = kesif(dk, x, y)
        c = kirilma(dk, x, y)
        out["c"] = c
        out.update({"k_" + k: v for k, v in mentese_test(dk, x, y, c).items() if k != "dongu_isaret"})
        rt = mentese_test(dt, x, y, c)
        out.update(rt)
        out["durum"] = "tamam"
    except Exception as e:  # noqa: BLE001
        out["durum"] = "hata: " + repr(e)[:120]
    return out


def tekrar_karar(snf, kL, kU, r, p_holm):
    if not r["sinanabilir"]:
        return "SINANAMADI"
    b2_anl = p_holm < 0.05
    b1_anl = r["b1_p"] < 0.05
    ust_anl = r["ust_p"] < 0.05
    if snf in ("TERS U", "U"):
        yon = (r["b2"] < 0) if snf == "TERS U" else (r["b2"] > 0)
        if b2_anl and yon and b1_anl and np.sign(r["b1"]) == np.sign(kL) and ust_anl and \
                np.sign(r["ust"]) != np.sign(r["b1"]):
            return "TEKRARLANDI"
        if b2_anl and yon:
            return "KISMEN"
        return "TEKRARLANMADI"
    if "alt kol" in snf:
        temel = b2_anl and np.sign(r["b2"]) != np.sign(r["b1"]) and b1_anl and np.sign(r["b1"]) == np.sign(kL)
        if temel and abs(r["ust"]) < abs(r["b1"]) / 2:
            return "TEKRARLANDI"
        return "KISMEN" if temel else "TEKRARLANMADI"
    temel = b2_anl and np.sign(r["b2"]) == np.sign(r["ust"]) and ust_anl and np.sign(r["ust"]) == np.sign(kU)
    if temel and abs(r["b1"]) < abs(r["ust"]) / 2:
        return "TEKRARLANDI"
    return "KISMEN" if temel else "TEKRARLANMADI"


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def holm(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    adj = np.maximum.accumulate((m - np.arange(m)) * p[o])
    out = np.empty(m)
    out[o] = np.minimum(adj, 1)
    return out


def z_veri(d):
    d = d.copy()
    for v in G.DEGISKENLER:
        c = "t_" + v
        for k, i in d.groupby("dongu").groups.items():
            s = d.loc[i, c]
            ok = s.notna()
            if ok.sum() < 2:
                continue
            w = d.loc[i, "w_mec"][ok]
            m = np.average(s[ok], weights=w)
            sd = np.sqrt(np.average((s[ok] - m) ** 2, weights=w))
            d.loc[i, c] = (s - m) / sd
    return d


SENTETIK = "--sentetik" in sys.argv


def sentetik(d, tohum=7):
    """Kod sınaması: her değişkeni döngü içinde karıştırır (bütün ilişkiler kopar), sonra bilinen şekiller ekler:
    retinol -> hb eşik (alt kol, pozitif), vic -> urik ters U."""
    rng = np.random.default_rng(tohum)
    d = d.copy()
    for v in G.DEGISKENLER:
        cols = [c for c in (v, "t_" + v, "taban_" + v) if c in d]
        for k, i in d.groupby("dongu").groups.items():
            i = np.asarray(i)
            dolu = i[d.loc[i, "t_" + v].notna().values]
            if len(dolu) > 1:
                d.loc[dolu, cols] = d.loc[rng.permutation(dolu), cols].values
    z = (d.t_retinol - d.t_retinol.median()) / d.t_retinol.std()
    d["t_hb"] = d.t_hb + 0.6 * np.minimum(z + 0.8, 0)
    zv = (d.t_vic - d.t_vic.median()) / d.t_vic.std()
    d["t_urik"] = d.t_urik - 0.25 * zv ** 2
    return d

if __name__ == "__main__":
    cikti = sys.argv[1]
    os.makedirs(cikti, exist_ok=True)
    t0 = time.time()
    tmp = os.path.join(cikti, "_veri.pkl")
    d, alt = hazirla()
    if SENTETIK:
        d = sentetik(d)
    pd.to_pickle((d, alt), tmp)
    VERI, ALT = d, alt
    print(f"veri hazır {len(d)} satır, {time.time() - t0:.0f} sn", flush=True)

    ciftler = []
    for x in G.DEGISKENLER:
        for y in G.DEGISKENLER:
            if x == y or y in TABAN or any(x in g and y in g for g in GRUPLAR):
                continue
            ciftler.append((len(ciftler), x, y))
    print(f"{len(ciftler)} yönlü çift", flush=True)
    with Pool(20, initializer=_baslat, initargs=(tmp,)) as havuz:
        k = havuz.map(is_kesif, ciftler, chunksize=8)
    K = pd.DataFrame(k)
    print(f"keşif bitti {time.time() - t0:.0f} sn; durum: {K.durum.str[:6].value_counts().to_dict()}", flush=True)
    T = K[K.durum == "tamam"].copy()
    T["q"] = bh(T.p)
    T["q_0"] = bh(T.p_0)
    T["sinif"] = [S.sinif(r, r["q"]) for _, r in T.iterrows()]
    sifir = T[[c for c in T.columns if c.endswith("_0")]].rename(columns=lambda c: c[:-2])
    T["sinif_0"] = [S.sinif(r, q) for (_, r), q in zip(sifir.iterrows(), T.q_0)]
    T["aday"] = [S.aday_mi(s, a) for s, a in zip(T.sinif, T.sapma_sd)]
    T["aday_0"] = [S.aday_mi(s, a) for s, a in zip(T.sinif_0, T.sapma_sd_0)]
    T["onceden"] = [(x, y) in ONCEDEN or (x, y) in KONTROL for x, y in zip(T.x, T.y)]
    pd.concat([T, K[K.durum != "tamam"]]).to_csv(os.path.join(cikti, "kesif.csv"), index=False)
    print(f"aday {int(T.aday.sum())}, sıfır kalibrasyonunda aday {int(T.aday_0.sum())}", flush=True)

    A_ = T[T.aday].copy()
    with Pool(20, initializer=_baslat, initargs=(tmp,)) as havuz:
        r = havuz.map(is_tekrar, [(x, y, None) for x, y in zip(A_.x, A_.y)], chunksize=2)
    R = pd.DataFrame(r)
    A_ = A_.merge(R, on=["x", "y"], suffixes=("", "_t"))
    ok = A_.durum_t == "tamam"
    A_.loc[ok, "b2_p_holm"] = holm(A_.loc[ok, "b2_p"])
    A_["karar"] = [tekrar_karar(s, kL, kU, rr, ph) if o else "HATA"
                   for s, kL, kU, (_, rr), ph, o in zip(A_.sinif, A_.L, A_.U, A_.iterrows(), A_.b2_p_holm, ok)]
    A_["dongu_ayni_isaret"] = [
        f"{sum(1 for v in di.values() if np.sign(v) == np.sign(kb2))}/{len(di)}" if isinstance(di, dict) else ""
        for di, kb2 in zip(A_.dongu_isaret, A_.k_b2)]
    print(f"tekrar bitti {time.time() - t0:.0f} sn; {A_.karar.value_counts().to_dict()}", flush=True)

    # yöntem kayması sınaması
    Z = A_[A_.karar.isin(["TEKRARLANDI", "KISMEN"])]
    if len(Z):
        dz = z_veri(d)
        zl = [is_tekrar((x, y, dz)) for x, y in zip(Z.x, Z.y)]
        zsonuc = {}
        sira = A_.loc[ok, "b2_p"].rank(method="first").astype(int)
        holm_carpan = {(A_.at[i, "x"], A_.at[i, "y"]): int(ok.sum()) - r + 1 for i, r in sira.items()}
        for zr, (_, a) in zip(zl, Z.iterrows()):
            if zr["durum"] != "tamam":
                zsonuc[(a.x, a.y)] = ("HATA", "", "")
                continue
            kz = zr["kesif_z"]
            snf_z = S.sinif(kz, kz["p"])
            ph = min(1.0, zr["b2_p"] * holm_carpan[(a.x, a.y)])
            karar_z = tekrar_karar(snf_z, kz["L"], kz["U"], zr, ph) if S.aday_mi(snf_z, kz["sapma_sd"]) else \
                "ADAY DEĞİL"
            zsonuc[(a.x, a.y)] = (snf_z, karar_z, f"{kz['p']:.2g}")
        A_["z_sinif"] = [zsonuc.get((x, y), ("", "", ""))[0] for x, y in zip(A_.x, A_.y)]
        A_["z_karar"] = [zsonuc.get((x, y), ("", "", ""))[1] for x, y in zip(A_.x, A_.y)]
        A_["yontem_kaymasi_supheli"] = [
            (k in ("TEKRARLANDI", "KISMEN")) and (zsonuc[(x, y)][0] != s or zsonuc[(x, y)][1] != k)
            for x, y, s, k in zip(A_.x, A_.y, A_.sinif, A_.karar)]
    A_.drop(columns=["dongu_isaret"]).to_csv(os.path.join(cikti, "tekrar.csv"), index=False)
    os.remove(tmp)
    print(f"bitti {time.time() - t0:.0f} sn", flush=True)
