"""İkinci, ayrı yazılmış program: makaledeki ana sayıları baştan hesaplar. Projenin başka hiçbir kodunu kullanmaz.
Farklar: ayrı okuma ve veri birleştirme, spline'ın kesik kuvvet (Harrell) yazımı, katsayı için lstsq, hata payı için
Taylor yerine tabakalı PSU çıkarma (JKn jackknife).

Kullanım: python -I kod/bagimsiz_denetim.py <proje_koku>     (çıktı: stdout)
Hesaplananlar: Tablo 1 (hemoglobin, M1), Tablo 2 (RDW, M1), demir + hastalık kontrolü (M1, TAM, R; birleşik).
"""
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
KOK = sys.argv[1]
YER = [os.path.join(KOK, p) for p in ("veri", "veri/saglik", "dallar/sekil_taramasi/veri")]


def xpt(ad, **kol):
    yol = next(os.path.join(y, ad + ".xpt") for y in YER if os.path.exists(os.path.join(y, ad + ".xpt")))
    d = pd.read_sas(yol, format="xport")
    d = d.set_index(d.SEQN.astype(int))[list(kol.values())].rename(columns={v: k for k, v in kol.items()})
    return d.where(~(d.abs() < 1e-30), 0.0)


def birlestir(*p):
    d = p[0]
    for q in p[1:]:
        d = d.join(q, how="left")
    return d


def surekli(yil):
    demo = dict(cins="RIAGENDR", yas="RIDAGEYR", irk="RIDRETH1", pir="INDFMPIR", gebe="RIDEXPRG", tab="SDMVSTRA", psu="SDMVPSU")
    mcq = dict(h1="MCQ160B", h2="MCQ160C", h3="MCQ160D", h4="MCQ160E", inme="MCQ160F", a1="MCQ160G", a2="MCQ160K",
               kc="MCQ160L", kan="MCQ220", k1="MCQ230A", k2="MCQ230B", k3="MCQ230C")
    t = {
        1999: (("DEMO", dict(demo, w="WTMEC4YR")), ("BMX", dict(bmi="BMXBMI")),
               ("LAB06", dict(kot="LBXCOT", ret="LBXVIA", ts="LBXPCT", fer="LBXFER")), ("LAB18", dict(cr="LBXSCR", alb="LBXSAL")),
               ("LAB11", dict(crp="LBXCRP")), ("LAB25", dict(hb="LBXHGB", rdw="LBXRDW", wbc="LBXWBCSI")),
               ("HUQ", dict(sag="HUQ010", hos="HUQ070")), ("MCQ", mcq), ("DIQ", dict(dm="DIQ010")), ("WHQ", dict(kg="WHD020", kgm="WHD140"))),
        2001: (("DEMO_B", dict(demo, w="WTMEC4YR")), ("BMX_B", dict(bmi="BMXBMI")), ("L06_B", dict(kot="LBXCOT", fer="LBXFER")),
               ("L06VIT_B", dict(ret="LBXVIA")), ("L40FE_B", dict(ts="LBDPCT")), ("L40_B", dict(cr="LBDSCR", alb="LBXSAL")),
               ("L11_B", dict(crp="LBXCRP")), ("L25_B", dict(hb="LBXHGB", rdw="LBXRDW", wbc="LBXWBCSI")),
               ("HUQ_B", dict(sag="HUQ010", hos="HUD070")), ("MCQ_B", mcq), ("DIQ_B", dict(dm="DIQ010")), ("WHQ_B", dict(kg="WHD020", kgm="WHD140"))),
        2003: (("DEMO_C", dict(demo, w="WTMEC2YR")), ("BMX_C", dict(bmi="BMXBMI")), ("L06COT_C", dict(kot="LBXCOT")),
               ("L45VIT_C", dict(ret="LBXVIA")), ("L40_C", dict(cr="LBXSCR", alb="LBXSAL")), ("L11_C", dict(crp="LBXCRP")),
               ("L25_C", dict(hb="LBXHGB", rdw="LBXRDW", wbc="LBXWBCSI"))),
        2005: (("DEMO_D", dict(demo, w="WTMEC2YR")), ("BMX_D", dict(bmi="BMXBMI")), ("COT_D", dict(kot="LBXCOT")),
               ("VITAEC_D", dict(ret="LBXVIA")), ("BIOPRO_D", dict(cr="LBXSCR", alb="LBXSAL")), ("CRP_D", dict(crp="LBXCRP")),
               ("CBC_D", dict(hb="LBXHGB", rdw="LBXRDW", wbc="LBXWBCSI"))),
        2017: (("DEMO_J", dict(demo, w="WTMEC2YR")), ("BMX_J", dict(bmi="BMXBMI")), ("COT_J", dict(kot="LBXCOT")),
               ("VITAEC_J", dict(ret="LBXVIA")), ("BIOPRO_J", dict(cr="LBXSCR", alb="LBXSAL")), ("HSCRP_J", dict(crp="LBXHSCRP")),
               ("CBC_J", dict(hb="LBXHGB", rdw="LBXRDW", wbc="LBXWBCSI")), ("FETIB_J", dict(ts="LBDPCT")), ("FERTIN_J", dict(fer="LBXFER")),
               ("HUQ_J", dict(sag="HUQ010", hos="HUQ071")), ("MCQ_J", mcq), ("DIQ_J", dict(dm="DIQ010")), ("WHQ_J", dict(kg="WHD020", kgm="WHD140"))),
    }[yil]
    d = birlestir(*[xpt(a, **k) for a, k in t])
    if yil == 1999:
        d["cr"] = 0.147 + 1.013 * d.cr
    if yil == 2005:
        d["cr"] = 0.978 * d.cr - 0.016
    if yil != 2017:
        d["crp"] = 10 * d.crp
    d["irk"] = d.irk.map({3: "beyaz", 4: "siyah", 1: "meksika", 2: "hisp", 5: "oteki"})
    d["gebe"] = d.gebe == 1
    d["donem"] = yil
    if "sag" in d:
        e = lambda s: s.map({1: 1.0, 2: 0.0})
        def biri(*k):
            m = pd.concat([e(d[c]) for c in k], axis=1)
            return m.max(axis=1).where((m == 1).any(axis=1) | m.notna().all(axis=1))
        d["sag"] = d.sag.where(d.sag <= 5)
        d["hos"], d["dm"] = e(d.hos), d.dm.map({1: 1.0, 2: 0.0, 3: 0.0})
        d["kalp"], d["inme"], d["akc"], d["kc"] = biri("h1", "h2", "h3", "h4"), e(d.inme), biri("a1", "a2"), e(d.kc)
        turler = d[["k1", "k2", "k3"]]
        sayi, deri = turler.notna().sum(axis=1), turler.isin([32, 33]).sum(axis=1)
        kan = e(d.kan)
        kan[(kan == 1) & (sayi > 0) & (sayi == deri)] = 0.0
        d["kan"] = kan
        a, b = d.kg.where(d.kg < 7000), d.kgm.where(d.kgm < 7000)
        d["kayip"] = np.maximum(0, np.round(100 * (b - a) / b, 9)).where(a.notna() & b.notna())
    return d


def n3(dosya, kol):
    sas = open(os.path.join(KOK, "veri/nhanes3", dosya + ".sas"), encoding="latin1").read()
    giris = sas.split("INPUT", 1)[1].split(";", 1)[0]
    yer = {}
    for ad, b, _, s in re.findall(r"(\w+)\s+\$?\s*(\d+)(\s*-\s*(\d+))?", giris):
        yer.setdefault(ad, (int(b), int(s or b)))
    istenen = ["SEQN"] + list(kol.values())
    satir = {c: [] for c in istenen}
    with open(os.path.join(KOK, "veri/nhanes3", dosya + ".dat"), encoding="latin1") as fh:
        for l in fh:
            for c in istenen:
                satir[c].append(l[yer[c][0] - 1:yer[c][1]].strip())
    d = pd.DataFrame({c: pd.to_numeric(pd.Series(v), errors="coerce") for c, v in satir.items()})
    return d.set_index(d.SEQN.astype(int))[list(kol.values())].rename(columns={v: k for k, v in kol.items()})


def nhanes3():
    d = birlestir(
        n3("lab", dict(irk="DMARETHN", cins="HSSEX", yas="HSAGEIR", pir="DMPPIR", faz="SDPPHASE", psu="SDPPSU6", tab="SDPSTRA6",
                       w="WTPFEX6", ret="VAP", hb="HGP", crp="CRP", cr="CEP", wbc="WCP", alb="AMP", rdw="RWP", ts="PXP", fer="FRP")),
        n3("lab2", dict(kot="COP")), n3("exam", dict(bmi="BMPBMI", gebe="MAPF12R")),
        n3("adult", dict(sag="HAB1", hos="HAB4", kky="HAC1C", inme="HAC1D", a1="HAC1F", a2="HAC1G", kan="HAC1O", dm="HAD1",
                         dmg="HAD3", dmo="HAD4", mi="HAF10", kg="HAM6S", kgm="HAM10S")))
    for c, ust in dict(pir=888888, bmi=8888, cr=8888, kot=8888, ret=888, hb=88888, crp=88888, wbc=88888, alb=80, rdw=88888,
                       ts=8888, fer=8888, sag=6, hos=88, kg=888, kgm=888).items():
        d[c] = d[c].where(d[c] < ust)
    d["cr"], d["crp"] = 0.960 * d.cr - 0.184, 10 * d.crp
    d["irk"] = d.irk.map({1: "beyaz", 2: "siyah", 3: "meksika", 4: "oteki"})
    d["gebe"], d["donem"] = d.gebe == 1, 1980 + d.faz
    e = lambda s: s.map({1: 1.0, 2: 0.0})
    def biri(*k):
        m = pd.concat([e(d[c]) for c in k], axis=1)
        return m.max(axis=1).where((m == 1).any(axis=1) | m.notna().all(axis=1))
    gebelik_sekeri = (d.dm == 1) & (d.dmg == 1) & (d.dmo == 2)
    d["dm"] = e(d.dm).mask(gebelik_sekeri, 0.0)
    d["hos"] = (d.hos > 0).astype(float).where(d.hos.notna())
    d["kalp"], d["akc"], d["inme"], d["kan"], d["kc"] = biri("kky", "mi"), biri("a1", "a2"), e(d.inme), e(d.kan), 0.0
    d["kayip"] = np.maximum(0, np.round(100 * (d.kgm - d.kg) / d.kgm, 9)).where(d.kg.notna() & d.kgm.notna())
    return d


def spline(x, yuzde):
    """Harrell'in kısıtlı kübik spline'ı, kesik kuvvetlerle."""
    k = np.percentile(x, yuzde)
    return lambda z: spl(np.asarray(z, float), k)


def spl(z, k):
    p = lambda a: np.maximum(a, 0) ** 3
    son, once = k[-1], k[-2]
    kol = [z]
    for j in k[:-2]:
        kol.append((p(z - j) - p(z - once) * (son - j) / (son - once) + p(z - son) * (once - j) / (son - once)) / (son - k[0]) ** 2)
    return np.column_stack(kol)


B5, B4 = [5, 27.5, 50, 72.5, 95], [5, 35, 65, 95]
HAST = ["dm", "kalp", "inme", "kan", "akc", "kc"]


def hazirla(d, w_bol=1):
    d = d[(d.yas >= 20) & ~d.gebe & (d.w > 0)].copy()
    d["w"] = d.w / w_bol
    kadin = d.cins == 2
    oran = d.cr / np.where(kadin, 0.7, 0.9)
    d["egfr"] = (142 * np.where(oran < 1, oran ** np.where(kadin, -0.241, -0.302), oran ** -1.2) * 0.9938 ** d.yas
                 * np.where(kadin, 1.012, 1))
    d["kadin"] = kadin.astype(float)
    d = d.dropna(subset=["ret", "hb", "yas", "irk", "pir", "bmi", "kot", "egfr", "crp"])
    return d[d.ret > 0]


def matris(d, iii, tam):
    s = spline(d.ret, B5)
    par = [np.ones((len(d), 1)), s(d.ret), spline(d.yas, B4)(d.yas), d[["kadin", "pir"]].values, spline(d.bmi, B4)(d.bmi),
           spline(d.egfr, B4)(d.egfr), np.log(np.maximum(d.kot, 0.011)).values[:, None], (d.kot >= 3).values[:, None]]
    par += [(d.irk == r).values[:, None] for r in ("siyah", "meksika", "hisp", "oteki") if (d.irk == r).any()]
    par += [(d.donem == y).values[:, None] for y in sorted(d.donem.unique())[1:]]
    if iii:
        par += [((d.crp > 2.15) & (d.crp < 10)).values[:, None], (d.crp >= 10).values[:, None]]
    else:
        lc = np.log(d.crp)
        par.append(spline(lc, B4)(lc))
    if tam:
        lf = np.log(d.fer)
        par += [spline(d.ts, B4)(d.ts), spline(lf, B4)(lf), d[["alb"]].values, np.log(d.wbc).values[:, None]]
        par += [(d.sag == i).values[:, None] for i in (2, 3, 4, 5)] + [d[["hos"]].values]
        par += [d[[h]].values for h in HAST if d[h].nunique() > 1]
        par += [((d.kayip >= a) & (d.kayip < b)).values[:, None] for a, b in ((5, 10), (10, 20), (20, 1000))]
    return np.column_stack([np.asarray(q, float) for q in par]), s


def coz(X, y, w):
    k = np.sqrt(w)
    return np.linalg.lstsq(X * k[:, None] / (olcek := np.abs(X).max(axis=0)), y * k, rcond=None)[0] / olcek


def olc(d, y, iii, tam=False, nokta=None):
    X, s = matris(d, iii, tam)
    y, w = np.asarray(y, float), d.w.values
    p = np.percentile(d.ret, [5, 25, 75, 95]) if nokta is None else nokta
    c = np.zeros((2, X.shape[1]))
    c[0, 1:5], c[1, 1:5] = (s([p[1]]) - s([p[0]]))[0], (s([p[3]]) - s([p[2]]))[0]
    t = c @ coz(X, y, w)
    v, psu_say, tab_say = np.zeros(2), 0, 0
    tab, psu = d.tab.values, d.psu.values
    for h in np.unique(tab):
        birim = np.unique(psu[tab == h])
        n, tab_say, psu_say = len(birim), tab_say + 1, psu_say + len(birim)
        if n < 2:
            continue
        for b in birim:
            ww = np.where(tab == h, np.where(psu == b, 0.0, w * n / (n - 1)), w)
            v += (n - 1) / n * (c @ coz(X[ww > 0], y[ww > 0], ww[ww > 0]) - t) ** 2
    q = stats.t.ppf(0.975, psu_say - tab_say)
    return t, np.sqrt(v), q


def yaz(ad, n, t, se, q, yuzde=False):
    g = (lambda a: 100 * (np.exp(a) - 1)) if yuzde else (lambda a: a)
    k = 2 if yuzde else 3
    print(f"  {ad:22s} n={n:6d}  " + "  ".join(f"{o} {g(t[i]):+.{k}f} ({g(t[i] - q * se[i]):+.{k}f} / {g(t[i] + q * se[i]):+.{k}f})" for i, o in enumerate("LU")))


SET = {"2003-2006": hazirla(pd.concat([surekli(2003), surekli(2005)]), 2), "2017-2018": hazirla(surekli(2017)),
       "1999-2002": hazirla(pd.concat([surekli(1999), surekli(2001)])), "NHANES III": hazirla(nhanes3())}
print("BAĞIMSIZ DENETİM (jackknife hata payı)\nTablo 1, hemoglobin, M1 (g/dL)")
for ad, d in SET.items():
    yaz(ad, len(d), *olc(d, d.hb, ad == "NHANES III"))
print("Tablo 2, RDW, M1 (%)")
for ad, d in SET.items():
    d = d[d.rdw > 0]
    yaz(ad, len(d), *olc(d, np.log(d.rdw), ad == "NHANES III"), yuzde=True)
print("Demir + hastalık kontrolü, hemoglobin (g/dL)")
R = {}
for ad in ("2017-2018", "1999-2002", "NHANES III"):
    d = SET[ad].dropna(subset=["rdw", "alb", "wbc", "sag", "hos", "kayip", "ts", "fer"] + HAST)
    d = d[(d.rdw > 0) & (d.wbc > 0) & (d.ts > 0) & (d.fer > 0)]
    p, iii = np.percentile(d.ret, [5, 25, 75, 95]), ad == "NHANES III"
    s = d[(d.sag <= 3) & (d[HAST].sum(axis=1) == 0) & (d.hos == 0) & (d.alb >= 3.5) & (d.crp <= 10) & (d.kayip < 10)
          & (d.egfr >= 60) & (d.ts >= 16) & (d.fer >= 30)]
    for m, dd, tam in (("M1", d, False), ("TAM", d, True), ("R", s, False)):
        R[m, ad] = olc(dd, dd.hb, iii, tam, p)
        yaz(f"{ad} {m}", len(dd), *R[m, ad])
for m in ("M1", "TAM", "R"):
    ag = np.array([1 / R["M1" if m != "R" else "R", a][1][0] ** 2 for a in ("2017-2018", "1999-2002", "NHANES III")])
    b = np.array([R[m, a][0][0] for a in ("2017-2018", "1999-2002", "NHANES III")])
    se = np.array([R[m, a][1][0] for a in ("2017-2018", "1999-2002", "NHANES III")])
    e, v = ag @ b / ag.sum(), np.sqrt(ag ** 2 @ se ** 2) / ag.sum()
    print(f"  BİRLEŞİK {m:4s} L {e:+.3f} ({e - 1.96 * v:+.3f} / {e + 1.96 * v:+.3f})")
