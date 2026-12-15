"""Demir ve hastalık birlikte kontrolü için veri. Retinol setlerine (K, T, B, NHANES III) ferritin ile hastalık ve
düşkünlük göstergelerini ekler. Hastalık tanımları ana projenin SAGLIK_plan.md dosyasındakiyle aynıdır.

Yeni sütunlar: ferritin (ng/mL), saglik (1 çok iyi ... 5 kötü), hastane, diyabet, kalp, inme, kanser (yalnız deri
kanseri hariç), akciger, karaciger (0/1), kayip (en yüksek kiloya göre kayıp, %).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import veri_yukle as V  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import veri_yukle_ret_ek as E  # noqa: E402
import analiz_retinol_rdw as Q  # noqa: E402
import nhanes3_oku as N3  # noqa: E402

if os.path.join(V.KOK, "veri", "saglik") not in V.KLASORLER:
    V.KLASORLER.append(os.path.join(V.KOK, "veri", "saglik"))

HASTALIK = ["diyabet", "kalp", "inme", "kanser", "akciger", "karaciger"]
SAGLIK_KOL = ["alb", "wbc", "saglik", "hastane", "kayip"] + HASTALIK
DEMIR_KOL = ["tsat", "ferritin"]
SONEK = {"A": "", "B": "_B", "C": "_C", "D": "_D", "J": "_J"}
HASTANE = {"A": "HUQ070", "B": "HUD070", "C": "HUQ071", "D": "HUQ071", "J": "HUQ071"}
FERRITIN = {"A": ("LAB06", "LBXFER"), "B": ("L06_B", "LBXFER"), "J": ("FERTIN_J", "LBXFER")}
MCQ = ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F", "MCQ160G", "MCQ160K", "MCQ160L", "MCQ220",
       "MCQ230A", "MCQ230B", "MCQ230C"]


def evet(s):
    """1 = evet, 2 = hayır; öteki yanıtlar (bilmiyor, yanıt yok) eksik."""
    return s.map({1: 1.0, 2: 0.0})


def veya(*k):
    d = pd.concat(k, axis=1)
    return pd.Series(np.where((d == 1).any(axis=1), 1.0, np.where((d == 0).all(axis=1), 0.0, np.nan)), index=d.index)


def kayip(simdi, encok):
    return (100 * (encok - simdi) / encok).clip(lower=0)


def dongu(kod):
    d = Q.yukle([kod])
    ek = SONEK[kod]
    for ad, kol in [("HUQ", ["HUQ010", HASTANE[kod]]), ("MCQ", MCQ), ("DIQ", ["DIQ010"]), ("WHQ", ["WHD020", "WHD140"])]:
        d = d.merge(V.dosya_oku(ad + ek, kol), on="SEQN", how="left", validate="1:1")
    if kod in FERRITIN:
        ad, kol = FERRITIN[kod]
        d = d.drop(columns=["ferritin"], errors="ignore")
        d = d.merge(V.dosya_oku(ad, [kol]).rename(columns={kol: "ferritin"}), on="SEQN", how="left", validate="1:1")
    elif "ferritin" not in d:
        d["ferritin"] = np.nan
    d["saglik"] = d.HUQ010.where(d.HUQ010.between(1, 5))
    d["hastane"] = evet(d[HASTANE[kod]])
    d["diyabet"] = d.DIQ010.map({1: 1.0, 2: 0.0, 3: 0.0})
    d["kalp"] = veya(*[evet(d[c]) for c in ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E"]])
    d["inme"] = evet(d.MCQ160F)
    tur = d[["MCQ230A", "MCQ230B", "MCQ230C"]]
    yalniz_deri = tur.notna().any(axis=1) & (tur.isna() | tur.isin([32, 33])).all(axis=1)
    d["kanser"] = evet(d.MCQ220).mask((d.MCQ220 == 1) & yalniz_deri, 0.0)
    d["akciger"] = veya(evet(d.MCQ160G), evet(d.MCQ160K))
    d["karaciger"] = evet(d.MCQ160L)
    d["kayip"] = kayip(d.WHD020.where(d.WHD020 < 7000), d.WHD140.where(d.WHD140 < 7000))
    return d


def yukle(kodlar):
    return pd.concat([dongu(k) for k in kodlar], ignore_index=True)


def nhanes3():
    d = Q.nhanes3()
    fr = N3.oku(E.N3_KLASOR, "lab", ["FRP"])
    fr.loc[fr.FRP >= 8888, "FRP"] = np.nan
    d = d.merge(fr.rename(columns={"FRP": "ferritin"}), on="SEQN", how="left", validate="1:1")
    a = N3.oku(E.N3_KLASOR, "adult", ["HAB1", "HAB4", "HAC1C", "HAC1D", "HAC1F", "HAC1G", "HAC1O", "HAD1", "HAD3",
                                      "HAD4", "HAF10", "HAM6S", "HAM10S"])
    d = d.merge(a, on="SEQN", how="left", validate="1:1")
    d["alb"] = d.alb.where(d.alb < 80)
    d["saglik"] = d.HAB1.where(d.HAB1.between(1, 5))
    d["hastane"] = d.HAB4.gt(0).astype(float).where(d.HAB4 < 88)
    d["diyabet"] = evet(d.HAD1).mask((d.HAD1 == 1) & (d.HAD3 == 1) & (d.HAD4 == 2), 0.0)  # yalnız gebelikte
    d["kalp"] = veya(evet(d.HAC1C), evet(d.HAF10))
    d["inme"], d["kanser"] = evet(d.HAC1D), evet(d.HAC1O)
    d["akciger"] = veya(evet(d.HAC1F), evet(d.HAC1G))
    d["karaciger"] = 0.0  # sorulmamış; modele girmez
    d["kayip"] = kayip(d.HAM6S.where(d.HAM6S < 888), d.HAM10S.where(d.HAM10S < 888))
    return d
