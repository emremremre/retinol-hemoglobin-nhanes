"""Retinol–hemoglobin ayrıntılı analizi için veri: veri_yukle.py'yi (tarama sürümü, değiştirilmedi) genişletir.

Ek değişkenler: wbc (lökosit, 1000/µL), alb (albümin, g/dL), ggt (U/L), alkol (g/gün, 1. gün diyet),
tsat (transferrin doygunluğu, %; 2003-2006'da yalnız alt örneklem).
Yeni döngüler: A (1999-2000), B (2001-2002); ağırlık WTMEC4YR (iki döngü birlikte, bölme yok).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import veri_yukle as V  # noqa: E402
import analiz as A  # noqa: E402

EK = {
    "C": [("L25_C", {"LBXWBCSI": "wbc"}), ("L40_C", {"LBXSAL": "alb", "LBXSGTSI": "ggt"}),
          ("DR1TOT_C", {"DR1TALCO": "alkol"}), ("L40FE_C", {"LBDPCT": "tsat"})],
    "D": [("CBC_D", {"LBXWBCSI": "wbc"}), ("BIOPRO_D", {"LBXSAL": "alb", "LBXSGTSI": "ggt"}),
          ("DR1TOT_D", {"DR1TALCO": "alkol"}), ("FETIB_D", {"LBDPCT": "tsat"})],
    "J": [("CBC_J", {"LBXWBCSI": "wbc"}), ("BIOPRO_J", {"LBXSAL": "alb", "LBXSGTSI": "ggt"}),
          ("DR1TOT_J", {"DR1TALCO": "alkol"}), ("FETIB_J", {"LBDPCT": "tsat"})],
}

YENI = {
    "A": [("DEMO", None), ("BMX", {"BMXBMI": "bmi"}),
          ("LAB06", {"LBXCOT": "kot", "LBXVIA": "retinol", "LBXPCT": "tsat"}),
          ("LAB18", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg",
                     "LBXSAL": "alb", "LBXSGTSI": "ggt"}),
          ("LAB11", {"LBXCRP": "crp_mgdl"}), ("LAB25", {"LBXHGB": "hb", "LBXWBCSI": "wbc"}),
          ("DRXTOT", {"DRXTALCO": "alkol"})],
    "B": [("DEMO_B", None), ("BMX_B", {"BMXBMI": "bmi"}), ("L06_B", {"LBXCOT": "kot"}),
          ("L06VIT_B", {"LBXVIA": "retinol"}),
          ("L40_B", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBDSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg",
                     "LBXSAL": "alb", "LBXSGTSI": "ggt"}),
          ("L11_B", {"LBXCRP": "crp_mgdl"}), ("L25_B", {"LBXHGB": "hb", "LBXWBCSI": "wbc"}),
          ("DRXTOT_B", {"DRXTALCO": "alkol"}), ("L40FE_B", {"LBDPCT": "tsat"})],
}


def yeni_dongu(kod):
    d = None
    for ad, harita in YENI[kod]:
        if harita is None:
            x = V.dosya_oku(ad, V.DEMO_SUT + ["WTMEC4YR"])
            x = x.rename(columns={"RIDAGEYR": "yas", "RIDRETH1": "etnik", "INDFMPIR": "pir",
                                  "WTMEC4YR": "w_mec", "SDMVSTRA": "strata", "SDMVPSU": "psu"})
            x = x.drop(columns=["WTMEC2YR"])
            x["kadin"] = (x.RIAGENDR == 2).astype(float)
            x["gebe"] = (x.RIDEXPRG == 1)
            d = x.drop(columns=["RIAGENDR", "RIDEXPRG"])
            continue
        d = d.merge(V.dosya_oku(ad, list(harita)).rename(columns=harita), on="SEQN", how="left")
    if kod == "A":  # 1999-2000 kreatinin kalibrasyonu (NHANES önerisi)
        d["scr"] = 1.013 * d["scr"] + 0.147
    d["crp"] = d.pop("crp_mgdl") * 10.0
    d["egfr"] = A.egfr_ckdepi2021(d.scr.values, d.yas.values, d.kadin.values.astype(bool))
    d["w_fol"] = d["w_mec"]
    d["dongu"] = kod
    return d


_ON = {}


def dongu(kod):
    if kod in _ON:
        return _ON[kod]
    if kod in YENI:
        d = yeni_dongu(kod)
    else:
        d = V.dongu_yukle(kod)
        for ad, harita in EK.get(kod, []):
            d = d.merge(V.dosya_oku(ad, list(harita)).rename(columns=harita), on="SEQN", how="left")
    _ON[kod] = d
    return d


def yukle(kodlar):
    return pd.concat([dongu(k) for k in kodlar], ignore_index=True)
