"""Şekil taraması: NHANES döngülerini ortak değişken adlarıyla yükler.

Her döngü için bir satır = bir katılımcı. Değişken adları:
  kimlik/tasarım: SEQN, dongu, w_mec, w_fol, strata, psu
  karıştırıcılar: yas, kadin, etnik (RIDRETH1), pir, bmi, kot, scr, egfr, gebe, tc, tg
  biyobelirteçler: vic, vitd, fol, b12, bkar, retinol, atoc, ferritin
  sonuçlar: ua, crp (mg/L), alt, hba1c, hb, egfr

Okuma `oku()` ana projeden alınmıştır (kod/analiz.py): 0 değerini 5.4e-79 gibi okuma hatası düzeltilir.
"""
import os
import sys

import numpy as np
import pandas as pd

BURASI = os.path.dirname(os.path.abspath(__file__))
ANA_KOD = os.path.abspath(os.path.join(BURASI, "..", "..", "..", "kod"))
sys.path.insert(0, ANA_KOD)
import analiz as A  # noqa: E402  (yalnız oku, egfr_ckdepi2021, anket_wls, dogrusal_kombinasyon)

KOK = os.path.abspath(os.path.join(BURASI, "..", "..", ".."))
KLASORLER = [os.path.join(KOK, "veri"), os.path.join(BURASI, "..", "veri")]


def dosya_oku(ad, sutunlar):
    for k in KLASORLER:
        if os.path.exists(os.path.join(k, f"{ad}.xpt")):
            d = A.oku(k, ad, [s for s in sutunlar])
            return d
    raise FileNotFoundError(ad)


# döngü -> [(dosya, {kaynak_sütun: hedef_ad}), ...]
DONGU = {
    "C": [("DEMO_C", None), ("BMX_C", {"BMXBMI": "bmi"}), ("L06COT_C", {"LBXCOT": "kot"}),
          ("L40_C", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("L11_C", {"LBXCRP": "crp_mgdl"}), ("L10_C", {"LBXGH": "hba1c"}), ("L25_C", {"LBXHGB": "hb"}),
          ("L06VIT_C", {"LBXVIC": "vic"}), ("VID_C", {"LBDVIDMS": "vitd"}),
          ("L06NB_C", {"LBXFOL": "fol_ngml", "LBDFOLSI": "fol", "LBXB12": "b12"}),
          ("L45VIT_C", {"LBXBEC": "bkar_t", "LBXCBC": "bkar_c", "LBXVIA": "retinol", "LBXATC": "atoc"}),
          ("L06TFR_C", {"LBDFER": "ferritin"})],
    "D": [("DEMO_D", None), ("BMX_D", {"BMXBMI": "bmi"}), ("COT_D", {"LBXCOT": "kot"}),
          ("BIOPRO_D", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("CRP_D", {"LBXCRP": "crp_mgdl"}), ("GHB_D", {"LBXGH": "hba1c"}), ("CBC_D", {"LBXHGB": "hb"}),
          ("VIC_D", {"LBXVIC": "vic"}), ("VID_D", {"LBDVIDMS": "vitd"}),
          ("FOLATE_D", {"LBXFOL": "fol_ngml", "LBDFOLSI": "fol"}), ("B12_D", {"LBXB12": "b12"}),
          ("VITAEC_D", {"LBXBEC": "bkar_t", "LBXCBC": "bkar_c", "LBXVIA": "retinol", "LBXVIE": "atoc"}),
          ("FERTIN_D", {"LBXFER": "ferritin"})],
    "G": [("DEMO_G", None), ("BMX_G", {"BMXBMI": "bmi"}), ("COTNAL_G", {"LBXCOT": "kot"}),
          ("BIOPRO_G", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("GHB_G", {"LBXGH": "hba1c"}), ("CBC_G", {"LBXHGB": "hb"}), ("VITB12_G", {"LBXB12": "b12"})],
    "H": [("DEMO_H", None), ("BMX_H", {"BMXBMI": "bmi"}), ("COT_H", {"LBXCOT": "kot"}),
          ("BIOPRO_H", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("GHB_H", {"LBXGH": "hba1c"}), ("CBC_H", {"LBXHGB": "hb"}), ("VITB12_H", {"LBDB12": "b12"})],
    "I": [("DEMO_I", None), ("BMX_I", {"BMXBMI": "bmi"}), ("COT_I", {"LBXCOT": "kot"}),
          ("BIOPRO_I", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("HSCRP_I", {"LBXHSCRP": "crp"}), ("GHB_I", {"LBXGH": "hba1c"}), ("CBC_I", {"LBXHGB": "hb"}),
          ("VID_I", {"LBXVIDMS": "vitd"}), ("FOLFMS_I", {"LBDFOT": "fol_ngml", "LBDFOTSI": "fol"}),
          ("FERTIN_I", {"LBXFER": "ferritin"})],
    "J": [("DEMO_J", None), ("BMX_J", {"BMXBMI": "bmi"}), ("COT_J", {"LBXCOT": "kot"}),
          ("BIOPRO_J", {"LBXSUA": "ua", "LBXSATSI": "alt", "LBXSCR": "scr", "LBXSCH": "tc", "LBXSTR": "tg"}),
          ("HSCRP_J", {"LBXHSCRP": "crp"}), ("GHB_J", {"LBXGH": "hba1c"}), ("CBC_J", {"LBXHGB": "hb"}),
          ("VIC_J", {"LBXVIC": "vic"}), ("VID_J", {"LBXVIDMS": "vitd"}),
          ("FOLFMS_J", {"LBDFOT": "fol_ngml", "LBDFOTSI": "fol", "WTFOL2YR": "w_fol_alt"}),
          ("VITAEC_J", {"LBXBEC": "bkar_t", "LBXCBC": "bkar_c", "LBXVIA": "retinol", "LBXVIE": "atoc"}),
          ("FERTIN_J", {"LBXFER": "ferritin"})],
}

DEMO_SUT = ["RIAGENDR", "RIDAGEYR", "RIDRETH1", "INDFMPIR", "RIDEXPRG", "WTMEC2YR", "SDMVSTRA", "SDMVPSU"]


def dongu_yukle(kod):
    d = None
    for ad, harita in DONGU[kod]:
        if harita is None:
            x = dosya_oku(ad, DEMO_SUT)
            x = x.rename(columns={"RIDAGEYR": "yas", "RIDRETH1": "etnik", "INDFMPIR": "pir",
                                  "WTMEC2YR": "w_mec", "SDMVSTRA": "strata", "SDMVPSU": "psu"})
            x["kadin"] = (x.RIAGENDR == 2).astype(float)
            x["gebe"] = (x.RIDEXPRG == 1)
            d = x.drop(columns=["RIAGENDR", "RIDEXPRG"])
            continue
        x = dosya_oku(ad, list(harita)).rename(columns=harita)
        d = d.merge(x, on="SEQN", how="left")
    if kod == "D":  # 2005-2006 kreatinin kalibrasyonu (BIOPRO_D belgesi)
        d["scr"] = -0.016 + 0.978 * d["scr"]
    if "crp_mgdl" in d:
        d["crp"] = d.pop("crp_mgdl") * 10.0  # mg/dL -> mg/L
    if "bkar_t" in d:
        d["bkar"] = d["bkar_t"] + d["bkar_c"]  # toplam beta-karoten (trans + cis), ug/dL
    d["egfr"] = A.egfr_ckdepi2021(d.scr.values, d.yas.values, d.kadin.values.astype(bool))
    # serum folat ağırlığı: 2017-2018'de serum folat alt örneklemde ölçüldü, kendi ağırlığı WTFOL2YR
    d["w_fol"] = d["w_fol_alt"] if "w_fol_alt" in d else d["w_mec"]
    d["dongu"] = kod
    return d


_ONBELLEK = {}


def yukle(kodlar):
    parca = []
    for k in kodlar:
        if k not in _ONBELLEK:
            _ONBELLEK[k] = dongu_yukle(k)
        parca.append(_ONBELLEK[k])
    return pd.concat(parca, ignore_index=True)
