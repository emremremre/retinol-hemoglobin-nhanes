"""Geniş tarama: 1999-2018 NHANES (10 döngü) laboratuvar, tansiyon ve vücut ölçüsü değişkenlerini ortak adlarla yükler.

Çıktı: her döngü için bir veri çerçevesi (satır = katılımcı) ve ALT_AGIRLIK sözlüğü
((döngü, değişken) -> alt örneklem ağırlığının sütun adı; yoksa değişken tam MEC örnekleminde ölçülmüştür).
Ham dosyalar ortak ../../veri ya da dalın veri/ klasöründen okunur. |x| < 1e-30 değerleri 0 yapılır.
"""
import os

import numpy as np
import pandas as pd

BURASI = os.path.dirname(os.path.abspath(__file__))
KOK = os.path.abspath(os.path.join(BURASI, "..", "..", ".."))
KLASORLER = [os.path.join(KOK, "veri"), os.path.join(BURASI, "..", "veri")]

DONGULER = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"]
YIL = dict(zip(DONGULER, ["1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008",
                          "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"]))

DOSYALAR = {
    "A": "DEMO BMX BPX LAB06 LAB18 LAB25 LAB10 LAB13 LAB11 LAB16 LAB18T4",
    "B": "DEMO_B BMX_B BPX_B L06_B L06VIT_B L40_B L25_B L10_B L13_B L11_B L16_B L40T4_B VID_B",
    "C": "DEMO_C BMX_C BPX_C L06COT_C L40_C L25_C L10_C L13_C L11_C L16_C L06BMT_C VID_C L06NB_C "
         "L45VIT_C L06VIT_C L06MH_C",
    "D": "DEMO_D BMX_D BPX_D COT_D BIOPRO_D CBC_D GHB_D HDL_D CRP_D ALB_CR_D PBCD_D VID_D FOLATE_D B12_D "
         "VITAEC_D VIC_D HCY_D PTH_D",
    "E": "DEMO_E BMX_E BPX_E BIOPRO_E CBC_E GHB_E HDL_E CRP_E ALB_CR_E COTNAL_E PBCD_E VID_E FOLATE_E THYROD_E",
    "F": "DEMO_F BMX_F BPX_F BIOPRO_F CBC_F GHB_F HDL_F CRP_F ALB_CR_F COTNAL_F PBCD_F VID_F FOLATE_F THYROD_F",
    "G": "DEMO_G BMX_G BPX_G BIOPRO_G CBC_G GHB_G HDL_G ALB_CR_G COTNAL_G PBCD_G VID_G FOLFMS_G FOLATE_G "
         "VITB12_G MMA_G THYROD_G",
    "H": "DEMO_H BMX_H BPX_H BIOPRO_H CBC_H GHB_H HDL_H ALB_CR_H COT_H PBCD_H VID_H FOLFMS_H FOLATE_H "
         "VITB12_H MMA_H",
    "I": "DEMO_I BMX_I BPX_I BIOPRO_I CBC_I GHB_I HDL_I HSCRP_I ALB_CR_I COT_I PBCD_I VID_I FOLFMS_I FOLATE_I",
    "J": "DEMO_J BMX_J BPX_J BIOPRO_J CBC_J GHB_J HDL_J HSCRP_J ALB_CR_J COT_J PBCD_J VID_J FOLFMS_J FOLATE_J "
         "VITAEC_J VIC_J",
}

# hedef değişken -> aday kaynak sütunlar (ilk bulunan kullanılır). Birim notu sağda.
KAYNAK = {
    # biyokimya profili
    "albumin": ["LBXSAL"],                      # g/dL
    "bun": ["LBXSBU"],                          # mg/dL
    "kalsiyum": ["LBXSCA"],                     # mg/dL
    "glukoz": ["LBXSGL"],                       # mg/dL, açlık değil
    "demir": ["LBXSIR"],                        # µg/dL
    "fosfor": ["LBXSPH", "LBDSPH"],             # mg/dL
    "bilirubin": ["LBXSTB", "LBDSTB"],          # mg/dL
    "tprotein": ["LBXSTP"],                     # g/dL
    "tg": ["LBXSTR"],                           # mg/dL, açlık değil
    "urik": ["LBXSUA"],                         # mg/dL
    "globulin": ["LBXSGB"],                     # g/dL
    "alt": ["LBXSATSI"],                        # U/L
    "ast": ["LBXSASSI"],                        # U/L
    "ggt": ["LBXSGTSI"],                        # U/L
    "alp": ["LBXSAPSI", "LBDSAPSI"],            # U/L
    "ldh": ["LBXSLDSI", "LBDSLDSI"],            # U/L
    "sodyum": ["LBXSNASI"],                     # mmol/L
    "potasyum": ["LBXSKSI"],                    # mmol/L
    "klorur": ["LBXSCLSI"],                     # mmol/L
    "bikarbonat": ["LBXSC3SI"],                 # mmol/L
    "tkol": ["LBXSCH"],                         # mg/dL
    # tam kan sayımı
    "lokosit": ["LBXWBCSI"], "notrofil": ["LBDNENO"], "lenfosit": ["LBDLYMNO"], "monosit": ["LBDMONO"],
    "eozinofil": ["LBDEONO"], "eritrosit": ["LBXRBCSI"], "hb": ["LBXHGB"], "mcv": ["LBXMCVSI"],
    "mch": ["LBXMCHSI"], "mchc": ["LBXMC"], "rdw": ["LBXRDW"], "trombosit": ["LBXPLTSI"], "mpv": ["LBXMPSI"],
    # diğer klinik
    "hdl": ["LBDHDL", "LBXHDD", "LBDHDD"],      # mg/dL
    "hba1c": ["LBXGH"],                         # %
    "_crp_mgdl": ["LBXCRP"], "_hscrp": ["LBXHSCRP"],
    "_uma": ["URXUMA"], "_ucr": ["URXUCR"],
    "tsh": ["LBXTSH", "LBXTSH1"],               # mIU/L
    "st4": ["LBXT4F"],                          # ng/dL
    "pth": ["LBXPT21"],                         # pg/mL
    # metaller
    "kursun": ["LBXBPB"], "kadmiyum": ["LBXBCD"], "civa": ["LBXTHG"], "selenyum": ["LBXBSE"],
    "manganez": ["LBXBMN"],
    # vitaminler ve beslenme
    "vitd": ["LBDVIDMS", "LBXVIDMS"],           # nmol/L
    "folat": ["LBXFOL", "LBDFOL", "LBDFOT"],    # ng/mL serum
    "efolat": ["LBXRBF", "LBDRBF", "LBDRFO"],   # ng/mL eritrosit
    "b12": ["LBXB12", "LBDB12"],                # pg/mL
    "hsis": ["LBXHCY", "LBDHCY"],               # µmol/L homosistein
    "_mma_umol": ["LBXMMA"], "_mma_nmol": ["LBXMMASI"],
    "retinol": ["LBXVIA"], "atok": ["LBXVIE", "LBXATC"], "gtok": ["LBXGTC"],
    "_bkar_t": ["LBXBEC"], "_bkar_c": ["LBXCBC"],
    "likopen": ["LBXLYC"], "lutein": ["LBXLUZ"], "kripto": ["LBXCRY"], "vic": ["LBXVIC"],
    # karıştırıcı
    "kot": ["LBXCOT"], "bmi": ["BMXBMI"], "_scr": ["LBXSCR", "LBDSCR"],
}

# Selenyum 1999-2000'de serumda (LBXSEL), sonra tam kanda ölçüldü; matris farklı olduğu için yalnız LBXBSE alınır.

DEMO_SUT = ["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "RIDEXPRG", "WTMEC2YR", "SDMVSTRA", "SDMVPSU"]


def _bul(ad):
    for k in KLASORLER:
        p = os.path.join(k, f"{ad}.xpt")
        if os.path.exists(p):
            return p
    raise FileNotFoundError(ad)


def _oku(ad):
    d = pd.read_sas(_bul(ad), format="xport")
    sayisal = d.select_dtypes("number").columns
    d[sayisal] = d[sayisal].mask(d[sayisal].abs() < 1e-30, 0.0)
    return d


def egfr_ckdepi2021(scr, yas, kadin):
    k = np.where(kadin, 0.7, 0.9)
    a = np.where(kadin, -0.241, -0.302)
    r = scr / k
    return 142 * np.minimum(r, 1) ** a * np.maximum(r, 1) ** -1.200 * 0.9938 ** yas * np.where(kadin, 1.012, 1.0)


def dongu(kod):
    """Bir döngüyü yükler. Döndürür: (veri çerçevesi, {değişken: alt örneklem ağırlık sütunu})."""
    adlar = DOSYALAR[kod].split()
    demo = _oku(adlar[0])[DEMO_SUT].copy()
    d = demo.set_index("SEQN")
    alt_agirlik = {}
    alinan = set()
    for ad in adlar[1:]:
        f = _oku(ad).drop_duplicates("SEQN").set_index("SEQN")
        wt = [c for c in f.columns if c.startswith("WT")]
        wt = wt[0] if wt else None
        for hedef, adaylar in KAYNAK.items():
            if hedef in alinan:
                continue
            for a in adaylar:
                if a in f.columns:
                    d[hedef] = f[a].reindex(d.index)
                    alinan.add(hedef)
                    if wt:
                        d["w_" + wt] = f[wt].reindex(d.index)
                        alt_agirlik[hedef] = "w_" + wt
                    break
        if ad.startswith("BPX"):
            sy = f[[c for c in f.columns if c.startswith("BPXSY")]]
            di = f[[c for c in f.columns if c.startswith("BPXDI")]].mask(lambda x: x <= 0)
            d["skb"] = sy.mean(axis=1).reindex(d.index)
            d["dkb"] = di.mean(axis=1).reindex(d.index)
    d = d.reset_index()
    # birim ve türetilmiş değişkenler
    if "_crp_mgdl" in d:
        d["crp"] = d["_crp_mgdl"] * 10
    elif "_hscrp" in d:
        d["crp"] = d["_hscrp"]
    if "_uma" in d and "_ucr" in d:
        d["acr"] = d["_uma"] / d["_ucr"] * 100
    if "_mma_umol" in d:
        d["mma"] = d["_mma_umol"] * 1000
    elif "_mma_nmol" in d:
        d["mma"] = d["_mma_nmol"]
    if "_bkar_t" in d:
        d["bkar"] = d["_bkar_t"] + d["_bkar_c"].fillna(0) if "_bkar_c" in d else d["_bkar_t"]
    scr = d["_scr"].astype(float)
    if kod == "A":
        scr = 1.013 * scr + 0.147
    elif kod == "D":
        scr = -0.016 + 0.978 * scr
    d["egfr"] = egfr_ckdepi2021(scr.values, d.RIDAGEYR.values, d.RIAGENDR.values == 2)
    d = d.rename(columns={"RIDAGEYR": "yas", "RIDRETH1": "etnik", "INDFMPIR": "pir",
                          "WTMEC2YR": "w_mec", "SDMVSTRA": "strata", "SDMVPSU": "psu_ic"})
    d["kadin"] = (d.RIAGENDR == 2).astype(float)
    d["gebe"] = d.RIDEXPRG == 1
    d["psu"] = d.strata * 10 + d.psu_ic
    d["dongu"] = kod
    d = d.drop(columns=[c for c in d.columns if c.startswith("_")] + ["RIAGENDR", "RIDEXPRG"])
    for k in ("crp", "acr", "mma", "bkar"):
        for kaynak in {"crp": ["_crp_mgdl", "_hscrp"], "acr": ["_uma"], "mma": ["_mma_umol", "_mma_nmol"],
                       "bkar": ["_bkar_t"]}[k]:
            if kaynak in alt_agirlik:
                alt_agirlik[k] = alt_agirlik[kaynak]
    alt_agirlik = {k: v for k, v in alt_agirlik.items() if not k.startswith("_")}
    return d, alt_agirlik


DEGISKENLER = ["albumin", "bun", "kalsiyum", "glukoz", "demir", "fosfor", "bilirubin", "tprotein", "tg", "urik",
               "globulin", "alt", "ast", "ggt", "alp", "ldh", "sodyum", "potasyum", "klorur", "bikarbonat", "tkol",
               "lokosit", "notrofil", "lenfosit", "monosit", "eozinofil", "eritrosit", "hb", "mcv", "mch", "mchc",
               "rdw", "trombosit", "mpv", "hdl", "hba1c", "crp", "acr", "skb", "dkb", "bmi", "egfr", "tsh", "st4",
               "pth", "kursun", "kadmiyum", "civa", "selenyum", "manganez", "vitd", "folat", "efolat", "b12", "hsis",
               "mma", "retinol", "atok", "gtok", "bkar", "likopen", "lutein", "kripto", "vic"]


def hepsi():
    """Tüm döngüleri yükler: (uzun veri çerçevesi, ALT_AGIRLIK {(döngü, değişken): sütun})."""
    parca, alt = [], {}
    for k in DONGULER:
        d, a = dongu(k)
        parca.append(d)
        for v, s in a.items():
            alt[(k, v)] = s
    return pd.concat(parca, ignore_index=True), alt
