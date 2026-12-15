"""Retinol–hemoglobin ek analizi için veri: takviye kullanımı (K, T, B) ve NHANES III.

tak_any: son 30 günde herhangi bir besin takviyesi (DSD010: 1 evet -> 1, 2 hayır -> 0, diğer -> NaN)
tak_A:   A vitamini ya da karotenoid içeren en az bir takviye (ürün -> NHANES takviye veritabanı içerik listesi).
         Kullanılan bir ürün veritabanında eşleşmezse ve eşleşen hiçbir ürün A içermiyorsa NaN.
NHANES III: ana projenin nhanes3_oku.py okuyucusu ve eksik kodları; kreatinin 0,960*CEP - 0,184 (ana analizdeki gibi).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import veri_yukle as V  # noqa: E402  (ana kod klasörünü sys.path'e ekler)
import veri_yukle_ret as R  # noqa: E402
import analiz as A  # noqa: E402
import nhanes3_oku as N3  # noqa: E402  (ana projenin okuyucusu; değiştirilmez)

A_DESEN = re.compile(r"VITAMIN A|CAROT|RETIN")
DSQ = {"C": ("DSQ1_C", "DSQ2_C", "sid"), "D": ("DSQ1_D", "DSQ2_D", "sid"),
       "A": ("DSQFILE1", "DSQFILE2", "sid"), "B": ("DSQ1_B", "DSQ2_B", "sid"), "J": ("DSQTOT_J", "DSQIDS_J", "DSDPID")}

_ICERIK = None


def a_icerik():
    """DSDPID ve eski kimlik (sid) -> ürün A vitamini/karotenoid içeriyor mu (bool)."""
    global _ICERIK
    if _ICERIK is None:
        klasor = os.path.join(V.KOK, "veri")
        pi = pd.read_sas(f"{klasor}/DSPI.xpt", format="xport", encoding="latin1")
        ii = pd.read_sas(f"{klasor}/DSII.xpt", format="xport", encoding="latin1")
        ii["a"] = ii.DSDINGR.astype(str).str.upper().str.contains(A_DESEN)
        a_urun = ii.groupby("DSDPID").a.any()
        pi["a"] = pi.DSDPID.map(a_urun).fillna(False).astype(bool)
        pi["sid"] = pi.DSDSUPID.astype(str).str.strip()
        pi.loc[pi.DSDSUPID.isna() | pi.sid.isin(["", "nan"]), "sid"] = np.nan
        _ICERIK = pi[["DSDPID", "sid", "a"]]
    return _ICERIK


def takviye(kod):
    kisi_ad, urun_ad, anahtar = DSQ[kod]
    kisi = V.dosya_oku(kisi_ad, ["DSD010"])
    ur = pd.read_sas(next(os.path.join(k, f"{urun_ad}.xpt") for k in V.KLASORLER
                          if os.path.exists(os.path.join(k, f"{urun_ad}.xpt"))), format="xport", encoding="latin1")
    if anahtar == "sid":
        ur["sid"] = ur.DSDSUPID.astype(str).str.strip()
    ic = a_icerik().dropna(subset=[anahtar]).drop_duplicates(anahtar)[[anahtar, "a"]]
    ur = ur.merge(ic, on=anahtar, how="left")
    ur["a_evet"] = ur.a.eq(True)
    ur["a_yok"] = ur.a.isna()
    g = ur.groupby("SEQN").agg(a_var=("a_evet", "any"), eslesmeyen=("a_yok", "any"), urun=("a_yok", "size"))
    d = kisi.merge(g, on="SEQN", how="left")
    d["tak_any"] = np.where(d.DSD010 == 1, 1.0, np.where(d.DSD010 == 2, 0.0, np.nan))
    a_var = d.a_var.astype("boolean").fillna(False).to_numpy(dtype=bool)
    eksik = d.eslesmeyen.astype("boolean").fillna(False).to_numpy(dtype=bool)
    d["tak_A"] = np.where(d.tak_any == 0, 0.0,
                          np.where(d.tak_any == 1, np.where(a_var, 1.0, np.where(eksik, np.nan, 0.0)), np.nan))
    return d[["SEQN", "tak_any", "tak_A", "urun", "eslesmeyen"]].rename(columns={"urun": "tak_urun", "eslesmeyen": "tak_eslesmeyen"})


def yukle(kodlar):
    parca = []
    for k in kodlar:
        d = R.dongu(k).merge(takviye(k), on="SEQN", how="left")
        parca.append(d)
    return pd.concat(parca, ignore_index=True)


# ---------------- NHANES III ----------------
N3_KLASOR = os.path.join(V.KOK, "veri", "nhanes3")
N3_EKSIK = {"DMPPIR": [888888], "BMPBMI": [8888], "CEP": [8888], "COP": [88888, 8888], "VAP": [888],
            "HGP": [88888], "CRP": [88888], "MAPF12R": [8, 9], "HAX1A": [8, 9],
            "WCP": [88888], "AMP": [888], "GGPSI": [8888], "DRPNALCO": [8888, 88888]}


def nhanes3():
    lab = N3.oku(N3_KLASOR, "lab", ["DMARETHN", "HSSEX", "HSAGEIR", "DMPPIR", "SDPPHASE", "SDPPSU6", "SDPSTRA6",
                                    "WTPFEX6", "VAP", "HGP", "CRP", "CEP", "WCP", "AMP", "GGPSI"])
    lab2 = N3.oku(N3_KLASOR, "lab2", ["COP"])
    exam = N3.oku(N3_KLASOR, "exam", ["BMPBMI", "MAPF12R"])
    ax = N3.oku(N3_KLASOR, "adultx", ["HAX1A"])
    dr = N3.oku(N3_KLASOR, "examdr", ["DRPNALCO"])
    d = (lab.merge(lab2, on="SEQN", how="left").merge(exam, on="SEQN", how="left")
            .merge(ax, on="SEQN", how="left").merge(dr, on="SEQN", how="left"))
    for s, kodlar in N3_EKSIK.items():
        d.loc[d[s].isin(kodlar), s] = np.nan
    out = pd.DataFrame({
        "SEQN": d.SEQN, "yas": d.HSAGEIR, "kadin": (d.HSSEX == 2).astype(float),
        "gebe": d.MAPF12R == 1, "pir": d.DMPPIR, "bmi": d.BMPBMI, "kot": d.COP,
        "w_mec": d.WTPFEX6, "w_fol": d.WTPFEX6, "strata": d.SDPSTRA6, "psu": d.SDPPSU6,
        "retinol": d.VAP, "hb": d.HGP, "crp": d.CRP * 10.0,  # mg/dL -> mg/L
        "scr": 0.960 * d.CEP - 0.184,
        "wbc": d.WCP, "alb": d.AMP, "ggt": d.GGPSI, "alkol": d.DRPNALCO,
        "tak_any": np.where(d.HAX1A == 1, 1.0, np.where(d.HAX1A == 2, 0.0, np.nan)),
        "tak_A": np.nan,
        "dongu": np.where(d.SDPPHASE == 2, "F2", "F1"),
    })
    # Irk: NHANES III DMARETHN (1 Hisp. olmayan beyaz, 2 Hisp. olmayan siyah, 3 Meksika kökenli, 4 diğer)
    # sekil.tasarim RIDRETH1 kodlarıyla gösterge üretir (ref 3 = beyaz). Aynı anlama eşlenir:
    # beyaz -> 3, siyah -> 4, Meksika kökenli -> 1, diğer -> 5.
    out["etnik"] = d.DMARETHN.map({1: 3, 2: 4, 3: 1, 4: 5})
    out["egfr"] = A.egfr_ckdepi2021(out.scr.values, out.yas.values, out.kadin.values.astype(bool))
    return out
