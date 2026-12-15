"""Geniş tarama özeti: kesif.csv + tekrar.csv (+ pubmed.csv varsa) -> ozet.txt
Kullanım: python -I genis_ozet.py <sonuc_genis_klasoru>
"""
import os
import sys

import pandas as pd

KONTROL = {("b12", "mma"): "EŞİK/PLATO (alt kol), negatif", ("folat", "hsis"): "EŞİK/PLATO (alt kol), negatif",
           ("vitd", "pth"): "EŞİK/PLATO (alt kol), negatif", ("vic", "urik"): "TERS U",
           ("retinol", "hb"): "EŞİK/PLATO (alt kol), pozitif"}

if __name__ == "__main__":
    k = sys.argv[1]
    K = pd.read_csv(os.path.join(k, "kesif.csv"))
    T = pd.read_csv(os.path.join(k, "tekrar.csv")) if os.path.exists(os.path.join(k, "tekrar.csv")) else None
    P = pd.read_csv(os.path.join(k, "pubmed.csv")) if os.path.exists(os.path.join(k, "pubmed.csv")) else None
    s = []
    tam = K[K.durum == "tamam"]
    s.append(f"Yönlü çift: {len(K)}; taranan: {len(tam)}; yetersiz örneklem: {(K.durum == 'yetersiz').sum()}; "
             f"hata: {K.durum.str.startswith('hata').sum()}")
    s.append(f"Keşif n ortancası {tam.n_kesif.median():.0f}, tekrar n ortancası {tam.n_tekrar.median():.0f}")
    s.append("")
    s.append("KEŞİF SINIFLARI (gerçek veri / sıfır kalibrasyonu)")
    a = tam.sinif.value_counts()
    b = tam.sinif_0.value_counts()
    for c in sorted(set(a.index) | set(b.index)):
        s.append(f"  {c:<24} {a.get(c, 0):>5} / {b.get(c, 0):>5}")
    s.append(f"  ADAY                     {int(tam.aday.sum()):>5} / {int(tam.aday_0.sum()):>5}")
    s.append(f"  Sıfır kalibrasyonuna göre adayların tahmini yanlış pozitif payı: "
             f"{tam.aday_0.sum() / max(tam.aday.sum(), 1):.1%}")
    if T is not None:
        s.append("")
        s.append("TEKRAR KARARLARI: " + ", ".join(f"{c} {n}" for c, n in T.karar.value_counts().items()))
        if "yontem_kaymasi_supheli" in T:
            s.append(f"Yöntem kayması şüphesi (TEKRARLANDI/KISMEN içinde): {int(T.yontem_kaymasi_supheli.sum())}")
        s.append("")
        s.append("POZİTİF KONTROLLER")
        for (x, y), bek in KONTROL.items():
            r = tam[(tam.x == x) & (tam.y == y)]
            if r.empty:
                s.append(f"  {x}->{y}: taranmadı")
                continue
            r = r.iloc[0]
            t = T[(T.x == x) & (T.y == y)]
            karar = t.karar.iloc[0] if len(t) else "aday değil"
            s.append(f"  {x}->{y}: beklenen {bek}; keşif {r.sinif} (q={r.q:.2g}, L={r.L:+.3g}, U={r.U:+.3g}, "
                     f"sapma {r.sapma_sd:.2f} SD), tekrar: {karar}")
        s.append("")
        s.append("TEKRARLANAN ÇİFTLER (kiriş sapmasına göre)")
        R = T[T.karar == "TEKRARLANDI"].copy()
        if P is not None:
            R = R.merge(P, on=["x", "y"], how="left")
        R = R.sort_values("sapma_sd", ascending=False)
        for _, r in R.iterrows():
            ek = f" PubMed {r.pubmed_toplam:.0f}/{r.pubmed_sekil:.0f}" if P is not None else ""
            z = " [YÖNTEM KAYMASI ŞÜPHESİ]" if r.get("yontem_kaymasi_supheli", False) else ""
            o = " (önceden görüldü)" if r.onceden else ""
            s.append(f"  {r.x}->{r.y}: {r.sinif}, sapma {r.sapma_sd:.2f} SD, c={r.c:.3g}, "
                     f"tekrar b1 {r.b1:+.3g} üst {r.ust:+.3g} (Holm p {r.b2_p_holm:.1e}), "
                     f"döngü {r.dongu_ayni_isaret}{ek}{z}{o}")
    open(os.path.join(k, "ozet.txt"), "w", encoding="utf-8").write("\n".join(s) + "\n")
    print("\n".join(s))
