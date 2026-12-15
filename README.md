# Serum retinol and hemoglobin above the vitamin A deficiency cutoff in US adults: analysis code

This folder contains the code, the analysis plans and the results for the manuscript "Serum retinol and hemoglobin above the vitamin A deficiency cutoff in US adults: a nonlinear association largely shared with iron, protein and health status" (Emre Öktem). It contains no participant data. The data are public files of the US National Health and Nutrition Examination Survey (NHANES) and are downloaded from the CDC website by a script.

The code, the plans and the printed output were written by an AI assistant (Claude, Anthropic). File names, code comments and printed output are in Turkish; a short glossary is at the end of this page.

## Reproducing the results

You need Python 3.12 and about 1 GB of free disk space.

```
pip install -r requirements.txt
python download_data.py
python run_all.py
python compare_outputs.py
```

`download_data.py` fetches 204 files (0.8 GB) and checks each one against the SHA-256 hash of the copy used in the study. `run_all.py` runs every analysis in the order of the manuscript. The wide scan is the slowest step and uses 20 processes; `python run_all.py --no-scan` leaves it out. `compare_outputs.py` compares the new results with `reference_outputs/`, which holds the results reported in the manuscript.

## What is where

| Manuscript | Script (in `dallar/sekil_taramasi/kod/`) | Result (in `reference_outputs/`) |
|---|---|---|
| Scan of 41 pairs | `tarama.py` | `sonuc/kesif.csv`, `sonuc/tekrar.csv` |
| Table 1, Figure 2, inflammation and kidney function | `analiz_retinol_hb.py`, `analiz_retinol_hb_ek.py` | `sonuc/retinol_hb.csv`, `sonuc/retinol_hb_ek.csv` |
| Figure 1 | same scripts | `sonuc/retinol_hb_egriler.csv`, `sonuc/retinol_hb_ek_egriler.csv` |
| Supplements, subgroups, NHANES III, Figure 3 | `analiz_retinol_hb_ek.py` | `sonuc/retinol_hb_ek.csv`, `sonuc/retinol_hb_ek_hetero.csv` |
| Wide scan of 3,518 pairs | `genis_tarama.py`, `genis_ozet.py` | `sonuc_genis/` |
| Table 2, Figure 4 | `analiz_retinol_rdw.py` | `sonuc/retinol_rdw.csv`, `sonuc/retinol_rdw_egriler.csv` |
| Post hoc: M2 covariates one at a time | `retinol_m2_ayristir.py` | `logs/retinol_m2_ayristir.txt` |
| Post hoc: linear model, strata of iron status | `sonradan_zhou_demir.py` | `sonuc/sonradan_zhou_demir.csv` |
| Table 3, iron status, albumin and illness combined | `analiz_demir_hastalik.py gercek` | `sonuc/demir_hastalik.csv`, `sonuc/demir_hastalik_birlesik.csv` |
| Tests with simulated data | `sentetik_test.py`, `analiz_demir_hastalik.py sahte` | `logs/sentetik_test.txt`, `logs/analiz_demir_hastalik_sahte.txt` |
| Second program | `bagimsiz_denetim.py` | `logs/bagimsiz_denetim.txt` |

`kod/` holds three shared modules: weighted regression with Taylor linearization (`analiz.py`), the spline basis (`analiz_artefakt.py`) and the NHANES III reader (`nhanes3_oku.py`). `inventories/` holds the single-variable distributions and sample sizes that were looked at before the plans were written. The folder names are those of the original project, because the sealed scripts contain relative paths.

`bagimsiz_denetim.py` recalculates Tables 1, 2 and 3 without importing any other file of this package. It uses its own spline basis, regression and a jackknife for the confidence intervals. It was written by the same assistant, so it guards against coding errors but is not an independent replication.

## The plans and what their hashes show

The six plans are in `dallar/sekil_taramasi/` as Markdown files in Turkish, each with a `.sha256` file. They are unchanged since they were sealed. An English summary is in `PLANS_EN.md`.

| Plan | Sealed (December 2026, UTC+3) |
|---|---|
| `HIPOTEZ_onkayit.md`, scan of 41 pairs | 11 Dec, 22:38 |
| `HIPOTEZ_retinol_hb_onkayit.md`, inflammation | 11 Dec, 22:51 |
| `HIPOTEZ_retinol_hb_ek_onkayit.md`, supplements, subgroups, NHANES III | 11 Dec, 23:02 |
| `HIPOTEZ_genis_onkayit.md`, wide scan | 11 Dec, 23:05 |
| `HIPOTEZ_retinol_rdw_onkayit.md`, RDW | 11 Dec, 23:35 |
| `DEMIR_HASTALIK_plan.md`, iron status, albumin and illness combined | 15 Dec, 00:11 |

The plans were written and sealed locally before each analysis. They were not publicly registered. The hashes show that the files have not changed since the hash was written down; they do not prove when that happened. The first five files use the Turkish word "ön kayıt" (preregistration) in their titles; they are not registrations in a public registry. The sixth plan was written after the main results were known.

`analiz_retinol_hb_ek.py`, `analiz_retinol_rdw.py` and `analiz_demir_hastalik.py gercek` check the hash of their plan and stop if it does not match. Do not let an editor or Git change the line endings of these files.

## Licence

Code: MIT. Plans, reports, outputs and figures: CC BY 4.0. See `LICENSE`. The NHANES data are public and are not included here.

## Glossary

| Turkish | English |
|---|---|
| alt kol (L), üst kol (U) | lower arm, upper arm |
| keşif, tekrar | discovery, replication |
| EŞİK/PLATO, eşik kalır, zayıfladı, açıklandı | threshold or plateau, retained, weakened, explained |
| kalıyor, kısmen, açıklanıyor | remains, partly explained, explained |
| küçülme | attenuation |
| sonuç, sonradan, sahte, gerçek, örnek | result, post hoc, simulated, real, sample |
| demir, hastalık, albümin, hepsi (TAM) | iron, illness, albumin, all together |
| takviye (TAK), erkek, kadın | supplement, men, women |
| K, T, B, D3 | 2003–2006, 2017–2018, 1999–2002, NHANES III |
| GA, SS | confidence interval, standard deviation |
