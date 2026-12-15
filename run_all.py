"""Runs the analyses in the order of the manuscript.

Usage: python run_all.py            everything (about 10 minutes; the wide scan uses 20 processes)
       python run_all.py --no-scan  without the wide scan of 3,518 pairs

Results are written to dallar/sekil_taramasi/sonuc and sonuc_genis, printed output to logs/.
Then run compare_outputs.py to compare them with reference_outputs/.
"""
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
BRANCH = os.path.join(ROOT, "dallar", "sekil_taramasi")
OUT, WIDE, LOG = os.path.join(BRANCH, "sonuc"), os.path.join(BRANCH, "sonuc_genis"), os.path.join(ROOT, "logs")
STEPS = [
    ("sentetik_test", []),                      # simulated data: does the shape rule work?
    ("tarama", [OUT]),                          # scan of 41 pairs (plan 1)
    ("analiz_retinol_hb", [OUT]),               # inflammation and other covariates (plan 2); Table 1
    ("analiz_retinol_hb_ek", [OUT]),            # supplements, subgroups, NHANES III (plan 3); Table 1
    ("genis_tarama", [WIDE]),                   # wide scan (plan 4)
    ("genis_ozet", [WIDE]),
    ("analiz_retinol_rdw", [OUT]),              # RDW (plan 5); Table 2
    ("retinol_m2_ayristir", []),                # post hoc: M2 covariates one at a time
    ("sonradan_zhou_demir", [OUT]),             # post hoc: linear model, strata of iron status
    ("analiz_demir_hastalik", ["sahte"]),       # plan 6, simulated outcome
    ("analiz_demir_hastalik", ["gercek"]),      # plan 6, real data; Table 3
    ("bagimsiz_denetim", [ROOT]),               # second program, shares no code with the rest
    ("makale_sekiller", [OUT, os.path.join(ROOT, "figures")]),
    ("makale_sekil4_rdw", [OUT, os.path.join(ROOT, "figures")]),
]

if __name__ == "__main__":
    for k in (OUT, WIDE, LOG, os.path.join(ROOT, "figures")):
        os.makedirs(k, exist_ok=True)
    failed = 0
    for name, args in STEPS:
        if "--no-scan" in sys.argv and name.startswith("genis"):
            continue
        t = time.time()
        log = name + ("_sahte" if args == ["sahte"] else "") + ".txt"
        with open(os.path.join(LOG, log), "w", encoding="utf-8") as f:
            r = subprocess.run([sys.executable, "-I", "-X", "utf8", os.path.join(BRANCH, "kod", name + ".py"), *args],
                               stdout=f, stderr=subprocess.STDOUT, cwd=BRANCH)
        failed += r.returncode != 0
        print(f"{name:24s} {' '.join(a for a in args if len(a) < 10):8s} exit {r.returncode}  {time.time() - t:5.0f} s",
              flush=True)
    sys.exit(1 if failed else 0)
