"""Compares new results with reference_outputs/ (the results reported in the manuscript).

Usage: python compare_outputs.py
Numbers are compared as numbers; the largest difference in each file is printed.
"""
import csv
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
REF, BRANCH = os.path.join(ROOT, "reference_outputs"), os.path.join(ROOT, "dallar", "sekil_taramasi")


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.reader(f))


def number(x):
    try:
        return float(x)
    except ValueError:
        return None


bad = 0
for folder in ("sonuc", "sonuc_genis"):
    for name in sorted(os.listdir(os.path.join(REF, folder))):
        if not name.endswith(".csv"):
            continue
        new = os.path.join(BRANCH, folder, name)
        if not os.path.exists(new):
            print(f"{folder}/{name}: not produced")
            bad += 1
            continue
        a, b = rows(os.path.join(REF, folder, name)), rows(new)
        text, biggest, cells = 0, 0.0, 0
        same_shape = len(a) == len(b) and all(len(x) == len(y) for x, y in zip(a, b))
        if same_shape:
            for x, y in zip(a, b):
                for u, v in zip(x, y):
                    cells += 1
                    p, q = number(u), number(v)
                    if p is None or q is None or math.isnan(p) or math.isnan(q):
                        text += u != v
                    else:
                        biggest = max(biggest, abs(p - q) / max(1.0, abs(p)))
        ok = same_shape and not text and biggest < 1e-6
        bad += not ok
        print(f"{folder}/{name}: {'same' if ok else 'DIFFERENT'}  ({cells} cells, largest difference {biggest:.1e}"
              + (f", {text} text differences" if text else "") + ("" if same_shape else ", different shape") + ")")


def lines(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        return [s.rstrip() for s in f if s.strip()]


for name in sorted(os.listdir(os.path.join(REF, "logs"))):
    new = os.path.join(ROOT, "logs", name)
    if os.path.exists(new):
        a, b = lines(os.path.join(REF, "logs", name)), lines(new)
        d = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
        bad += d > 0
        print(f"logs/{name}: {'same text' if d == 0 else str(d) + ' lines differ'}")
sys.exit(1 if bad else 0)
