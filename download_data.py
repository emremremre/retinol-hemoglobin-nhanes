"""Downloads the public NHANES files used in this study from the CDC website (about 0.8 GB).

Usage: python download_data.py [package_folder]

The list is in data_files.csv: target path, address, size and SHA-256 of the copy used in the study
(downloaded in December 2026). A file whose hash differs is kept and reported: CDC sometimes revises
its files, and results can then differ slightly. Files already present with the right hash are skipped.
"""
import concurrent.futures as cf
import csv
import hashlib
import os
import sys
import urllib.request

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def get(r):
    out = os.path.join(ROOT, *r["path"].split("/"))
    if os.path.exists(out) and sha(out) == r["sha256"]:
        return r["path"], "present"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    for _ in range(3):
        try:
            req = urllib.request.Request(r["url"], headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=300) as c, open(out + ".part", "wb") as f:
                while True:
                    b = c.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            os.replace(out + ".part", out)
            return r["path"], "ok" if sha(out) == r["sha256"] else "DIFFERENT HASH"
        except Exception as e:  # network errors: try again
            err = e
    return r["path"], f"FAILED: {err}"


if __name__ == "__main__":
    rows = list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_files.csv"),
                                    encoding="utf-8")))
    counts = {}
    with cf.ThreadPoolExecutor(6) as pool:
        for path, status in pool.map(get, rows):
            key = status.split(":")[0]
            counts[key] = counts.get(key, 0) + 1
            if key not in ("ok", "present"):
                print(path, status)
    print(f"{len(rows)} files:", counts)
    sys.exit(1 if "FAILED" in counts else 0)
