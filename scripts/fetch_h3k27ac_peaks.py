"""Phase 1: fetch the 16 panel tissues' H3K27ac replicated-peak files.

Tiny compared with everything else, roughly 20 MB total, so these are cached
locally rather than range-read.
"""
import csv
import gzip
import io
import os
import time

import requests

PANEL = "data/encode_panel.tsv"
OUT = "data/h3k27ac"
BASE = "https://www.encodeproject.org"


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = list(csv.DictReader(open(PANEL, encoding="utf-8"), delimiter="\t"))
    total = 0
    for row in rows:
        tissue, href = row["tissue"], row["peak_href"]
        dest = os.path.join(OUT, f"{row['peak_file']}.bed")
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            n = sum(1 for _ in open(dest, encoding="utf-8"))
            total += os.path.getsize(dest)
            print(f"  cached  {tissue:24s} {row['peak_file']}  {n:,} peaks")
            continue
        for attempt in range(1, 4):
            try:
                r = requests.get(BASE + href, timeout=300)
                r.raise_for_status()
                raw = r.content
                if href.endswith(".gz"):
                    raw = gzip.GzipFile(fileobj=io.BytesIO(raw)).read()
                tmp = dest + ".part"
                with open(tmp, "wb") as fh:
                    fh.write(raw)
                os.replace(tmp, dest)
                n = raw.count(b"\n")
                total += len(raw)
                print(f"  fetched {tissue:24s} {row['peak_file']}  {n:,} peaks "
                      f"({len(raw)/1e6:.1f} MB)", flush=True)
                break
            except Exception as e:                   # noqa: BLE001
                if attempt == 3:
                    print(f"  FAILED  {tissue}: {e}")
                else:
                    time.sleep(3 * attempt)
    print(f"\ntotal {total/1e6:.1f} MB in {OUT}")


if __name__ == "__main__":
    main()
