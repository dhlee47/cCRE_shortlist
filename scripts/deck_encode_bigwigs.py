"""Resolve ENCODE H3K27ac fold-change-over-control bigWig URLs for the panel.

Slide 5 shows continuous acetylation signal, not just peak calls, so we need
the signal tracks. They are range-read over HTTP like the CATlas tracks and
never downloaded.
"""
import csv
import json

import requests

PANEL = "data/encode_panel.tsv"
OUT = "data/deck/encode_h3k27ac_bigwigs.json"
BASE = "https://www.encodeproject.org"
WANT = ("fold change over control", "signal p-value")


def main():
    rows = list(csv.DictReader(open(PANEL, encoding="utf-8"), delimiter="\t"))
    out = {}
    for row in rows:
        acc = row["h3k27ac_experiment"]
        js = requests.get(f"{BASE}/experiments/{acc}/?format=json",
                          headers={"Accept": "application/json"},
                          timeout=180).json()
        best = None
        for f in js.get("files", []):
            if (f.get("status") != "released" or f.get("assembly") != "mm10"
                    or f.get("file_format") != "bigWig"):
                continue
            ot = f.get("output_type", "")
            if ot not in WANT:
                continue
            # prefer fold change, and prefer the pooled/replicated file
            score = (WANT.index(ot), -(len(f.get("biological_replicates") or [])))
            if best is None or score < best[0]:
                best = (score, f)
        if best is None:
            print(f"  {row['tissue']:24s} NO bigWig")
            continue
        f = best[1]
        out[row["tissue"]] = {
            "category": row["category"],
            "experiment": acc,
            "file": f["accession"],
            "output_type": f["output_type"],
            "url": BASE + f["href"],
            "size_mb": round((f.get("file_size") or 0) / 1e6, 1),
        }
        print(f"  {row['tissue']:24s} {f['accession']}  {f['output_type']}  "
              f"{out[row['tissue']]['size_mb']} MB")

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(f"\nwrote {OUT}  ({len(out)} tissues)")


if __name__ == "__main__":
    main()
