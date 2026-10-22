"""Confirm the stage 2 data path: for each ADULT mouse H3K27ac tissue
experiment, find the mm10 replicated-peak and signal files and verify one
is actually fetchable.
"""
import json

import requests

BASE = "https://www.encodeproject.org"
d = json.load(open("data/encode_coverage.json", encoding="utf-8"))


def is_adult(r):
    if "adult" in r["life_stage"]:
        return True
    if r["age_units"] == "week":
        try:
            return max(float(a) for a in r["age"].split(",") if a) >= 7
        except ValueError:
            return False
    return False


adult = [r for r in d["h3k27ac"] if is_adult(r)]
print(f"adult H3K27ac tissue experiments: {len(adult)}\n")

WANT_PEAK = {"replicated peaks", "pseudoreplicated peaks", "peaks"}
WANT_SIG = {"fold change over control", "signal p-value"}

rows, first_peak = [], None
for r in sorted(adult, key=lambda x: x["tissue"]):
    acc = r["accession"]
    js = requests.get(f"{BASE}/experiments/{acc}/?format=json",
                      headers={"Accept": "application/json"}, timeout=120).json()
    peaks, sigs = [], []
    for f in js.get("files", []):
        if f.get("status") != "released" or f.get("assembly") != "mm10":
            continue
        ot = f.get("output_type", "")
        if ot in WANT_PEAK and f.get("file_format") == "bed":
            peaks.append((ot, f["accession"], f.get("href"), f.get("file_size") or 0))
        elif ot in WANT_SIG and f.get("file_format") == "bigWig":
            sigs.append((ot, f["accession"], f.get("href"), f.get("file_size") or 0))
    peaks.sort(key=lambda p: ("replicated" not in p[0], -p[3]))
    rows.append((r["tissue"], acc, len(peaks), len(sigs),
                 peaks[0][0] if peaks else "-"))
    if peaks and first_peak is None:
        first_peak = (r["tissue"], peaks[0])

print(f"{'tissue':26s} {'experiment':12s} {'peak':>5s} {'bigWig':>7s}  best peak type")
for t, acc, np_, ns, bt in rows:
    print(f"{t:26s} {acc:12s} {np_:5d} {ns:7d}  {bt}")

n_ok = sum(1 for _, _, np_, _, _ in rows if np_ > 0)
n_sig = sum(1 for _, _, _, ns, _ in rows if ns > 0)
print(f"\nexperiments with mm10 peaks  : {n_ok}/{len(rows)}")
print(f"experiments with mm10 bigWig : {n_sig}/{len(rows)}")

if first_peak:
    tissue, (ot, facc, href, size) = first_peak
    url = BASE + href
    print(f"\nfetch test -> {tissue} / {facc} / {ot} / {size/1e6:.1f} MB")
    rr = requests.get(url, timeout=300)
    rr.raise_for_status()
    import gzip
    import io
    txt = gzip.GzipFile(fileobj=io.BytesIO(rr.content)).read().decode()
    lines = txt.strip().split("\n")
    print(f"  OK  {len(rr.content)/1e6:.1f} MB downloaded, {len(lines):,} peaks")
    print("  first row:", lines[0][:110])
