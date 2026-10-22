"""Freeze the stage 2 tissue panel measured in SPEC 3.3.

Writes data/encode_panel.tsv: 16 matched adult mouse tissues, their H3K27ac
experiment, the best mm10 peak file, peak stringency, the matched RNA-seq
experiment, and brain/periphery category.
"""
import json

import requests

BASE = "https://www.encodeproject.org"

BRAIN = {"cerebellum", "cortical plate", "layer of hippocampus",
         "left cerebral cortex", "olfactory bulb"}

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


ac = [r for r in d["h3k27ac"] if is_adult(r)]
rna = [r for r in d["rnaseq"] if is_adult(r)]

# One H3K27ac experiment per tissue: prefer the one with replicated peaks.
best = {}
for r in ac:
    js = requests.get(f"{BASE}/experiments/{r['accession']}/?format=json",
                      headers={"Accept": "application/json"}, timeout=120).json()
    peaks = [f for f in js.get("files", [])
             if f.get("status") == "released" and f.get("assembly") == "mm10"
             and f.get("file_format") == "bed"
             and f.get("output_type") in {"replicated peaks", "pseudoreplicated peaks"}]
    if not peaks:
        continue
    peaks.sort(key=lambda f: ("replicated" != f["output_type"].split()[0],
                              -(f.get("file_size") or 0)))
    p = peaks[0]
    cand = (r["tissue"], r["accession"], p["accession"], p["href"],
            p["output_type"], r["summary"])
    prev = best.get(r["tissue"])
    if prev is None or (prev[4] != "replicated peaks" and p["output_type"] == "replicated peaks"):
        best[r["tissue"]] = cand

rna_by_tissue = {}
for r in rna:
    rna_by_tissue.setdefault(r["tissue"], []).append(r)

cols = ["tissue", "category", "h3k27ac_experiment", "peak_file", "peak_href",
        "peak_stringency", "rna_experiments", "biosample_summary"]
lines = ["\t".join(cols)]
for t in sorted(best):
    tissue, exp, pf, href, ot, summ = best[t]
    rl = rna_by_tissue.get(t, [])
    # prefer RNA experiments whose biosample summary matches exactly
    exact = [r["accession"] for r in rl if r["summary"] == summ]
    accs = exact or [r["accession"] for r in rl]
    lines.append("\t".join([
        tissue,
        "brain" if tissue in BRAIN else "periphery",
        exp, pf, href, ot,
        ",".join(sorted(accs)),
        summ,
    ]))

with open("data/encode_panel.tsv", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

n_brain = sum(1 for ln in lines[1:] if ln.split("\t")[1] == "brain")
print(f"wrote data/encode_panel.tsv  {len(lines)-1} tissues "
      f"({n_brain} brain, {len(lines)-1-n_brain} periphery)")
for ln in lines[1:]:
    f = ln.split("\t")
    print(f"  {f[1]:9s} {f[0]:24s} {f[2]:12s} {f[3]:12s} {f[5]:24s} rna={f[6][:30]}")
