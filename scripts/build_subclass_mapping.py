"""Phase 0c: map the 275 CATlas ATAC subclass BED files onto the 338
transcriptomic subclasses.

The two label sets are maintained independently, so this produces a candidate
mapping plus an explicit list of what does NOT match. The unmatched list is the
point: those subclasses have no chromatin data and must be reported as such,
never scored as zero (SPEC 3.2.2).
"""
import csv
import difflib
import re

import requests

CATLAS = "https://decoder-genetics.wustl.edu/data/catlas/wholemousebrain/cCREs/"
BIGWIG = "https://decoder-genetics.wustl.edu/data/catlas/wholemousebrain/bigwig/"
TAX = "data/taxonomy/cluster_to_cluster_annotation_membership.csv"


def canon(s):
    """Canonical key tolerant of the two naming conventions."""
    s = s.strip()
    s = re.sub(r"^\d+\s+", "", s)          # RNA subclasses carry a numeric prefix
    s = s.replace("_", " ").replace("/", "-").replace(".", "-")
    s = re.sub(r"\s+", " ", s).strip().lower()
    return s


# --- ATAC side -------------------------------------------------------------
html = requests.get(CATLAS, timeout=180).text
atac = sorted({m for m in re.findall(r'href="([^"]+?)\.bed"', html)})
print(f"ATAC subclass BED files : {len(atac)}")

# --- bigWig side: same subclasses, different separator convention ---------
bw_html = requests.get(BIGWIG, timeout=180).text
bws = sorted({m for m in re.findall(r'href="([^"]+?)\.bw"', bw_html)})
print(f"ATAC subclass bigWigs   : {len(bws)}")
bw_key = {canon(b): b for b in bws}

# --- RNA side --------------------------------------------------------------
rna = set()
with open(TAX, encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        if row["cluster_annotation_term_set_name"] == "subclass":
            rna.add(row["cluster_annotation_term_name"])
rna = sorted(rna)
print(f"RNA subclasses          : {len(rna)}")

a_key = {canon(a): a for a in atac}
r_key = {canon(r): r for r in rna}

matched = sorted(set(a_key) & set(r_key))
atac_only = sorted(set(a_key) - set(r_key))
rna_only = sorted(set(r_key) - set(a_key))

print(f"\nexact key matches       : {len(matched)}")
print(f"ATAC with no RNA match  : {len(atac_only)}")
print(f"RNA with no ATAC match  : {len(rna_only)}")

# --- fuzzy suggestions for the leftovers ----------------------------------
suggest = {}
for k in atac_only:
    close = difflib.get_close_matches(k, rna_only, n=1, cutoff=0.80)
    if close:
        suggest[k] = close[0]

if suggest:
    print(f"\nfuzzy candidates needing a human decision ({len(suggest)}):")
    for k, v in sorted(suggest.items()):
        print(f"  ATAC {a_key[k]:42s} -> RNA {r_key[v]}")

resid = [k for k in rna_only if k not in set(suggest.values())]
print(f"\nRNA subclasses with NO chromatin data, even fuzzy: {len(resid)}")
for k in resid[:40]:
    print(f"  {r_key[k]}")
if len(resid) > 40:
    print(f"  ... and {len(resid)-40} more")

# --- write ----------------------------------------------------------------
bw_missing = []
with open("data/subclass_mapping.tsv", "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["rna_subclass", "atac_bed", "atac_bigwig", "match_type", "needs_review"])
    for k in matched:
        bw = bw_key.get(k)
        if bw is None:
            bw_missing.append(a_key[k])
        w.writerow([r_key[k], a_key[k] + ".bed",
                    (bw + ".bw") if bw else "", "exact", "no"])
    for k, v in sorted(suggest.items()):
        bw = bw_key.get(k)
        w.writerow([r_key[v], a_key[k] + ".bed",
                    (bw + ".bw") if bw else "", "fuzzy", "YES"])
    for k in resid:
        w.writerow([r_key[k], "", "", "none", "no"])

print(f"\nBED entries with a matching bigWig: {len(matched)-len(bw_missing)}/{len(matched)}")
if bw_missing:
    print(f"  no bigWig for: {', '.join(bw_missing[:10])}")
print("wrote data/subclass_mapping.tsv")
