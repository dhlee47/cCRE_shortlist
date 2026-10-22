"""Brainwide accessibility profile of one or more elements.

Reads ALL 275 subclass tracks over a small window and summarises by taxonomy
class, so you can see where an element is open across the whole brain rather
than only in the cell types that were targeted.

    python scripts/profile_element.py chr17:30866078-30867086 chr17:...
"""
import csv
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, "src")
from ccre_find import atac, pipeline                    # noqa: E402

TAX = "data/taxonomy/cluster_to_cluster_annotation_membership.csv"
PAD = 10_000
BIN = 500


def subclass_to_class():
    by_alias = defaultdict(dict)
    with open(TAX, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            by_alias[row["cluster_alias"]][
                row["cluster_annotation_term_set_name"]] = \
                row["cluster_annotation_term_name"]
    out = {}
    for lv in by_alias.values():
        if lv.get("subclass") and lv.get("class"):
            out.setdefault(lv["subclass"], lv["class"])
    return out


def main():
    regions = []
    for arg in sys.argv[1:]:
        ch, rng = arg.split(":")
        s, e = rng.split("-")
        regions.append((ch, int(s), int(e)))
    if not regions:
        print("usage: profile_element.py chr17:30866078-30867086 [...]")
        return

    mapping = atac.load_mapping()
    s2c = subclass_to_class()
    subs = sorted(mapping)
    chrom = regions[0][0]
    ws = min(r[1] for r in regions) - PAD
    we = max(r[2] for r in regions) + PAD
    nbins = max(1, (we - ws) // BIN)

    print(f"reading all {len(subs)} subclass tracks over "
          f"{chrom}:{ws:,}-{we:,} ...", flush=True)
    sig = atac.signal(chrom, ws, we, [mapping[s]["bigwig"] for s in subs],
                      bins=nbins, workers=24)
    nfail = sum(1 for s in subs if sig.get(mapping[s]["bigwig"]) is None)
    if nfail:
        print(f"  {nfail} tracks failed and are excluded")

    idx = atac.CcreIndex()
    bed2sub = {mapping[s]["bed"][:-4]: s for s in subs}

    for (ch, s0, e0) in regions:
        i0 = max(0, (s0 - ws) // BIN)
        i1 = max(i0 + 1, min(nbins, (e0 - ws) // BIN + 1))
        vals = {}
        for s in subs:
            v = sig.get(mapping[s]["bigwig"])
            if v is not None:
                vals[s] = float(v[i0:i1].mean())
        callers = {bed2sub[idx.group_names[int(idx.group[j])]]
                   for j in idx.query(ch, s0, e0)
                   if idx.group_names[int(idx.group[j])] in bed2sub}

        by_class = defaultdict(list)
        for s, v in vals.items():
            by_class[s2c.get(s, "?")].append((v, s))

        allv = np.array(list(vals.values()))
        print(f"\n{'='*86}\n{ch}:{s0:,}-{e0:,}   "
              f"median across {len(vals)} subclasses = {np.median(allv):.3f}, "
              f"max = {allv.max():.2f}")
        print(f"  called as a cCRE in {len(callers)}/{len(vals)} subclasses")
        print(f"\n  {'class':34s} {'n':>3} {'max':>6} {'mean':>6} {'called':>7}  top subclass")
        print("  " + "-" * 92)
        rows = []
        for cl, lst in by_class.items():
            lst.sort(reverse=True)
            mx = lst[0][0]
            mean = float(np.mean([v for v, _ in lst]))
            ncall = sum(1 for _, s in lst if s in callers)
            rows.append((mx, cl, len(lst), mean, ncall, lst[0][1]))
        for mx, cl, n, mean, ncall, top in sorted(rows, reverse=True):
            if mx < 0.05:
                continue
            print(f"  {cl[:34]:34s} {n:3d} {mx:6.2f} {mean:6.2f} "
                  f"{ncall:3d}/{n:<3d}  {top[:34]}")
        quiet = [cl for mx, cl, *_ in rows if mx < 0.05]
        if quiet:
            print(f"\n  classes with max < 0.05 ({len(quiet)}): "
                  + ", ".join(sorted(c[:22] for c in quiet)))


if __name__ == "__main__":
    main()
