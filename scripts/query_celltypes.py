"""Accessibility of given elements in a named set of cell types.

    python scripts/query_celltypes.py --regex "LSX|MS-SF|TRS|NDB" \
        --peaks data/benchmark/peakrankr_ranked.tsv --top 10

Reports, per element: which of the matching subclasses CALL a cCRE there
(binary, from the index) and the bigWig signal in each (quantitative).

Accessibility is permissive, not proof of activity. An element open in a
cell type may still not drive expression there; that needs testing.
"""
import argparse
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "src")
from ccre_find import atac, pipeline                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regex", required=True,
                    help="subclass name pattern, e.g. 'LSX|MS-SF'")
    ap.add_argument("--peaks", required=True, help="TSV with chr/start/end")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--rank-col", default="specificity_rank")
    a = ap.parse_args()

    df = pd.read_csv(a.peaks, sep="\t")
    if a.rank_col in df.columns:
        df = df.sort_values(a.rank_col)
    df = df.head(a.top).reset_index(drop=True)

    mapping = atac.load_mapping()
    pat = re.compile(a.regex, re.I)
    subs = [s for s in sorted(mapping) if pat.search(s)]
    print(f"matching subclasses with chromatin data: {len(subs)}")
    for s in subs:
        print("   ", s)

    chrom = str(df.iloc[0]["chr"])
    ws = int(df["start"].min()) - 5_000
    we = int(df["end"].max()) + 5_000
    nbins = max(1, (we - ws) // pipeline.BIN)
    print(f"\nreading {len(subs)} tracks over {chrom}:{ws:,}-{we:,} ...")
    sig = atac.signal(chrom, ws, we, [mapping[s]["bigwig"] for s in subs],
                      bins=nbins, workers=12)

    idx = atac.CcreIndex()
    bed_of = {mapping[s]["bed"][:-4]: s for s in subs}

    short = [s.split(None, 1)[1][:16] for s in subs]
    print(f"\n{'#':>2} {'position':26s} " + " ".join(f"{x[:7]:>7s}" for x in short)
          + f" {'called':>7}")
    print("-" * (31 + 8 * len(subs) + 8))
    for i, row in df.iterrows():
        s0, e0 = int(row["start"]), int(row["end"])
        i0 = max(0, (s0 - ws) // pipeline.BIN)
        i1 = max(i0 + 1, min(nbins, (e0 - ws) // pipeline.BIN + 1))
        vals = []
        for s in subs:
            v = sig.get(mapping[s]["bigwig"])
            vals.append(float(v[i0:i1].mean()) if v is not None else float("nan"))
        callers = {idx.group_names[int(idx.group[j])]
                   for j in idx.query(chrom, s0, e0)}
        n_called = sum(1 for b in bed_of if b in callers)
        pos = f"{chrom}:{s0:,}-{e0:,}"
        print(f"{i+1:2d} {pos:26s} " + " ".join(f"{v:7.2f}" for v in vals)
              + f" {n_called:4d}/{len(subs)}")

    print("\nsignal = mean bigWig over the element; 'called' = how many of these "
          "subclasses have a cCRE call there")
    print("accessibility is permissive, not proof of activity")


if __name__ == "__main__":
    main()
