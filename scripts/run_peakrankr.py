"""Score our candidates with the Allen Institute's OWN ranking code.

Uses `rank_by_specificity` from AllenInstitute/PeakRankR (python-package
branch), vendored unmodified in vendor/pypeakranker/. Only rank.py and
_utils.py are vendored because the package's other modules require pyBigWig,
which has no Windows build; rank.py needs only numpy and pandas.

Their formula differs from ours in three ways worth noting:
  * background mean INCLUDES the target columns (ours excludes them)
  * raw ratio, not log2
  * min-max normalised to [0,1] across the candidate set
So the two are related but not the same statistic.

    python scripts/run_peakrankr.py Glp1r --max-candidates 10
"""
import argparse
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "src")
sys.path.insert(0, "vendor")
from ccre_find import atac, pipeline                    # noqa: E402
from pypeakranker.rank import rank_by_specificity       # noqa: E402

FEATURES = "data/benchmark/peakrankr_features.tsv"
RANKED = "data/benchmark/peakrankr_ranked.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene")
    ap.add_argument("--celltypes", type=int, default=3)
    ap.add_argument("--max-candidates", type=int, default=10)
    ap.add_argument("--flank", type=int, default=pipeline.FLANK)
    ap.add_argument("--background", type=int, default=40)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    # our pipeline, asking for the full candidate set so ranking is comparable
    r = pipeline.run(a.gene, k=a.celltypes, n_out=10_000, flank=a.flank,
                     n_bg=a.background, seed=a.seed)
    cands = r.candidates
    targets = r.celltypes.targets
    print(f"our pipeline: {len(cands)} candidates, targets={targets}\n")

    # rebuild the per-subclass signal matrix their table needs
    mapping = atac.load_mapping()
    import random
    others = sorted(s for s in mapping if s not in targets)
    bg = random.Random(a.seed).sample(others, min(a.background, len(others)))
    panel = list(targets) + bg
    chrom, ws, we = r.window
    nbins = max(1, (we - ws) // pipeline.BIN)
    sig = atac.signal(chrom, ws, we, [mapping[s]["bigwig"] for s in panel],
                      bins=nbins, workers=16)

    def col(s):
        return s.split()[0] + "_" + s.split()[-1] + "_mean"

    rows = []
    for c in cands:
        i0 = max(0, (c["start"] - ws) // pipeline.BIN)
        i1 = max(i0 + 1, min(nbins, (c["end"] - ws) // pipeline.BIN + 1))
        rec = {"chr": c["chrom"], "start": c["start"], "end": c["end"],
               "our_lfc": c["lfc"], "n_subclasses": c["n_subclasses"],
               "ac_tissues": c["ac_tissues"]}
        for s in panel:
            v = sig.get(mapping[s]["bigwig"])
            rec[col(s)] = float(v[i0:i1].mean()) if v is not None else np.nan
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(FEATURES, sep="\t", index=False)
    print(f"wrote {FEATURES}  ({len(df)} peaks x {len(panel)} subclass columns)\n")

    # ---- THEIR code, unmodified -----------------------------------------
    tgt_cols = [col(s) for s in targets]
    bg_cols = [col(s) for s in panel]          # their convention: ALL groups
    out = rank_by_specificity(FEATURES, target_cols=tgt_cols,
                              background_cols=bg_cols, out_tsv=RANKED)

    print(f"\n{'PeakRankR':>9} {'ours':>5} {'position':28s} "
          f"{'spec':>6} {'ourLFC':>7} {'/275':>5} {'acT':>4}")
    print("-" * 74)
    our_order = {(c["chrom"], c["start"]): i
                 for i, c in enumerate(sorted(cands, key=lambda c: -c["lfc"]), 1)}
    for i, row in out.head(a.max_candidates).iterrows():
        key = (row["chr"], int(row["start"]))
        pos = f"{row['chr']}:{int(row['start']):,}-{int(row['end']):,}"
        print(f"{int(row['specificity_rank']):9d} {our_order.get(key,'-'):>5} "
              f"{pos:28s} {row['specificity_score']:6.3f} "
              f"{row['our_lfc']:7.2f} {int(row['n_subclasses']):5d} "
              f"{int(row['ac_tissues']):4d}")

    # agreement between the two orderings
    theirs = {(row["chr"], int(row["start"])): int(row["specificity_rank"])
              for _, row in out.iterrows()}
    pairs = [(our_order[k], theirs[k]) for k in our_order if k in theirs]
    if len(pairs) > 2:
        from scipy import stats
        a_, b_ = zip(*pairs)
        rho = stats.spearmanr(a_, b_).statistic
        top10_overlap = len(set(k for k in our_order if our_order[k] <= 10)
                            & set(k for k in theirs if theirs[k] <= 10))
        print(f"\nrank agreement (Spearman) : {rho:.3f}  over {len(pairs)} peaks")
        print(f"top-10 overlap            : {top10_overlap}/10")


if __name__ == "__main__":
    main()
