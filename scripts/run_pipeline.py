"""cCRE enhancer candidate finder, quantitative v2.

    python scripts/run_pipeline.py Pvalb [--celltypes 3] [--sequence]

Ranks ~500 bp mm10 elements within +/-500 kb of a gene by target-versus-
background chromatin accessibility (log2FC). See BUILD_SPEC_v2.md.
"""
import argparse
import sys
import time

sys.path.insert(0, "src")
from ccre_find import pipeline, sequence  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene")
    ap.add_argument("--celltypes", type=int, default=3)
    ap.add_argument("--max-candidates", type=int, default=10)
    ap.add_argument("--flank", type=int, default=pipeline.FLANK)
    ap.add_argument("--background", type=int, default=40)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--sequence", action="store_true",
                    help="fetch mm10 sequence for each candidate (FASTA)")
    ap.add_argument("--fasta", help="write sequences to this FASTA file")
    a = ap.parse_args()
    t0 = time.time()

    r = pipeline.run(a.gene, k=a.celltypes, n_out=a.max_candidates,
                     flank=a.flank, n_bg=a.background, seed=a.seed)
    ct = r.celltypes

    print(f"STEP 1  cell types for {a.gene}  (tau={ct.tau:.3f}, "
          f"median subclass={ct.median:.2f})")
    print(f"  {'#':>2} {'subclass':40s} {'mean':>6} {'log2enr':>7} "
          f"{'frac':>5} {'cells':>7}")
    for i, x in enumerate(ct.rows, 1):
        mark = "*" if x["subclass"] in ct.targets else (
            "x" if not x["covered"] else " ")
        print(f"  {i:2d}{mark}{x['subclass'][:40]:40s} {x['mean']:6.2f} "
              f"{x['enrich']:7.2f} {x['frac']:5.2f} {x['n']:7d}")
    print("  (* targeted, x no chromatin data)")
    if ct.undersampled:
        print(f"  note: {len(ct.undersampled)} subclasses under "
              f"{pipeline.MIN_CELLS} cells excluded as insufficiently sampled")
    for n in r.notes:
        print(f"  !! {n}")

    chrom, ws, we = r.window
    print(f"\nSTEP 2  {r.locus}")
    print(f"  window {chrom}:{ws:,}-{we:,}   {r.n_window_cres} elements called "
          f"in a target type")
    print(f"STEP 4  quantitative: {r.n_tracks[0]} target + {r.n_tracks[1]} "
          f"background tracks, {'ok' if r.quant_ok else 'FAILED'}")

    print(f"\nCANDIDATES (ranked by target-vs-background log2FC; "
          f"~{pipeline.LFC_FLOOR} is the floor of interest)")
    print(f"  {'#':>2} {'position':28s} {'log2FC':>6} {'tgt':>6} {'bg':>6} "
          f"{'nTg':>3} {'/275':>4} {'acT':>3}  flags / acetylated in")
    print("  " + "-" * 104)
    for i, c in enumerate(r.candidates, 1):
        pos = f"{c['chrom']}:{c['start']:,}-{c['end']:,}"
        print(f"  {i:2d} {pos:28s} {c['lfc']:6.2f} {c['tg_signal']:6.2f} "
              f"{c['bg_signal']:6.2f} {c['in_target']:3d} "
              f"{c['n_subclasses']:4d} {c['ac_tissues']:3d}  "
              + "; ".join(c["flags"] + ([", ".join(c["ac_where"])]
                                        if c["ac_where"] else [])))

    if a.sequence or a.fasta:
        recs = [(f"{a.gene}_{i} {c['chrom']}:{c['start']}-{c['end']} "
                 f"log2FC={c['lfc']:.2f}",
                 sequence.fetch(c["chrom"], c["start"], c["end"]))
                for i, c in enumerate(r.candidates, 1)]
        fa = sequence.to_fasta(recs)
        if a.fasta:
            open(a.fasta, "w", encoding="utf-8").write(fa)
            print(f"\nwrote {a.fasta}")
        else:
            print("\n" + fa)
    print(f"\nelapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
