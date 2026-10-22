"""Does RNA-ATAC concordance across CELL TYPES beat pure accessibility?

Three rankings compared on the same candidates, against the 11 validated
Allen enhancers that the pipeline recovers:

  A. log2FC      target-vs-background accessibility (current v2)
  B. concordance Spearman(accessibility across N subclasses,
                          gene expression across the same N subclasses)
  C. combined    mean of the two, each rank-normalised

B is the statistic the bulk-tissue version of concordance could never be:
up to 275 points instead of 16, continuous signal instead of tied peak
calls, and it asks about cell types rather than tissues. PeakRankR's
three components (specificity, sensitivity, magnitude) use no transcriptome
at all, so this is the one place our pipeline could add something.
"""
import random
import sys

import h5py
import numpy as np
from scipy import stats

sys.path.insert(0, "src")
from ccre_find import atac, locus                      # noqa: E402

exec(open("scripts/run_pipeline.py").read().split("def main")[0])  # noqa: S102
from openpyxl import load_workbook                     # noqa: E402

XLSX = "data/benchmark/striatum_supp/media-1.xlsx"
EXPR = "data/expression/wmb10xv3_subclass_all.h5"
GENE_FIX = {"Drd1a": "Drd1", "TacR3": "Tacr3", "TacR1": "Tacr1", "Pnp2": "Pnp"}
FLANK = 500_000
N_SUB = 120          # subclasses read per locus (of 275)
BIN = 500


def load_truth():
    ws = load_workbook(XLSX, read_only=True, data_only=True)["Table S1"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(h) if h else "" for h in rows[0]]
    out = []
    for r in rows[1:]:
        if not r or not r[1] or str(dict(zip(hdr, r))["Genome assembly"]) != "mm10":
            continue
        d = dict(zip(hdr, r))
        c = str(d["Genome coordinates (cloned)"])
        if ":" not in c:
            continue
        ch, rng = c.split(":")
        s, e = rng.split("-")
        g = GENE_FIX.get(str(d["Proximal gene"]).strip(),
                         str(d["Proximal gene"]).strip())
        if g in ("n/a", "None", ""):
            continue
        out.append({"id": str(d["enhancer ID"]).strip(), "gene": g,
                    "chrom": ch, "start": int(s), "end": int(e)})
    return out


def main():
    rng = random.Random(0)
    truth = load_truth()
    idx = atac.CcreIndex()
    mapping = atac.load_mapping()

    with h5py.File(EXPR, "r") as f:
        groups = [s.decode() for s in f["groups"][:]]
        syms = np.array([s.decode() for s in f["gene_symbol"][:]])
        ncell = f["n_cells"][:]
        expr_all = f["mean"][:]
    gi_of = {}
    for i, s in enumerate(syms):
        gi_of.setdefault(s, i)
    row_of = {g: i for i, g in enumerate(groups)}

    print(f"{'enhancer':10s} {'gene':8s} {'n':>4} {'A lfc':>6} {'B conc':>7} "
          f"{'C both':>7} {'rho':>6}")
    print("-" * 56)
    ra, rb, rc = [], [], []
    for t in truth:
        try:
            loc = locus.resolve(t["gene"])
        except Exception:                               # noqa: BLE001
            continue
        chrom, ws_, we_ = loc.window(FLANK)
        if not (t["chrom"] == chrom and t["start"] < we_ and t["end"] > ws_):
            continue
        gi = gi_of.get(t["gene"])
        if gi is None:
            continue

        rows_ct, _, _ = step1_celltypes(t["gene"], top_n=30)
        targets = [r["subclass"] for r in rows_ct[:5] if r["subclass"] in mapping]
        cands = [c for c in step2_ccres(idx, chrom, ws_, we_, targets, mapping)
                 if c["in_target"]]
        if not cands:
            continue

        # read a broad panel of subclasses once for this window
        pool = [s for s in mapping if ncell[row_of[s]] >= 100] if row_of else list(mapping)
        pool = [s for s in pool if s in row_of]
        chosen = targets + rng.sample([s for s in pool if s not in targets],
                                      min(N_SUB - len(targets),
                                          max(0, len(pool) - len(targets))))
        bws = [mapping[s]["bigwig"] for s in chosen]
        nbins = max(1, (we_ - ws_) // BIN)
        sig = atac.signal(chrom, ws_, we_, bws, bins=nbins, workers=16)

        ok = [(s, sig[mapping[s]["bigwig"]]) for s in chosen
              if sig.get(mapping[s]["bigwig"]) is not None]
        if len(ok) < 30:
            continue
        names = [s for s, _ in ok]
        mat = np.vstack([v for _, v in ok])                 # subclasses x bins
        gene_expr = np.array([expr_all[row_of[s], gi] for s in names], np.float64)
        tgt_mask = np.array([s in targets for s in names])

        for c in cands:
            i0 = max(0, (c["start"] - ws_) // BIN)
            i1 = max(i0 + 1, min(nbins, (c["end"] - ws_) // BIN + 1))
            prof = mat[:, i0:i1].mean(axis=1)
            tg = float(prof[tgt_mask].mean()) if tgt_mask.any() else 0.0
            bg = float(prof[~tgt_mask].mean()) if (~tgt_mask).any() else 0.0
            c["lfc"] = float(np.log2((tg + 0.05) / (bg + 0.05)))
            if np.ptp(prof) > 0 and np.ptp(gene_expr) > 0:
                c["conc"] = float(stats.spearmanr(prof, gene_expr).statistic)
            else:
                c["conc"] = 0.0

        def rank_of(key, reverse=True):
            order = sorted(cands, key=lambda c: -c[key] if reverse else c[key])
            for i, c in enumerate(order, 1):
                if c["start"] < t["end"] and c["end"] > t["start"]:
                    return i, c
            return None, None

        a_r, hit = rank_of("lfc")
        b_r, _ = rank_of("conc")
        # combined: average of the two normalised ranks
        n = len(cands)
        lfc_rank = {id(c): i for i, c in enumerate(sorted(cands, key=lambda c: -c["lfc"]), 1)}
        cnc_rank = {id(c): i for i, c in enumerate(sorted(cands, key=lambda c: -c["conc"]), 1)}
        for c in cands:
            c["both"] = -(lfc_rank[id(c)] + cnc_rank[id(c)]) / 2.0
        c_r, _ = rank_of("both")

        for lst, v in ((ra, a_r), (rb, b_r), (rc, c_r)):
            if v:
                lst.append(v)
        conc_str = f"{hit['conc']:.2f}" if hit else "-"
        print(f"{t['id']:10s} {t['gene']:8s} {n:4d} "
              f"{(str(a_r) if a_r else '-'):>6s} {(str(b_r) if b_r else '-'):>7s} "
              f"{(str(c_r) if c_r else '-'):>7s} {conc_str:>6s}", flush=True)

    def summ(lbl, r):
        if not r:
            print(f"{lbl}: none")
            return
        print(f"{lbl}: n={len(r)} median={int(np.median(r))} "
              f"top5={sum(1 for x in r if x<=5)} top10={sum(1 for x in r if x<=10)}")
    print()
    summ("A log2FC only  ", ra)
    summ("B concordance  ", rb)
    summ("C both combined", rc)


if __name__ == "__main__":
    main()
