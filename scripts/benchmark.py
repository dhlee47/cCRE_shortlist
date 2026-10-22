"""Benchmark the pipeline against validated Allen enhancer AAVs.

Ground truth: Table S1 of the striatal enhancer-AAV paper (PMC11463465),
18 mouse enhancers with mm10 coordinates, each with an in vivo validated
target cell type and a proximal gene.

The test is a retrieval test. Give the pipeline the proximal gene. Does it
nominate the element that actually worked, and at what rank?
"""
import argparse
import csv
import sys

import numpy as np
from openpyxl import load_workbook

sys.path.insert(0, "src")
from ccre_find import acetyl, atac, locus, pipeline      # noqa: E402

XLSX = "data/benchmark/striatum_supp/media-1.xlsx"
OUT = "data/benchmark/allen_mouse_enhancers.tsv"

# their cell-type label -> substring expected in the Allen subclass name
CELLTYPE_HINT = {
    "D1 MSN": "D1", "D2 MSN": "D2", "pan-MSN": "STR",
    "Cholinergic": "Chol", "Pvalb-Pthlh": "Pvalb", "Sst-Chodl": "Sst",
}
# their proximal-gene spellings that do not match current MGI symbols
GENE_FIX = {"Drd1a": "Drd1", "TacR3": "Tacr3", "TacR1": "Tacr1", "Pnp2": "Pnp"}


def load_truth():
    ws = load_workbook(XLSX, read_only=True, data_only=True)["Table S1"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(h) if h else "" for h in rows[0]]
    out = []
    for r in rows[1:]:
        if not r or not r[1]:
            continue
        d = dict(zip(hdr, r))
        if str(d["Genome assembly"]) != "mm10":
            continue
        coord = str(d["Genome coordinates (cloned)"])
        if ":" not in coord:
            continue
        chrom, rng = coord.split(":")
        s, e = rng.split("-")
        gene = str(d["Proximal gene"]).strip()
        gene = GENE_FIX.get(gene, gene)
        if gene in ("n/a", "None", ""):
            gene = None
        out.append({"id": str(d["enhancer ID"]).strip(),
                    "cell_type": str(d["Cell type"]).strip(),
                    "gene": gene, "chrom": chrom,
                    "start": int(s), "end": int(e)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flank", type=int, default=pipeline.FLANK)
    ap.add_argument("--celltypes", type=int, default=5)
    ap.add_argument("--background", type=int, default=40)
    ap.add_argument("--topk", type=int, default=10)
    a = ap.parse_args()

    truth = load_truth()
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enhancer", "cell_type", "gene", "chrom", "start", "end"])
        for t in truth:
            w.writerow([t["id"], t["cell_type"], t["gene"], t["chrom"],
                        t["start"], t["end"]])
    print(f"ground truth: {len(truth)} mm10 enhancers -> {OUT}\n")

    panel = acetyl.Panel()
    idx = atac.CcreIndex()
    mapping = atac.load_mapping()

    hdr = (f"{'enhancer':10s} {'gene':8s} {'target cell type':16s} "
           f"{'ct?':4s} {'in win':6s} {'nCRE':5s} {'rank':5s} {'log2FC':7s} "
           f"{'ac':3s}")
    print(hdr)
    print("-" * len(hdr))

    res = []
    for t in truth:
        if not t["gene"]:
            continue
        try:
            loc = locus.resolve(t["gene"])
        except Exception:                                 # noqa: BLE001
            print(f"{t['id']:10s} {t['gene']:8s} {'':16s} gene not resolved")
            continue

        ct30 = pipeline.rank_celltypes(t["gene"], k=a.celltypes, top_n=30,
                                       mapping=mapping)
        hint = CELLTYPE_HINT.get(t["cell_type"], t["cell_type"])
        ct_rank = next((i for i, r in enumerate(ct30.rows, 1)
                        if hint.lower() in r["subclass"].lower()), None)

        chrom, ws_, we_ = loc.window(a.flank)
        in_window = (t["chrom"] == chrom and t["start"] < we_ and t["end"] > ws_)

        r = pipeline.run(t["gene"], k=a.celltypes, n_out=None, flank=a.flank,
                         n_bg=a.background, idx=idx, panel=panel,
                         mapping=mapping, loc=loc)
        rank = lfc = ac = None
        for i, c in enumerate(r.candidates, 1):
            if c["start"] < t["end"] and c["end"] > t["start"]:
                rank, lfc, ac = i, c["lfc"], c["ac_tissues"]
                break

        res.append({"id": t["id"], "in_window": in_window, "rank": rank,
                    "ct_rank": ct_rank, "n_cands": len(r.candidates)})
        print(f"{t['id']:10s} {t['gene']:8s} {t['cell_type'][:16]:16s} "
              f"{(str(ct_rank) if ct_rank else '-'):4s} "
              f"{('yes' if in_window else 'NO'):6s} {len(r.candidates):5d} "
              f"{(str(rank) if rank else '-'):5s} "
              f"{(f'{lfc:.2f}' if lfc is not None else '-'):7s} "
              f"{(str(ac) if ac is not None else '-'):3s}", flush=True)

    n = len(res)
    inwin = sum(1 for r in res if r["in_window"])
    found = [r for r in res if r["rank"]]
    topk = sum(1 for r in found if r["rank"] <= a.topk)
    ct_hit = sum(1 for r in res if r["ct_rank"] and r["ct_rank"] <= a.celltypes)
    print(f"\ntested                         : {n}")
    print(f"enhancer inside the gene window: {inwin}/{n}")
    print(f"recovered as a candidate at all: {len(found)}/{n}")
    print(f"recovered in top {a.topk}            : {topk}/{n}")
    if found:
        print(f"median rank when recovered     : "
              f"{int(np.median([r['rank'] for r in found]))}")
    print(f"target cell type in top {a.celltypes}      : {ct_hit}/{n}")


if __name__ == "__main__":
    main()
