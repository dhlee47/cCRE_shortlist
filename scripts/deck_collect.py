"""Collect every number the Glp1r slide deck needs into one .npz.

Reads signal only AT the elements of interest, not across the whole 1 Mb
window. One bigWig handle per subclass, reused for every element: 275 opens
and ~32 tiny queries each, instead of 275 full-megabase decodes.
"""
import csv
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

sys.path.insert(0, "src")
from ccre_find import atac, pipeline                    # noqa: E402

GENE = "Glp1r"
OUT = "data/deck/glp1r_data.npz"
TAX = "data/taxonomy/cluster_to_cluster_annotation_membership.csv"
EXPR = "data/expression/wmb10xv3_subclass_all.h5"
MARKERS = ["Glp1r", "Slc17a7", "Slc32a1", "Gad1", "Gad2", "Pvalb", "Sst",
           "Vip", "Lamp5", "Prdm12", "Zeb2", "Sall3", "Otx2", "Nkx2-1",
           "Mbp", "Aqp4", "Cx3cr1", "Cldn5", "Pdgfra"]
CAND1 = (30866587, 30867086)
CAND2 = (30866078, 30866577)
BASE = atac.BIGWIG_BASE


def subclass_to_class():
    by = defaultdict(dict)
    with open(TAX, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by[r["cluster_alias"]][r["cluster_annotation_term_set_name"]] = \
                r["cluster_annotation_term_name"]
    out = {}
    for lv in by.values():
        if lv.get("subclass") and lv.get("class"):
            out.setdefault(lv["subclass"], lv["class"])
    return out


def main():
    os.makedirs("data/deck", exist_ok=True)

    print("running pipeline ...", flush=True)
    r = pipeline.run(GENE, k=3, n_out=10_000, flank=pipeline.FLANK,
                     n_bg=40, seed=0)
    cands = sorted(r.candidates, key=lambda c: -c["lfc"])
    chrom, ws, we = r.window
    print(f"  {len(cands)} candidates, window {chrom}:{ws:,}-{we:,}", flush=True)

    # the elements we actually need signal for
    order = list(range(len(cands)))
    pick = order[:15] + order[-15:]
    regions = [(cands[k]["start"], cands[k]["end"]) for k in pick]
    for c in (CAND1, CAND2):
        if c not in regions:
            regions.append(c)
            pick.append(next((i for i, x in enumerate(cands)
                              if (x["start"], x["end"]) == c), None))
    print(f"  querying {len(regions)} elements per track", flush=True)

    mapping = atac.load_mapping()
    subs = sorted(mapping)
    t0 = time.time()
    done = [0]

    def one(s):
        import pybigtools
        try:
            b = pybigtools.open(BASE + mapping[s]["bigwig"])
            vals = []
            for (a, z) in regions:
                v = b.values(chrom, a, z, bins=1, summary="mean", fillna=0.0)
                vals.append(float(np.asarray(v)[0]))
            return s, np.array(vals, np.float32)
        except Exception:
            return s, None
        finally:
            done[0] += 1
            if done[0] % 40 == 0:
                print(f"    {done[0]}/{len(subs)} tracks "
                      f"({time.time()-t0:.0f}s)", flush=True)

    with ThreadPoolExecutor(max_workers=20) as ex:
        res = dict(ex.map(one, subs))

    keep = [s for s in subs if res.get(s) is not None]
    mat = np.vstack([res[s] for s in keep])              # subclasses x regions
    print(f"  signal matrix {mat.shape}, {len(subs)-len(keep)} failed, "
          f"{time.time()-t0:.0f}s", flush=True)

    with h5py.File(EXPR, "r") as f:
        groups = [s.decode() for s in f["groups"][:]]
        syms = np.array([s.decode() for s in f["gene_symbol"][:]])
        ncell = f["n_cells"][:]
        gi = {}
        for i, s in enumerate(syms):
            gi.setdefault(s, i)
        present = [g for g in MARKERS if g in gi]
        expr_all = np.vstack([f["mean"][:, gi[g]] for g in present])
    row_of = {g: i for i, g in enumerate(groups)}
    cols = [row_of[s] for s in keep]

    s2c = subclass_to_class()
    np.savez_compressed(
        OUT,
        subclasses=np.array(keep),
        classes=np.array([s2c.get(s, "?") for s in keep]),
        ncell=np.array([ncell[row_of[s]] for s in keep]),
        markers=np.array(present),
        expr=expr_all[:, cols].astype(np.float32),
        sig=mat,                                   # subclasses x regions
        reg_start=np.array([a for a, _ in regions]),
        reg_end=np.array([z for _, z in regions]),
        reg_lfc=np.array([cands[k]["lfc"] for k in pick], np.float32),
        reg_nsub=np.array([cands[k]["n_subclasses"] for k in pick]),
        reg_actis=np.array([cands[k]["ac_tissues"] for k in pick]),
        window=np.array([ws, we]),
        chrom=np.array(chrom),
        targets=np.array(r.celltypes.targets),
        cand_start=np.array([c["start"] for c in cands]),
        cand_end=np.array([c["end"] for c in cands]),
        cand_lfc=np.array([c["lfc"] for c in cands], np.float32),
        cand_nsub=np.array([c["n_subclasses"] for c in cands]),
        cand_actis=np.array([c["ac_tissues"] for c in cands]),
    )
    print(f"wrote {OUT}")

    meta = {"gene": GENE, "chrom": chrom, "window": [int(ws), int(we)],
            "n_candidates": len(cands), "targets": list(r.celltypes.targets),
            "tau": float(r.celltypes.tau),
            "celltype_rows": r.celltypes.rows[:12], "notes": r.notes}
    with open("data/deck/glp1r_meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1, default=str)
    print("wrote data/deck/glp1r_meta.json")


if __name__ == "__main__":
    main()
