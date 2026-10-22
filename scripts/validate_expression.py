"""Gate for phase 0b: does the derived table reproduce known marker biology?

Two tiers, because the naive "is the subclass named after gene X the top
expressor of X brainwide" test is wrong on its own terms:

  * Allen names a subclass after a marker that distinguishes it WITHIN its
    class or region, not brainwide. Cerebellar molecular layer interneurons
    out-express the cortical "Pvalb Gaba" subclass on Pvalb, correctly.
  * A subclass with 22 cells has a noisy mean and can top any gene by chance.

So: non-neuronal markers, which really are near-exclusive to one cell type,
must rank #1. Neuronal markers need only place their named subclass in the
top 5. Both tiers apply a minimum cell count.
"""
import sys

import h5py
import numpy as np

PATH = sys.argv[1] if len(sys.argv) > 1 else "data/expression/wmb10xv3_subclass_all.h5"
MIN_CELLS = 100
TOP_N = 5

# near-exclusive to one cell type: must rank #1
STRICT = {
    "Mbp": "Oligo", "Plp1": "Oligo", "Aqp4": "Astro", "Cx3cr1": "Microglia",
    "P2ry12": "Microglia", "Pdgfra": "OPC", "Cldn5": "Endo", "Foxj1": "Ependymal",
    "Slc17a7": "Glut", "Slc32a1": "Gaba",
}
# expressed by several populations: named subclass need only reach the top N
LOOSE = {
    "Th": "Dopa", "Pvalb": "Pvalb", "Sst": "Sst", "Vip": "Vip",
    "Lamp5": "Lamp5", "Gad1": "Gaba", "Gad2": "Gaba",
}

with h5py.File(PATH, "r") as f:
    mean = f["mean"][:]
    groups = [s.decode() for s in f["groups"][:]]
    syms = np.array([s.decode() for s in f["gene_symbol"][:]])
    ncell = f["n_cells"][:]
    level, regions = f.attrs["level"], f.attrs["regions"]

usable = ncell >= MIN_CELLS
print(f"{PATH}\n  level={level}  regions={regions}")
print(f"  subclasses with cells      : {(ncell > 0).sum()}/{len(groups)}")
print(f"  usable at >= {MIN_CELLS} cells      : {usable.sum()}")
print(f"  excluded as too few cells  : {((ncell > 0) & ~usable).sum()}")
print(f"  total cells: {ncell.sum():,}   genes: {len(syms):,}\n")

sym2i = {}
for i, s in enumerate(syms):
    sym2i.setdefault(s, i)


def evaluate(gene, want, need_rank):
    i = sym2i.get(gene)
    if i is None:
        return None
    col = np.where(usable, mean[:, i], -np.inf)
    order = np.argsort(col)[::-1]
    hits = [(r + 1, groups[j]) for r, j in enumerate(order)
            if want.lower() in groups[j].lower() and usable[j]]
    best = hits[0][0] if hits else None
    return {
        "top": groups[order[0]], "topval": col[order[0]],
        "rank": best, "named": hits[0][1] if hits else "-",
        "ok": best is not None and best <= need_rank,
    }


ok = tested = 0
for title, table, need in (("STRICT  (must rank #1)", STRICT, 1),
                           (f"LOOSE   (named subclass in top {TOP_N})", LOOSE, TOP_N)):
    print(title)
    print(f"  {'marker':9s} {'top subclass':40s} {'mean':>6s} {'rank':>5s}  verdict")
    print("  " + "-" * 78)
    for gene, want in table.items():
        r = evaluate(gene, want, need)
        if r is None:
            print(f"  {gene:9s} <not in matrix>")
            continue
        tested += 1
        ok += r["ok"]
        rk = str(r["rank"]) if r["rank"] else "none"
        print(f"  {gene:9s} {r['top'][:40]:40s} {r['topval']:6.2f} {rk:>5s}  "
              f"{'PASS' if r['ok'] else 'FAIL'}")
    print()

print(f"markers tested: {tested}    passing: {ok}/{tested}")
sys.exit(0 if tested and ok / tested >= 0.9 else 1)
