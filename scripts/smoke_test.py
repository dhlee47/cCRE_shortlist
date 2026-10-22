"""Phase 0 gate: exercise the whole data layer on one gene and time it.

Gate from SPEC section 10: a gene query returns a cell type ranking in
under 30 s.
"""
import sys
import time

import h5py
import numpy as np

sys.path.insert(0, "src")
from ccre_find import atac, locus, sequence          # noqa: E402

GENE = sys.argv[1] if len(sys.argv) > 1 else "Pvalb"
EXPR = "data/expression/wmb10xv3_subclass_all.h5"
MIN_CELLS = 100
T0 = time.time()


def step(label):
    print(f"[{time.time()-T0:6.2f}s] {label}", flush=True)


# -- 1. locus ---------------------------------------------------------------
loc = locus.resolve(GENE)
step(f"resolved  {loc}")
chrom, ws, we = loc.window(100_000)
step(f"window    {chrom}:{ws:,}-{we:,}  ({we-ws:,} bp)")

# -- 2. expression ranking --------------------------------------------------
with h5py.File(EXPR, "r") as f:
    groups = [s.decode() for s in f["groups"][:]]
    syms = np.array([s.decode() for s in f["gene_symbol"][:]])
    ncell = f["n_cells"][:]
    gi = int(np.where(syms == GENE)[0][0])
    expr = f["mean"][:, gi]
    frac = f["fraction"][:, gi]

usable = ncell >= MIN_CELLS
col = np.where(usable, expr, -np.inf)
order = np.argsort(col)[::-1]


def tau(v):
    v = np.clip(v[usable], 0, None)
    return float(((1 - v / v.max()).sum()) / (len(v) - 1)) if v.max() > 0 else 0.0


step(f"expression ranked over {usable.sum()} subclasses, tau={tau(expr):.3f}")
print("           top 5 by expression:")
for r, j in enumerate(order[:5]):
    print(f"             #{r+1} {groups[j]:38s} {col[j]:6.2f}  "
          f"frac={frac[j]:.2f}  n={ncell[j]}")

# -- 3. cCRE index ----------------------------------------------------------
idx = atac.CcreIndex()
step(f"index loaded ({len(idx):,} intervals)")
hits = idx.query(chrom, ws, we)
per_sub = idx.subclasses_at(chrom, ws, we)
step(f"locus query: {len(hits):,} cCRE calls across {len(per_sub)} subclasses")

uniq = {(int(idx.start[i]), int(idx.end[i])) for i in hits}
step(f"distinct elements in window: {len(uniq):,}")

# -- 4. mapping + remote signal --------------------------------------------
mapping = atac.load_mapping()
top = [groups[j] for j in order[:8]]
bws = [mapping[g]["bigwig"] for g in top if g in mapping]
missing = [g for g in top if g not in mapping]
step(f"top-8 subclasses -> {len(bws)} bigWigs" +
     (f"; NO ATAC for {missing}" if missing else ""))

sig = atac.signal(chrom, ws, we, bws, bins=8, workers=8)
okc = sum(1 for v in sig.values() if v is not None)
step(f"remote signal: {okc}/{len(bws)} tracks, {we-ws:,} bp in 8 bins")
for name, v in list(sig.items())[:4]:
    print(f"             {name:34s} "
          f"{'  '.join(f'{x:5.2f}' for x in v) if v is not None else 'FAILED'}")

# -- 5. sequence ------------------------------------------------------------
seq = sequence.fetch(chrom, loc.start, loc.start + 400)
step(f"sequence: {len(seq)} bp, GC={sequence.gc_content(seq):.3f}")

el = time.time() - T0
print(f"\nTOTAL {el:.1f}s   gate: {'PASS' if el < 30 else 'FAIL'} (<30s)")
sys.exit(0 if el < 30 else 1)
