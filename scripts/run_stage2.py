"""Phase 1 driver: stages 1 and 2 for one gene.

Resolve the locus, nominate acetylation-supported elements across the 16
matched adult tissues, score X-concordance, assign tiers.
"""
import sys
import time

import numpy as np

sys.path.insert(0, "src")
from ccre_find import acetyl, locus                  # noqa: E402

GENE = sys.argv[1] if len(sys.argv) > 1 else "Pvalb"
FLANK = int(sys.argv[2]) if len(sys.argv) > 2 else 100_000
T0 = time.time()

loc = locus.resolve(GENE)
chrom, ws, we = loc.window(FLANK)
print(f"{loc}")
print(f"window {chrom}:{ws:,}-{we:,}  ({we-ws:,} bp)\n")

panel = acetyl.Panel()
tpm = panel.gene_tpm(GENE)
if tpm is None:
    print(f"!! {GENE} not in the tissue TPM table; concordance unavailable")
else:
    order = np.argsort(tpm)[::-1]
    print(f"{GENE} expression across the panel (TPM):")
    for j in order[:6]:
        print(f"   {panel.tissues[j]:24s} {panel.category[j]:9s} {tpm[j]:9.1f}")
    brain = tpm[panel.brain].mean()
    periph = tpm[~panel.brain].mean()
    print(f"   brain mean {brain:.1f}   periphery mean {periph:.1f}   "
          f"ratio {brain/max(periph,1e-9):.2f}")

q = panel.anchor_quality(GENE)
if not q["ok"]:
    print(f"\n!! ANCHOR WARNING: {q['reason']}")

els = acetyl.nominate(panel, GENE, chrom, ws, we,
                      promoter_zones=locus.promoter_zone(loc))
need = acetyl.concordance_power(len(panel.tissues))
print(f"\n{len(els)} candidate elements   "
      f"(|rho| >= {need:.2f} for p<0.05 at n={len(panel.tissues)}; "
      f"rho needs breadth >= {acetyl.MIN_BREADTH_FOR_RHO})\n")

# rank on brain specificity, then support, then concordance. Concordance is
# evidence that an element belongs to gene X, not that it is brain-selective.
els.sort(key=lambda e: (-e.brain_specificity, -e.breadth,
                        -(e.concordance if e.concordance == e.concordance else -9)))
print(f"{'#':>3} {'position':28s} {'bp':>5} {'tis':>4} {'rho':>6} "
      f"{'brain':>7} {'periph':>7} {'bspec':>6} {'tier':>4}  notes")
print("-" * 112)
for i, e in enumerate(els[:15], 1):
    rho = f"{e.concordance:6.2f}" if e.concordance == e.concordance else "    na"
    star = "*" if (e.concordance == e.concordance and abs(e.concordance) >= need) else " "
    print(f"{i:3d} {e.chrom}:{e.start:,}-{e.end:,}".ljust(33)
          + f"{e.length:5d} {e.breadth:4d} {rho}{star}"
          + f"{e.brain_mean:7.2f} {e.periph_mean:7.2f} {e.brain_specificity:6.2f} "
          + f"{e.tier:4d}  " + ", ".join(e.notes))

t = {1: 0, 2: 0, 3: 0}
for e in els:
    t[e.tier] += 1
sig = sum(1 for e in els if e.concordance == e.concordance and abs(e.concordance) >= need)
print(f"\ntiers: 1={t[1]}  2={t[2]}  3={t[3]}    "
      f"elements with significant concordance: {sig}")
print(f"elapsed {time.time()-T0:.1f}s")
