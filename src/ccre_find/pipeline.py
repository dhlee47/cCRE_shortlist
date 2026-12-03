"""cCRE enhancer candidate finder, quantitative v2 (BUILD_SPEC_v2 section 3).

Primary ranking signal: log2 fold change of bigWig accessibility in the target
cell types versus a seeded background of other subclasses. Binary cCRE calls
are a recall filter only; H3K27ac is reported, never used as a filter.
"""
from __future__ import annotations

import random
from dataclasses import dataclass, field

import h5py
import numpy as np

from . import atac, locus

EXPR = "data/expression/wmb10xv3_subclass_all.h5"

# A subclass needs at least this many nuclei before its mean expression is trusted. Without the
# floor, subclasses of 22 and 28 cells top the brainwide ranking for some genes on noise alone.
# 17 of 334 subclasses fall below it; they are flagged as under-sampled, never silently dropped.
MIN_CELLS = 100

# How many of the 338 transcriptomic subclasses have chromatin data at all. The missing 63 are
# concentrated in hindbrain, which is why coverage is reported per region rather than assumed.
N_CHROM = 275

# Half-width of the search window around the gene body. Taken from the Allen enhancer screens:
# narrowing it to 100 kb loses 6 of the 16 known enhancers, so the wider window is kept even
# though it admits more candidates to rank.
FLANK = 500_000

# The shared coordinate universe of the CATlas cCRE calls: every element is one 500 bp bin.
BIN = 500

# Added to both sides of the accessibility ratio before taking log2, so an element with zero
# background signal gives a large-but-finite fold change instead of infinity.
PSEUDO = 0.05
LFC_FLOOR = 1.5           # validated true positives scored 1.57-4.18
TAU_WARN = 0.7


# --------------------------------------------------------------------------
# step 1: target cell types
# --------------------------------------------------------------------------
@dataclass
class CellTypes:
    gene: str
    rows: list                      # usable subclasses, best first
    tau: float
    median: float
    undersampled: list              # (subclass, n_cells) below the floor
    targets: list                   # covered subclasses to score against
    uncoverable: list               # top-ranked subclasses with no chromatin
    warnings: list = field(default_factory=list)


def rank_celltypes(gene: str, k: int = 3, top_n: int = 10, mapping=None,
                   expr: str = EXPR) -> CellTypes:
    mapping = atac.load_mapping() if mapping is None else mapping
    with h5py.File(expr, "r") as f:
        groups = [s.decode() for s in f["groups"][:]]
        syms = np.array([s.decode() for s in f["gene_symbol"][:]])
        ncell = f["n_cells"][:]
        hit = np.where(syms == gene)[0]
        if not len(hit):
            raise LookupError(f"{gene} not in the expression table")
        mean = f["mean"][:, int(hit[0])].astype(np.float64)
        frac = f["fraction"][:, int(hit[0])].astype(np.float64)

    usable = ncell >= MIN_CELLS
    vals = mean[usable]
    med = float(np.median(vals))
    mx = float(vals.max())
    tau = (float((1 - np.clip(vals, 0, None) / mx).sum() / (len(vals) - 1))
           if mx > 0 else 0.0)
    enrich = np.log2((mean + 0.1) / (med + 0.1))

    order = np.argsort(np.where(usable, mean, -np.inf))[::-1]
    rows = [{"subclass": groups[j], "mean": float(mean[j]),
             "frac": float(frac[j]), "enrich": float(enrich[j]),
             "n": int(ncell[j]), "covered": groups[j] in mapping}
            for j in order[:int(usable.sum())]]
    under = [(groups[j], int(ncell[j])) for j in range(len(groups))
             if 0 < ncell[j] < MIN_CELLS]

    targets, uncoverable = [], []
    for r in rows:
        if len(targets) == k:
            break
        # a top-ranked subclass with no chromatin is named, never scored zero
        (targets if r["covered"] else uncoverable).append(r["subclass"])

    warns = []
    if tau < TAU_WARN:
        warns.append(f"low specificity (tau={tau:.2f}): {gene} is broadly "
                     f"expressed and no element will be selective")
    ct = CellTypes(gene, rows[:max(top_n, k)], tau, med, under, targets,
                   uncoverable, warns)
    return ct


# --------------------------------------------------------------------------
# steps 3-4: candidates and quantitative accessibility
# --------------------------------------------------------------------------
def candidates(idx, chrom, ws, we, targets, mapping):
    """Elements in the window grouped by exact (start, end); keep those called
    in at least one target type (recall filter only)."""
    tbeds = {mapping[s]["bed"][:-4] for s in targets}
    per = {}
    for i in idx.query(chrom, ws, we):
        per.setdefault((int(idx.start[i]), int(idx.end[i])), set()).add(
            idx.group_names[int(idx.group[i])])
    out = []
    for (s, e), callers in per.items():
        shared = callers & tbeds
        if shared:
            out.append({"chrom": chrom, "start": s, "end": e,
                        "n_subclasses": len(callers),
                        "in_target": len(shared),
                        "target_callers": sorted(shared)})
    return out


def quantify(cands, chrom, ws, we, targets, mapping, n_bg=40, seed=0,
             workers=16):
    """log2FC of target vs background mean accessibility, one windowed read
    per subclass. Returns (cands, ok, n_bg_used)."""
    others = sorted(s for s in mapping if s not in targets)
    bg = random.Random(seed).sample(others, min(n_bg, len(others)))
    tg_bw = [mapping[s]["bigwig"] for s in targets]
    bg_bw = [mapping[s]["bigwig"] for s in bg]
    nbins = max(1, (we - ws) // BIN)
    sig = atac.signal(chrom, ws, we, tg_bw + bg_bw, bins=nbins, workers=workers)

    def profile(names):
        arrs = [sig[n] for n in names if sig.get(n) is not None]
        return (np.mean(arrs, axis=0), len(arrs)) if arrs else (None, 0)

    tg, n_tg = profile(tg_bw)
    bgp, n_bgok = profile(bg_bw)
    ok = tg is not None and bgp is not None
    span = we - ws
    for c in cands:
        if not ok:
            c["tg_signal"] = c["bg_signal"] = c["lfc"] = float("nan")
            continue
        i0 = min(nbins - 1, max(0, (c["start"] - ws) * nbins // span))
        i1 = max(i0 + 1, min(nbins, -(-(c["end"] - ws) * nbins // span)))
        c["tg_signal"] = float(tg[i0:i1].mean())
        c["bg_signal"] = float(bgp[i0:i1].mean())
        c["lfc"] = float(np.log2((c["tg_signal"] + PSEUDO)
                                 / (c["bg_signal"] + PSEUDO)))
    return cands, ok, (n_tg, n_bgok)


# --------------------------------------------------------------------------
# step 5: acetylation (reporting only)
# --------------------------------------------------------------------------
def acetylation(panel, cands):
    for c in cands:
        sig = np.zeros(len(panel.tissues))
        for j, t in enumerate(panel.tissues):
            pk = panel.peaks[t]
            ii = np.flatnonzero(pk["chrom"] == c["chrom"])
            if not len(ii):
                continue
            keep = (pk["end"][ii] > c["start"]) & (pk["start"][ii] < c["end"])
            if keep.any():
                sig[j] = float(pk["signal"][ii[keep]].max())
        c["ac_tissues"] = int((sig > 0).sum())
        c["ac_max"] = float(sig.max())
        c["ac_where"] = [panel.tissues[j] for j in np.argsort(sig)[::-1][:3]
                         if sig[j] > 0]
    return cands


def flag(c):
    f = []
    if c["n_subclasses"] >= 0.9 * N_CHROM:
        f.append("UBIQUITOUS")
    if c.get("ac_tissues", 1) == 0:
        f.append("no acetylation support")
    if c.get("lfc") == c.get("lfc") and c["lfc"] < LFC_FLOOR:
        f.append(f"below log2FC {LFC_FLOOR}")
    c["flags"] = f
    return c


def rank(cands, quant_ok: bool):
    """Primary order: log2FC descending. Target-caller count is a minor
    tiebreaker only. If quantification failed, fall back to fewest calling
    subclasses and say so in the result."""
    if quant_ok:
        cands.sort(key=lambda c: (-c["lfc"], -c["in_target"]))
    else:
        cands.sort(key=lambda c: (c["n_subclasses"], -c["in_target"]))
    return cands


# --------------------------------------------------------------------------
# orchestration
# --------------------------------------------------------------------------
@dataclass
class Result:
    gene: str
    locus: object
    window: tuple
    celltypes: CellTypes
    n_window_cres: int
    candidates: list
    quant_ok: bool
    n_tracks: tuple
    notes: list = field(default_factory=list)


def run(gene: str, k: int = 3, n_out: int = 10, flank: int = FLANK,
        n_bg: int = 40, seed: int = 0, idx=None, panel=None, mapping=None,
        loc=None, workers: int = 16) -> Result:
    mapping = atac.load_mapping() if mapping is None else mapping
    ct = rank_celltypes(gene, k=k, mapping=mapping)
    loc = loc or locus.resolve(gene)
    chrom, ws, we = loc.window(flank)
    idx = idx or atac.CcreIndex()

    notes = list(ct.warnings)
    if not ct.targets:
        raise LookupError(f"no covered target cell type for {gene}")
    if ct.uncoverable:
        notes.append("no chromatin data for top-ranked: "
                     + ", ".join(ct.uncoverable) + " (uncoverable; skipped)")

    cands = candidates(idx, chrom, ws, we, ct.targets, mapping)
    n_all = len(cands)
    quant_ok, n_tracks = False, (0, 0)
    if cands:
        cands, quant_ok, n_tracks = quantify(
            cands, chrom, ws, we, ct.targets, mapping, n_bg=n_bg, seed=seed,
            workers=workers)
        if not quant_ok:
            notes.append("bigWig reads failed; ranked by binary selectivity "
                         "(far less accurate)")
    if panel is None:
        from . import acetyl
        panel = acetyl.Panel()
    cands = [flag(c) for c in acetylation(panel, rank(cands, quant_ok))]
    return Result(gene, loc, (chrom, ws, we), ct, n_all, cands[:n_out],
                  quant_ok, n_tracks, notes)
