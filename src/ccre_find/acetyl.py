"""H3K27ac nomination and X-concordance (SPEC stage 2).

This is the step that makes the acetylation-first ordering earn its place.
Peak presence alone cannot tell an enhancer of gene X from a neighbouring
gene's enhancer sitting in the same window, and a 200 kb window around a gene
usually contains several other genes' regulatory elements.

X-concordance fixes that: across the 16 matched adult tissues, correlate an
element's acetylation signal against gene X's own expression. A real X
enhancer should be acetylated where X is on and quiet where X is off.
"""
from __future__ import annotations

import csv
import os
from dataclasses import dataclass, field

import h5py
import numpy as np
from scipy import stats

PANEL = "data/encode_panel.tsv"
PEAK_DIR = "data/h3k27ac"
TPM = "data/encode_tissue_tpm.h5"

# weights for the systemic off-target score; liver dominates AAV biodistribution
PERIPH_WEIGHTS = {"liver": 3.0, "heart": 1.5, "kidney": 1.5, "spleen": 1.0}

# Below this many tissues with a called peak, the signal vector is mostly tied
# zeros and Spearman is determined by WHICH tissue carries the peak rather than
# by any relationship. Measured on Pvalb: at breadth 1, 33 elements produced
# only 7 distinct rho values. Concordance is reported as unavailable instead.
MIN_BREADTH_FOR_RHO = 4


@dataclass
class Element:
    chrom: str
    start: int
    end: int
    signal: np.ndarray          # per tissue, panel order
    breadth: int                # tissues with a called peak
    concordance: float          # spearman rho vs gene X across tissues
    conc_p: float
    brain_mean: float
    periph_mean: float
    periph_weighted: float
    in_promoter: bool = False
    tier: int = 0
    notes: list = field(default_factory=list)

    @property
    def length(self):
        return self.end - self.start

    @property
    def brain_specificity(self) -> float:
        """-1 (periphery only) to +1 (brain only). Independent of concordance,
        which for a gene like Pvalb tracks skeletal muscle rather than brain."""
        tot = self.brain_mean + self.periph_mean
        return 0.0 if tot <= 0 else (self.brain_mean - self.periph_mean) / tot


class Panel:
    """The 16 matched adult tissues, their peaks, and their transcriptomes."""

    def __init__(self, panel=PANEL, peak_dir=PEAK_DIR, tpm=TPM):
        self.rows = list(csv.DictReader(open(panel, encoding="utf-8"),
                                        delimiter="\t"))
        self.tissues = [r["tissue"] for r in self.rows]
        self.category = [r["category"] for r in self.rows]
        self.brain = np.array([c == "brain" for c in self.category])
        self.peaks = {}
        for r in self.rows:
            p = os.path.join(peak_dir, f"{r['peak_file']}.bed")
            self.peaks[r["tissue"]] = _load_narrowpeak(p)
        with h5py.File(tpm, "r") as f:
            self._tpm = f["tpm"][:]
            self._tpm_tissues = [s.decode() for s in f["tissue"][:]]
            self._tpm_sym = [s.decode() for s in f["gene_symbol"][:]]
        # align the TPM columns to panel order
        col = {t: i for i, t in enumerate(self._tpm_tissues)}
        self._cols = [col[t] for t in self.tissues if t in col]
        self._aligned = [t for t in self.tissues if t in col]
        if len(self._aligned) != len(self.tissues):
            missing = set(self.tissues) - set(self._aligned)
            raise ValueError(f"no TPM for {missing}")
        self._sym2i = {}
        for i, s in enumerate(self._tpm_sym):
            if s:
                self._sym2i.setdefault(s, i)

    def gene_tpm(self, gene: str) -> np.ndarray | None:
        i = self._sym2i.get(gene)
        return None if i is None else self._tpm[i, self._cols].astype(np.float64)

    def anchor_quality(self, gene: str):
        """Is gene X brain-biased enough for X-concordance to mean anything?

        Concordance correlates element signal against the gene's own tissue
        profile. If that profile peaks outside the brain, concordance selects
        the non-brain enhancer. Pvalb is the worked example: 3,658 TPM in
        gastrocnemius against 629 in cerebellum, so concordance tracks muscle.
        """
        tpm = self.gene_tpm(gene)
        if tpm is None:
            return {"ok": False, "reason": "gene absent from the TPM table"}
        brain = float(tpm[self.brain].mean())
        periph = float(tpm[~self.brain].mean())
        ratio = brain / periph if periph > 0 else float("inf")
        top = self.tissues[int(np.argmax(tpm))]
        top_is_brain = self.category[int(np.argmax(tpm))] == "brain"
        return {
            "ok": ratio >= 1.0 and top_is_brain,
            "brain_mean": brain, "periph_mean": periph, "ratio": ratio,
            "top_tissue": top, "top_is_brain": top_is_brain,
            "reason": ("" if (ratio >= 1.0 and top_is_brain) else
                       f"top tissue is {top}; brain/periphery TPM ratio "
                       f"{ratio:.2f} - concordance will track non-brain signal"),
        }


def _load_narrowpeak(path):
    chrom, start, end, sig = [], [], [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            chrom.append(p[0])
            start.append(int(p[1]))
            end.append(int(p[2]))
            sig.append(float(p[6]))
    c = np.array(chrom)
    s = np.array(start, np.int32)
    e = np.array(end, np.int32)
    v = np.array(sig, np.float32)
    order = np.lexsort((s, c))
    return {"chrom": c[order], "start": s[order], "end": e[order],
            "signal": v[order]}


def _overlaps(pk, chrom, start, end):
    m = pk["chrom"] == chrom
    if not m.any():
        return np.empty(0, np.int64)
    idx = np.flatnonzero(m)
    s, e = pk["start"][idx], pk["end"][idx]
    keep = (e > start) & (s < end)
    return idx[keep]


def nominate(panel: Panel, gene: str, chrom: str, start: int, end: int,
             promoter_zones=(), min_tissues: int = 1):
    """Merge peaks across tissues into candidate elements and score each."""
    # 1. union of peak intervals in the window, merged
    segs = []
    for t in panel.tissues:
        pk = panel.peaks[t]
        for i in _overlaps(pk, chrom, start, end):
            segs.append((max(int(pk["start"][i]), start),
                         min(int(pk["end"][i]), end)))
    if not segs:
        return []
    segs.sort()
    merged = [list(segs[0])]
    for s, e in segs[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])

    # 2. per element, per tissue: strongest overlapping peak
    tpm = panel.gene_tpm(gene)
    out = []
    for s, e in merged:
        sig = np.zeros(len(panel.tissues), np.float64)
        for j, t in enumerate(panel.tissues):
            pk = panel.peaks[t]
            hit = _overlaps(pk, chrom, s, e)
            if len(hit):
                sig[j] = float(pk["signal"][hit].max())
        breadth = int((sig > 0).sum())
        if breadth < min_tissues:
            continue

        rho, pval = float("nan"), float("nan")
        if (tpm is not None and breadth >= MIN_BREADTH_FOR_RHO
                and np.ptp(sig) > 0 and np.ptp(tpm) > 0):
            rho, pval = stats.spearmanr(sig, tpm)

        periph = ~panel.brain
        wts = np.array([PERIPH_WEIGHTS.get(t, 0.5) for t in panel.tissues])
        el = Element(
            chrom=chrom, start=s, end=e, signal=sig, breadth=breadth,
            concordance=float(rho), conc_p=float(pval),
            brain_mean=float(sig[panel.brain].mean()),
            periph_mean=float(sig[periph].mean()),
            periph_weighted=float((sig * wts * periph).sum() / wts[periph].sum()),
            in_promoter=any(not (e <= ps or s >= pe) for ps, pe in promoter_zones),
        )
        out.append(el)

    # 3. tiers (SPEC stage 6). Acetylation scores and tiers, it never gates.
    need = concordance_power(len(panel.tissues))
    for el in out:
        has_rho = el.concordance == el.concordance
        if has_rho and el.concordance >= need:
            el.tier = 1                     # significant positive concordance
        else:
            el.tier = 2                     # acetylated, concordance not shown
        if el.in_promoter:
            el.notes.append("promoter-proximal")
        if el.breadth < MIN_BREADTH_FOR_RHO:
            el.notes.append(f"rho n/a (breadth {el.breadth})")
        elif not has_rho:
            el.notes.append("rho n/a (no variance)")
        if el.breadth == len(panel.tissues):
            el.notes.append("ubiquitous")
    return out


def concordance_power(n_tissues: int) -> float:
    """abs(rho) needed for p<0.05 two-tailed, t approximation (SPEC 3.4.1)."""
    df = max(n_tissues - 2, 1)
    tcrit = 2.145 if df >= 14 else 2.3
    return float(np.sqrt(tcrit ** 2 / (df + tcrit ** 2)))
