"""Chromatin accessibility access layer (SPEC stage 4).

Two data paths, deliberately different:

  * cCRE calls, per subclass, are LOCAL. 275 BED files totalling ~1 GB are
    consolidated once into a single sorted interval index so a locus query is
    a pair of binary searches instead of 1 GB of file IO.
  * Quantitative signal is REMOTE. The per-subclass bigWigs total >100 GB and
    are never downloaded; pybigtools range-reads them over HTTP.
"""
from __future__ import annotations

import csv
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

BED_DIR = "data/atac/cCREs"
INDEX = "data/atac/ccre_index.npz"
MAPPING = "data/subclass_mapping.tsv"
BIGWIG_BASE = ("https://decoder-genetics.wustl.edu/data/catlas/"
               "wholemousebrain/bigwig/")


# --------------------------------------------------------------------------
# subclass mapping
# --------------------------------------------------------------------------
def load_mapping(path: str = MAPPING):
    """rna_subclass -> {'bed': ..., 'bigwig': ...}; only covered subclasses."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["atac_bed"]:
                out[row["rna_subclass"]] = {"bed": row["atac_bed"],
                                            "bigwig": row["atac_bigwig"]}
    return out


def uncovered_subclasses(path: str = MAPPING):
    """Subclasses with no chromatin data. Reported, never silently dropped."""
    with open(path, encoding="utf-8") as fh:
        return [r["rna_subclass"] for r in csv.DictReader(fh, delimiter="\t")
                if not r["atac_bed"]]


# --------------------------------------------------------------------------
# cCRE interval index
# --------------------------------------------------------------------------
def build_index(bed_dir: str = BED_DIR, out: str = INDEX):
    beds = sorted(f for f in os.listdir(bed_dir) if f.endswith(".bed"))
    print(f"indexing {len(beds)} BED files from {bed_dir}")
    t0 = time.time()

    chrom_ids: dict[str, int] = {}
    C, S, E, G = [], [], [], []
    for gi, bed in enumerate(beds):
        with open(os.path.join(bed_dir, bed), encoding="utf-8") as fh:
            for line in fh:
                p = line.split("\t", 3)
                if len(p) < 3:
                    continue
                ci = chrom_ids.setdefault(p[0], len(chrom_ids))
                C.append(ci)
                S.append(int(p[1]))
                E.append(int(p[2]))
                G.append(gi)
        if (gi + 1) % 50 == 0:
            print(f"  {gi+1}/{len(beds)}  {len(S):,} intervals", flush=True)

    C = np.asarray(C, np.int16)
    S = np.asarray(S, np.int32)
    E = np.asarray(E, np.int32)
    G = np.asarray(G, np.int16)

    order = np.lexsort((S, C))
    C, S, E, G = C[order], S[order], E[order], G[order]

    chrom_names = [k for k, _ in sorted(chrom_ids.items(), key=lambda kv: kv[1])]
    offsets = np.searchsorted(C, np.arange(len(chrom_names) + 1)).astype(np.int64)

    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out, chrom=C, start=S, end=E, group=G, offsets=offsets,
             chrom_names=np.array(chrom_names),
             group_names=np.array([b[:-4] for b in beds]),
             max_len=np.int32(int((E - S).max())))
    print(f"wrote {out}: {len(S):,} intervals, {len(beds)} subclasses, "
          f"{len(chrom_names)} chroms, max element {int((E-S).max())} bp, "
          f"{time.time()-t0:.0f}s")


class CcreIndex:
    """Sorted interval index over all per-subclass cCRE calls."""

    def __init__(self, path: str = INDEX):
        z = np.load(path, allow_pickle=False)
        self.chrom = z["chrom"]
        self.start = z["start"]
        self.end = z["end"]
        self.group = z["group"]
        self.offsets = z["offsets"]
        self.chrom_names = [str(x) for x in z["chrom_names"]]
        self.group_names = [str(x) for x in z["group_names"]]
        self.max_len = int(z["max_len"])
        self._cid = {c: i for i, c in enumerate(self.chrom_names)}

    def __len__(self):
        return len(self.start)

    def query(self, chrom: str, start: int, end: int):
        """Indices of cCREs overlapping [start, end) on chrom."""
        ci = self._cid.get(chrom)
        if ci is None:
            return np.empty(0, np.int64)
        lo, hi = int(self.offsets[ci]), int(self.offsets[ci + 1])
        s = self.start[lo:hi]
        # elements are short, so bound the scan by the longest one seen
        a = lo + int(np.searchsorted(s, max(0, start - self.max_len), "left"))
        b = lo + int(np.searchsorted(s, end, "right"))
        if b <= a:
            return np.empty(0, np.int64)
        idx = np.arange(a, b)
        keep = (self.end[idx] > start) & (self.start[idx] < end)
        return idx[keep]

    def subclasses_at(self, chrom: str, start: int, end: int):
        """Subclass -> list of (start, end) cCREs overlapping the window."""
        out: dict[str, list[tuple[int, int]]] = {}
        for i in self.query(chrom, start, end):
            out.setdefault(self.group_names[int(self.group[i])], []).append(
                (int(self.start[i]), int(self.end[i])))
        return out


# --------------------------------------------------------------------------
# remote signal
# --------------------------------------------------------------------------
def signal(chrom: str, start: int, end: int, bigwigs, bins: int = 1,
           workers: int = 12, stat: str = "mean"):
    """Range-read a locus from many remote bigWigs in parallel.

    bigwigs: iterable of bigWig filenames from the mapping table.
    Returns {bigwig_name: np.ndarray(bins)}; a failed track maps to None so a
    single unreachable file never fails the whole query.
    """
    import pybigtools

    def one(name):
        try:
            b = pybigtools.open(BIGWIG_BASE + name)
            v = b.values(chrom, start, end, bins=bins, summary=stat, fillna=0.0)
            return name, np.asarray(v, np.float32)
        except Exception:                            # noqa: BLE001
            return name, None

    out = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for name, arr in ex.map(one, list(bigwigs)):
            out[name] = arr
    return out


if __name__ == "__main__":
    build_index()
