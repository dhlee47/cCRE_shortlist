"""mm10 sequence access (SPEC stage 1 and the FASTA deliverable).

The UCSC REST endpoint returns a region in well under a second, so the tool
does NOT download an 800 MB genome. Candidate elements are a few hundred bp
each and there are at most ten per run, so a handful of calls covers it.
"""
from __future__ import annotations

import time

import requests

API = "https://api.genome.ucsc.edu/getData/sequence"
GENOME = "mm10"


def fetch(chrom: str, start: int, end: int, genome: str = GENOME,
          attempts: int = 4) -> str:
    """Return the [start, end) sequence, uppercase, 0-based half-open."""
    last = None
    for i in range(1, attempts + 1):
        try:
            r = requests.get(API, params={"genome": genome, "chrom": chrom,
                                          "start": start, "end": end},
                             timeout=90)
            r.raise_for_status()
            j = r.json()
            if "dna" not in j:
                raise ValueError(f"no dna in response: {str(j)[:200]}")
            seq = j["dna"].upper()
            if len(seq) != end - start:
                raise ValueError(f"expected {end-start} bp, got {len(seq)}")
            return seq
        except Exception as e:                       # noqa: BLE001
            last = e
            if i < attempts:
                time.sleep(2 * i)
    raise RuntimeError(f"sequence fetch failed for {chrom}:{start}-{end}") from last


def with_flanks(chrom: str, start: int, end: int, flank: int = 50,
                genome: str = GENOME):
    """Core element plus symmetric flanks. Returns (seq, fstart, fend)."""
    fs = max(0, start - flank)
    return fetch(chrom, fs, end + flank, genome), fs, end + flank


def gc_content(seq: str) -> float:
    s = seq.upper()
    n = sum(c in "ACGT" for c in s)
    return (sum(c in "GC" for c in s) / n) if n else float("nan")


def to_fasta(records) -> str:
    """records: iterable of (header, sequence). Wrapped at 60 columns."""
    out = []
    for header, seq in records:
        out.append(f">{header}")
        out.extend(seq[i:i + 60] for i in range(0, len(seq), 60))
    return "\n".join(out) + "\n"
