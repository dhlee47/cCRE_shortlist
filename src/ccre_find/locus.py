"""Gene to mm10 locus resolution (SPEC stage 1).

Build safety is the whole point of this module. MyGene.info and current
Ensembl return GRCm39/mm39 by default; for Pvalb that is 116 kb away from the
mm10 answer. Every other dataset in this tool is mm10, so a silent mm39
coordinate would put the search window over the wrong DNA and still return
plausible-looking results. This resolver only ever asks UCSC for mm10, and
only trusts curated mouse gene tracks.
"""
from __future__ import annotations

import re
import time
from dataclasses import dataclass

import requests

SEARCH = "https://api.genome.ucsc.edu/search"
GENOME = "mm10"
# ordered by preference; xenoRefGene is NON-mouse and must never be used
TRACKS = ("ncbiRefSeqCurated", "refGene", "wgEncodeGencodeBasicVM25")
POS_RE = re.compile(r"^(chr[\w.]+):(\d+)-(\d+)$")


@dataclass
class Locus:
    gene: str
    chrom: str
    start: int
    end: int
    genome: str
    track: str

    @property
    def length(self) -> int:
        return self.end - self.start

    def window(self, flank: int = 500_000):
        """Search window: gene body plus symmetric flanks, clipped at 0."""
        return self.chrom, max(0, self.start - flank), self.end + flank

    def __str__(self):
        return (f"{self.gene} {self.chrom}:{self.start:,}-{self.end:,} "
                f"({self.length:,} bp, {self.genome}, {self.track})")


def resolve(gene: str, genome: str = GENOME, attempts: int = 4) -> Locus:
    last = None
    for i in range(1, attempts + 1):
        try:
            r = requests.get(SEARCH, params={"search": gene, "genome": genome},
                             timeout=90)
            r.raise_for_status()
            matches = r.json().get("positionMatches", [])
            break
        except Exception as e:                       # noqa: BLE001
            last = e
            if i == attempts:
                raise RuntimeError(f"UCSC search failed for {gene}") from last
            time.sleep(2 * i)

    by_track = {m.get("trackName"): m.get("matches", []) for m in matches}
    for track in TRACKS:
        for hit in by_track.get(track, []):
            if str(hit.get("posName", "")).lower() != gene.lower():
                continue                 # avoid paralogs and partial matches
            m = POS_RE.match(str(hit.get("position", "")))
            if not m:
                continue
            chrom, s, e = m.group(1), int(m.group(2)), int(m.group(3))
            # UCSC search returns 1-based inclusive; convert to 0-based half-open
            return Locus(gene, chrom, s - 1, e, genome, track)

    seen = sorted(t for t, v in by_track.items() if v)
    raise LookupError(
        f"no exact mm10 match for {gene!r} in {TRACKS}; tracks with hits: {seen}")


def promoter_zone(loc: Locus, pad: int = 1000):
    """TSS +/- pad. Strand is not returned by search, so both ends are padded;
    promoter-proximal elements are flagged, not dropped (SPEC stage 1)."""
    return [(max(0, loc.start - pad), loc.start + pad),
            (max(0, loc.end - pad), loc.end + pad)]
