# cCRE_shortlist

Pipeline to identify AAV cell-type specific candidates.

Gene-anchored discovery of cell-type-selective candidate regulatory elements (cCREs) for
enhancer-AAV targeting in mouse brain. Given a gene symbol, it returns ranked ~500 bp mm10
elements to test.

## What it does

1. **Cell type** — rank brain cell subclasses by enrichment for the gene, from Allen ABC
   Atlas single-nucleus RNA (2.34M nuclei, 334 subclasses).
2. **Locus** — resolve the gene to mm10 via UCSC curated tracks, take the gene body ±500 kb.
3. **Elements** — pull cCREs in the window from the CATlas whole-mouse-brain snATAC atlas
   (22.1M calls across 275 subclasses, a shared 500 bp universe).
4. **Rank** — score each element by **target-versus-background chromatin accessibility**,
   read from 275 per-subclass bigWigs over HTTP range requests.
5. **Annotate** — report H3K27ac support across 16 matched adult ENCODE tissues. Reported
   only; it never gates the ranking (see below).

```bash
python scripts/run_pipeline.py Glp1r --celltypes 3 --max-candidates 10
```

## Why accessibility log2FC and not binary cCRE calls

Benchmarked against 11 in-vivo-validated Allen enhancer AAVs, same loci and candidate pools:

| Ranking signal | Median rank of the true enhancer | Recovered in top 10 |
|---|---|---|
| Binary cCRE selectivity | 29 | 0 / 11 |
| **Target-vs-background accessibility** | **3** | **8 / 11** |

Ground truth is `data/benchmark/allen_mouse_enhancers.tsv`, 18 mouse enhancers with mm10
coordinates from Table S1 of the striatal enhancer-AAV paper (PMC11463465).

## Why acetylation never filters

Support is *anti*-correlated with selectivity, measured across five genes:

| Element class | Fraction with an H3K27ac peak in any tissue |
|---|---|
| Selective, <20 of 275 subclasses | 33% |
| Mid, 20–100 | 62% |
| Broad, >100 | 81% |

Bulk tissue dilutes cell-type-restricted elements below the peak-calling threshold. For Vip,
none of its 12 selective elements has a peak in any tissue. Filtering on acetylation deletes
the best candidates. It is most useful inverted: broadly accessible **and** broadly acetylated
means promoter.

## Layout

```
src/ccre_find/     pipeline modules (locus, atac, acetyl, sequence, pipeline)
scripts/           data-layer builders, benchmark, deck generation
vendor/            Allen Institute PeakRankR ranking code, vendored (see vendor/NOTE.txt)
data/deck/         Glp1r slide deck + figures
SPEC.md            design history, every measurement and why each decision was made
BUILD_SPEC_v2.md   self-contained build spec for a clean reimplementation
```

The ~2.4 GB data layer is gitignored and regenerable; `SPEC.md` §3 and `BUILD_SPEC_v2.md` §5
give the exact sources and rebuild commands.

## Worked example: Glp1r

`data/deck/Glp1r_enhancer_candidates.pptx` — 7 slides covering the pipeline, the Glp1r
cell-type profile, accessibility across all 275 subclasses, an independent check against the
Allen Institute's own ranker, a browser view, and where the two chosen elements are and are
not open. Caveats are in the speaker notes.

Two candidates taken forward, both lateral septum selective:
`chr17:30,866,587-30,867,086` (log2FC 3.29) and `chr17:30,866,078-30,866,577` (log2FC 3.06).

## Known limits

- **Nothing here is validated in vivo.** Published screens report ~30% hit rates for
  well-chosen candidates. The output is a testing queue.
- **63 of 338 subclasses have no chromatin data**, concentrated in hindbrain (47% of pons and
  medulla). For Glp1r this bites: its two highest-expressing subclasses are uncoverable.
- **No pancreas or beta-cell data exists** in the layer, so for a gene like Glp1r that
  off-target is unchecked.
- Ranking reproduces only PeakRankR's *specificity* component. Their full composite adds
  sensitivity and magnitude and would likely do better.
- The 500 kb window is taken from the Allen screens, not derived from contact data.