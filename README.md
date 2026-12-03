# AAV Enhancer Shortlist

**Give it a mouse gene. Get back a ranked, testable list of ~500 bp regulatory elements likely
to drive AAV expression in the cell type that most selectively expresses it.**

![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Genome](https://img.shields.io/badge/genome-mm10-informational)
![Data](https://img.shields.io/badge/atlases-Allen%20ABC%20%7C%20CATlas%20%7C%20ENCODE-orange)
![Benchmarked](https://img.shields.io/badge/benchmarked-11%20validated%20enhancers-brightgreen)

![Agreement with the Allen Institute's own ranker](data/deck/figures/fig4_concordance.png)

*Independent check: ranking the same 136 candidates with the Allen Institute's own PeakRankR
gives **Spearman 0.981**, and **8 of the top 10 are shared**. Two different statistics, computed
from the same atlas in different ways, agree on which elements matter.*

[Who it's for](#who-its-for) · [Quick start](#quick-start) · [How it works](#how-it-works) ·
[How it was validated](#how-it-was-validated) · [Worked example](#worked-example-one-gene-end-to-end) ·
[Data sources](#data-sources-and-example-data) · [Limits](#limits-and-non-goals) ·
[For developers](#for-developers)

---

## Who it's for

Neuroscientists building **enhancer-AAVs** — viral vectors that express a transgene only in one
brain cell type, by putting a short, cell-type-selective regulatory element in front of it.

The hard part is choosing the element. Published catalogues cover the cell types that have
already been worked on. For anything else you are reading genome-browser tracks by eye and
guessing, and each guess costs a cloning run and a mouse cohort to answer.

## What problem it solves

Given a gene, the pipeline answers three questions in order, each from public atlas data:

1. **Which cell type should I target?** Rank 334 brain subclasses by how selectively they
   express the gene, from Allen ABC Atlas single-nucleus RNA — 2.34 million nuclei.
2. **Which elements are open in that cell type?** Pull candidate regulatory elements at the
   locus from the CATlas whole-mouse-brain snATAC atlas: 22.1 million calls across 275
   subclasses on a shared 500 bp coordinate universe.
3. **Which of those are actually selective?** Score every element on **target-versus-background
   chromatin accessibility**, read quantitatively from 275 per-subclass bigWig tracks over HTTP
   range requests — no 2 TB download.

The output is a ranked testing queue, not a prediction.

## Quick start

```bash
python scripts/run_pipeline.py Glp1r --celltypes 3 --max-candidates 10
```

The ~2.4 GB data layer is not in the repository — it is regenerable, and
[`BUILD_SPEC_v2.md` §5](BUILD_SPEC_v2.md) gives the exact sources and the rebuild commands.
`scripts/smoke_test.py` checks a built layer before you rely on it.

**Without building anything**, the committed results are the demo:

| | |
|---|---|
| [`data/deck/Glp1r_enhancer_candidates.pptx`](data/deck/Glp1r_enhancer_candidates.pptx) | 7-slide walkthrough of one real run, caveats in the speaker notes |
| [`data/benchmark/peakrankr_ranked.tsv`](data/benchmark/peakrankr_ranked.tsv) | all 136 candidates scored, both ways |
| [`data/benchmark/allen_mouse_enhancers.tsv`](data/benchmark/allen_mouse_enhancers.tsv) | the 18-enhancer ground-truth set |
| [`data/deck/figures/`](data/deck/figures/) | the six figures below |

## How it works

![The pipeline, gene in to ranked elements out](data/deck/figures/fig1_pipeline.png)

### The decision that makes it work: rank on accessibility, not on cCRE calls

Version 1 ranked candidates by **binary selectivity** — in how many of the 275 cell-type call
sets does this element appear? It seemed reasonable and it did not work. Benchmarked against 11
enhancer-AAVs with published in-vivo validation, on the same loci and the same candidate pools:

| Ranking signal | Median rank of the true enhancer | Recovered in top 10 |
|---|---|---|
| Binary cCRE selectivity (v1) | 29 | **0 of 11** |
| **Target-vs-background accessibility (v2)** | **3** | **8 of 11** |

Same data, same candidates, same cell types. Only the ranking statistic changed. A binary call
throws away the magnitude of the signal, and the magnitude is where the selectivity lives.

### The decision that keeps it honest: acetylation never filters

H3K27ac marks active regulatory elements, so filtering candidates on it looks obviously right.
Measured across five genes, it is backwards:

| Element class | Has an H3K27ac peak in any tissue |
|---|---|
| Selective (open in <20 of 275 subclasses) | 33% |
| Mid (20–100) | 62% |
| Broad (>100) | 81% |

Bulk-tissue acetylation dilutes a cell-type-restricted element below the peak-calling threshold.
For *Vip*, **none** of its 12 selective elements has a peak in any tissue. Filtering on
acetylation would have deleted exactly the candidates worth testing.

So it is reported and never gates the ranking. Inverted, it is genuinely useful: broadly
accessible **and** broadly acetylated means you are probably looking at a promoter.

## How it was validated

Three independent checks, none of which is "the code ran":

**1. Against enhancers that work in live animals.** The ground truth is 18 mouse enhancers with
mm10 coordinates from Table S1 of the striatal enhancer-AAV paper (PMC11463465) — elements
already shown to drive cell-type-specific expression in vivo. For the 11 whose target cell type
the atlas covers, the pipeline recovers 8 in its top 10, median rank 3. This is the result in
the table above, and it is the one that matters: it is measured against biology, not against
another algorithm.

**2. Against the Allen Institute's own ranker.** `vendor/pypeakranker` is the Allen's PeakRankR
specificity code, vendored unmodified. Scoring the same 136 *Glp1r* candidates with it gives
Spearman 0.981 against this pipeline's log2FC and shares 8 of the top 10 (the figure at the top
of this page). Two statistics derived differently from the same atlas landing in the same place
is evidence the ranking is reading real structure rather than an artefact of one formula.

**3. Measurement before assumption, repeatedly.** The decisions above were each made by
measuring and reversing an earlier design, not by reasoning from first principles:

- binary selectivity → quantitative accessibility, after it scored 0 of 11;
- an "X-concordance" statistic correlating acetylation against the gene's tissue profile, built
  and then **dropped** on measurement (degenerate at the support levels actually observed, and
  answering a bulk-tissue question about a cell-type property);
- a mandatory **100-cell floor** per subclass, added after subclasses of 22 and 28 cells topped
  the brainwide list for some genes on noise alone. 17 of 334 subclasses fall below it; they are
  flagged as under-sampled, never silently dropped.

[`SPEC.md`](SPEC.md) is the full design history — 884 lines, every measurement and every
reversal, with dates.

## Worked example: one gene end to end

![Expression across subclasses](data/deck/figures/fig2_expression.png)

*Step 1. The gene is sharply restricted, and the pipeline reports something a human would want
to know: the septal population is only its **second** strongest site.*

![Accessibility across all 275 subclasses](data/deck/figures/fig3_atac.png)

*Step 3–4. Target-versus-background accessibility for every candidate element across all 275
subclasses with chromatin data.*

![Genome browser view](data/deck/figures/fig5_browser.png)
![Where the chosen elements are open, and are not](data/deck/figures/fig6_panels.png)

*Where the two chosen elements sit, and — equally important — which subclasses they are closed in.*

From **136 candidates screened**, two were taken forward, both selective for the same target
population: `chr17:30,866,587-30,867,086` (log2FC 3.29) and `chr17:30,866,078-30,866,577`
(log2FC 3.06).

The full deck is [`data/deck/Glp1r_enhancer_candidates.pptx`](data/deck/Glp1r_enhancer_candidates.pptx),
with the caveats in the speaker notes rather than hidden.

## Data sources and example data

Everything here is public, published reference data. No internal or proprietary dataset is used
or included.

| Layer | Source | Scale |
|---|---|---|
| Single-nucleus RNA | Allen ABC Atlas, whole mouse brain 10xv3 | 2.34M nuclei, 334 subclasses |
| Chromatin accessibility | CATlas whole-mouse-brain snATAC | 22.1M cCRE calls, 275 subclasses |
| Quantitative accessibility | CATlas per-subclass bigWigs | 275 tracks, read by HTTP range request |
| H3K27ac | ENCODE, 16 matched adult tissues | reported only, never filters |
| Gene coordinates | UCSC curated tracks, mm10 | |
| Ground truth | PMC11463465 Table S1 | 18 validated mouse enhancers |

The committed `data/benchmark/*.tsv` files are real pipeline output over real public data, so
the benchmark claims can be checked without rebuilding the 2.4 GB layer.

## Limits and non-goals

Stated up front, because this produces a list of expensive experiments:

- **Nothing here is validated in vivo.** Published screens report roughly **30% hit rates** for
  well-chosen candidates. The output is a testing queue, and should be read as one.
- **63 of 338 subclasses have no chromatin data at all**, concentrated in hindbrain — 47% of
  pons and medulla subclasses are missing. This retires an early pitch for the tool: it was
  going to serve the brainstem and hypothalamus that published catalogues skip, and those turn
  out to be the worst-covered regions here, because the atlases followed the same data-rich
  areas the screens did. Strong in isocortex, hippocampus, olfactory, thalamus, striatum,
  pallidum, glia and vascular (zero gap); usable in midbrain (8–11% missing) and hypothalamus
  (~27%); weak in pons and medulla.
- **A gene's best cell type may be uncoverable.** For the worked example, its two
  highest-expressing subclasses have no chromatin data.
- **Only brain.** No pancreas or beta-cell data exists in the layer, so for a gene expressed
  outside the CNS that off-target risk is simply unchecked.
- **Partial reimplementation of PeakRankR.** Only its *specificity* component. The full
  composite adds sensitivity and magnitude and would likely do better.
- **The ±500 kb window is inherited**, taken from the Allen screens rather than derived from
  chromatin contact data.
- No cross-species conservation, no isoform resolution, no sequence-level enhancer design, and
  it does **not** check whether a validated enhancer already exists for your cell type — that is
  on you, via the Allen Genetic Tools Atlas and Addgene.

## For developers

```
src/ccre_find/locus.py       gene symbol -> mm10 coordinates, gene body +/- 500 kb
src/ccre_find/atac.py        CATlas cCRE calls and per-subclass bigWig log2FC
src/ccre_find/acetyl.py      ENCODE H3K27ac support (reported, never filters)
src/ccre_find/sequence.py    element sequence retrieval
src/ccre_find/pipeline.py    the four stages wired together
scripts/                     data-layer builders, the benchmark, deck generation
vendor/pypeakranker/         Allen Institute PeakRankR, vendored unmodified (vendor/NOTE.txt)
```

```bash
python scripts/run_pipeline.py <GENE> --celltypes 3 --max-candidates 10
python scripts/benchmark.py              # reproduces the 11-enhancer benchmark
python scripts/smoke_test.py             # checks a freshly built data layer
node scripts/build_deck.js               # regenerates the worked-example deck
```

Two documents, deliberately separate:

- **[SPEC.md](SPEC.md)** — the design history. Every measurement, and why each decision was made
  or reversed, in order.
- **[BUILD_SPEC_v2.md](BUILD_SPEC_v2.md)** — a self-contained build spec that assumes no prior
  context, for reimplementing the pipeline from scratch.
