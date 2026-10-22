# Build Spec: cCRE Enhancer Candidate Finder, quantitative v2

**Hand this to a fresh Claude Code session. It assumes no prior context.**

**Date:** 2026-10-21
**Target:** a reimplementation whose primary ranking signal is **quantitative
target-versus-background chromatin accessibility**, replacing binary cCRE calls.

---

## 1. What this tool does

Given a mouse gene, return ranked candidate regulatory elements (~500 bp, mm10) likely to
drive AAV transgene expression in the brain cell type that most selectively expresses that
gene.

Three steps:

1. **Cell type.** Rank brain cell types by enrichment for the gene, from single-nucleus RNA.
2. **Elements.** Find accessible elements at the locus and score how specifically accessible
   each is **in that cell type versus a background of other cell types**.
3. **Sanity check.** Report whether each element has H3K27ac support in any bulk tissue.

---

## 2. Why v2 exists: the measurement that forced it

v1 ranked candidates by **binary selectivity** — how many of the 275 cell-type cCRE call sets
include an element. That is too coarse. Benchmarked against 11 in-vivo-validated Allen
enhancer AAVs (section 7):

| Ranking signal | Median rank of the true enhancer | Recovered in top 10 |
|---|---|---|
| Binary cCRE selectivity (v1) | 29 | 0 / 11 |
| **Quantitative target-vs-background (v2)** | **3** | **8 / 11** |

Same candidate pools, same loci, same cell types. The only change is the ranking signal.
**This single change is the difference between a tool that works and one that does not.**
Everything else in this spec exists to support it.

---

## 3. Core algorithm

### Step 1 — target cell types

Read `data/expression/wmb10xv3_subclass_all.h5` (built already; section 5.1).

```
usable          = subclasses with n_cells >= 100
enrichment[i]   = log2( (mean[i] + 0.1) / (median(mean[usable]) + 0.1) )
tau             = sum(1 - mean[usable]/max(mean[usable])) / (n_usable - 1)
targets         = top K subclasses by mean expression, K default 3
```

- **The 100-cell floor is mandatory.** Without it, subclasses of 22 and 28 cells top the
  brainwide list for some genes on noise alone. 17 of 334 populated subclasses fall below it.
  Flag them as insufficiently sampled; never drop them silently.
- Warn when `tau < 0.7`: the gene is broadly expressed and no element will be selective.
- **63 of 338 subclasses have no chromatin data at all.** If a target is one of them, name it
  in the output as uncoverable and continue with the next covered type. Never score it zero.
  Absent data and absent signal are opposite findings.

### Step 2 — locus window

Resolve the gene to mm10 via the UCSC search API, then take gene body ± **500 kb**.

```
https://api.genome.ucsc.edu/search?search=<GENE>&genome=mm10
```

- **Use 500 kb, not 100 kb.** The Allen screens searched ~500 kb around marker genes. At
  100 kb, 6 of 16 benchmark enhancers fall outside the window entirely and can never be found.
- **Pin to mm10 and to curated mouse tracks.** Accept hits only from `ncbiRefSeqCurated`,
  `refGene`, `wgEncodeGencodeBasicVM25`, in that order. **Exclude `xenoRefGene`** — it is
  non-mouse. Require the returned `posName` to equal the query gene exactly, so a paralog is
  not substituted. UCSC returns 1-based inclusive; convert to 0-based half-open.
- **Do not use MyGene.info or current Ensembl for coordinates.** They return GRCm39 by
  default. For Pvalb that is 116 kb away from the mm10 answer. A window centred 116 kb off
  still returns elements, still returns peaks, and still produces a confident ranked list.
  The failure is silent and total.

### Step 3 — candidate elements

Query the prebuilt cCRE interval index (`data/atac/ccre_index.npz`, section 5.2) for all
elements overlapping the window. The atlas uses a **shared 500 bp element universe**: every
subclass BED lists which of the same fixed elements it calls. So group hits by exact
`(start, end)` and record which subclasses call each.

Keep elements called in at least one target cell type. This is a **recall filter only** —
selectivity is no longer scored from these calls.

### Step 4 — quantitative accessibility (THE CORE OF v2)

For the window, read signal from the per-subclass bigWigs over HTTP. **Do not download them**
— they total over 100 GB and are range-queryable.

```
base = https://decoder-genetics.wustl.edu/data/catlas/wholemousebrain/bigwig/
```

```
nbins      = window_length // 500
target_sig = mean over target subclasses of values(chrom, ws, we, bins=nbins)
bg_sig     = mean over N background subclasses, sampled from the other 272
             (N default 40, seeded for reproducibility)

per element:
  i0, i1     = bin indices covering the element
  tg         = mean(target_sig[i0:i1])
  bg         = mean(bg_sig[i0:i1])
  log2FC     = log2( (tg + 0.05) / (bg + 0.05) )
```

**Rank by `log2FC` descending. This is the primary output ordering.**

Implementation notes:
- One windowed read per subclass, not one read per element. 43 reads total, parallel across
  ~16 threads, roughly 60-120 s for a 1 Mb window. Reading per element would be hundreds of
  requests and is the obvious performance trap.
- The pseudocount 0.05 keeps low-coverage bins from producing extreme ratios.
- A failed track must return `None` and be skipped, not abort the query.
- Validated true positives score log2FC 1.57 to 4.18. Treat ~1.5 as the floor of interest.

### Step 5 — acetylation check (reporting only)

Intersect each candidate with H3K27ac replicated peaks from 16 matched adult mouse tissues
(`data/h3k27ac/`, section 5.4). Record tissue count, max signal, and which tissues.

**Never use this as a filter.** Measured across five genes, support is *anti*-correlated with
selectivity:

| Element class | Fraction with a peak in any tissue |
|---|---|
| Selective, <20 subclasses | 33% |
| Mid, 20-100 | 62% |
| Broad, >100 | 81% |

Bulk tissue dilutes cell-type-restricted elements below the peak-calling threshold. For Vip,
**none** of its 12 selective elements has a peak in any tissue. Filtering on acetylation
deletes the best candidates. Most of the validated Allen enhancers in the benchmark have zero
acetylation support.

It is most useful inverted: an element called in most subclasses **and** acetylated in most
tissues is almost certainly a promoter.

### Step 6 — output

Up to N candidates (default 10): coordinates, log2FC, target signal, background signal, how
many target types call it, how many of 275 subclasses call it, acetylation support, flags
(`UBIQUITOUS` at ≥90% of subclasses, `no acetylation support`). Sequence on demand from
`https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=..;start=..;end=..`.

---

## 4. Environment

Python 3.13, Windows. Exact working dependency set:

```
h5py  numpy  scipy  requests  pybigtools  openpyxl  fsspec
```

- **`pyBigWig` has no Windows build.** It fails at wheel-build. Use **`pybigtools`** (Rust,
  one wheel, no dependencies): `pybigtools.open(url)` works directly on an HTTP URL.
- **Do not `pip install bigtools`.** That is an unrelated Chinese NLP toolkit which pulls in
  Elasticsearch, Redis and MongoDB. The package you want is `pybigtools`.

---

## 5. Data layer — what exists and how to rebuild it

Total on disk ~2.4 GB. All mm10.

### 5.1 Per-subclass expression — `data/expression/wmb10xv3_subclass_all.h5` (58 MB)

Datasets: `mean`, `fraction` (both 338 × 32,285), `n_cells`, `groups`, `gene_symbol`,
`gene_identifier`. Covers 2,341,350 nuclei, 334 of 338 subclasses populated.

Rebuild: `scripts/derive_expression.py --all`. ~2.6 h.

- **No precomputed cluster means exist** in the Allen ABC Atlas. Verified against the release
  manifest. It must be derived.
- Source is the WMB-10Xv3 **log2** matrices only, 94.7 GB across 13 region files. The 189 GB
  figure includes `raw` duplicates you do not need.
- `X` is stored **CSR, cell-major**, so one gene's values are scattered across every cell's
  row. Per-gene remote reads are impossible; a single full streaming pass is the only route.
- Stream and discard: peak disk is one region file, 13.7 GB worst case.
- Block by **nonzero count (~20M), not row count**. At ~4,300 nonzeros per cell, a
  50,000-row block allocates several GB.
- Split the 1 GB cell metadata into per-region files in **one** pass, not once per region.
- **Checkpoint after every region** and retry downloads. An in-memory accumulation that dies
  at region 12 of 13 loses everything.

Validation: `scripts/validate_expression.py`. Two tiers, because Allen names a subclass after
a marker that distinguishes it *within* its region, not brainwide. Near-exclusive markers
(Mbp, Plp1, Aqp4, Cx3cr1, P2ry12, Pdgfra, Cldn5, Foxj1, Slc17a7, Slc32a1) must rank #1 — 10/10
pass. Multi-population markers need only reach the top 5 — 6/7 pass. The miss is Pvalb, where
cerebellar interneurons genuinely out-express the cortical `Pvalb Gaba` subclass; the data is
right and the naive expectation is wrong.

### 5.2 cCRE index — `data/atac/ccre_index.npz` (265 MB)

22,098,562 intervals, 275 subclasses, 21 chromosomes, all elements 499 bp.

Rebuild: `scripts/fetch_atac_beds.py` then `python src/ccre_find/atac.py`. ~10 min, 1.06 GB
of BEDs from
`https://decoder-genetics.wustl.edu/data/catlas/wholemousebrain/cCREs/`.

Arrays: `chrom`, `start`, `end`, `group` (sorted by chrom then start), `offsets` per chrom,
`chrom_names`, `group_names`, `max_len`. Query with two binary searches, bounding the scan by
`max_len` since elements are short.

### 5.3 Subclass mapping — `data/subclass_mapping.tsv`

`rna_subclass → atac_bed, atac_bigwig`. All **275 of 275** match exactly after canonicalising
(strip the leading number, `_`→space, `/`→`-`, `.`→`-`, lowercase). No hand curation needed.
63 RNA subclasses have no chromatin row; they are listed with empty fields.

Coverage gaps are concentrated in hindbrain: medulla glutamatergic 54% missing, pons
glutamatergic 50%, pons GABAergic 45%, medulla GABAergic 40%. Cortex, hippocampus, thalamus,
striatum, olfactory, glia and vascular are at **zero** gap. Rebuild:
`scripts/build_subclass_mapping.py`.

### 5.4 H3K27ac panel — `data/encode_panel.tsv` + `data/h3k27ac/*.bed` (73 MB)

16 adult mouse tissues, each with an H3K27ac experiment and a biosample-matched RNA-seq
experiment, all mm10, all with genuine replicated peaks. 5 brain, 11 periphery.

Rebuild: `scripts/encode_coverage.py`, `scripts/build_encode_panel.py`,
`scripts/fetch_h3k27ac_peaks.py`.

- ENCODE `output_type` strings make `"replicated" in s` **true** for `"pseudoreplicated
  peaks"`. Compare on the first token. An early check wrongly reported four tissues as
  pseudoreplicated-only because of this.
- Of 91 mouse H3K27ac tissue experiments, 65 are embryonic. Use the 17 adult ones only.
  Mixing stages lets an E11.5-only element look like a validated hit.

### 5.5 Tissue transcriptome — `data/encode_tissue_tpm.h5` (6 MB)

Gene × 16 tissue TPM, GENCODE M21 (the only annotation covering all 16; M4 covers 13 and uses
legacy numeric gene ids). Rebuild: `scripts/build_tissue_tpm.py`.

Not used in ranking. Keep it to tell the user what else expresses their gene. Sanity: Alb is
176-fold liver-enriched; Pvalb's top tissue is **skeletal muscle** at 3,658 TPM against 629 in
cerebellum.

---

## 6. Explicitly dropped — do not reimplement

**X-concordance.** v1 scored the Spearman correlation between an element's H3K27ac across the
16 tissues and the gene's expression in those tissues. Dropped after measurement:

- *Degenerate at real support levels.* Most elements have a peak in 1-2 of 16 tissues, so the
  vector is mostly tied zeros and the correlation is decided by *which* tissue holds the peak.
  At the Pvalb locus, 33 elements at breadth 1 produced only 7 distinct values.
- *Wrong question.* It measures agreement with a **bulk tissue** profile while the thing being
  selected for is a **cell type**. Pvalb's top tissue is skeletal muscle, so concordance
  ranked muscle enhancers first. The statistic worked; the answer was useless.

**Brain-versus-periphery specificity as a ranking term.** An enhancer need only be selective
for the cell type. Bulk brain bias is a different and weaker property.

**Ranking by how many target cell types call an element.** The top cell types for a gene are
frequently near-duplicates (for Pvalb, two cerebellar interneuron subclasses), so this rewards
breadth. Use it only as a minor tiebreaker.

**`nucleus` and `delivery` parameters.** Region restriction comes from the injection, not the
sequence.

---

## 7. Benchmark — the acceptance test

Ground truth: `data/benchmark/allen_mouse_enhancers.tsv`, 18 mouse enhancers with mm10
coordinates, validated in vivo and distributed via Addgene. From Table S1 of the striatal
enhancer-AAV paper, PMC11463465. Fetch the supplement from Europe PMC, not PMC directly:

```
https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11463465/supplementaryFiles
```

A 108 MB zip; the table is `media-1.xlsx`, sheet `Table S1`. Columns include cell type,
enhancer ID, species, genome assembly, proximal gene, cloned coordinates and sequence.
**Their mouse enhancers were selected from the same CATlas atlas this tool indexes**, so they
are definitely present in the data.

Gene-symbol fixes needed: `Drd1a→Drd1`, `TacR3→Tacr3`, `TacR1→Tacr1`, `Pnp2→Pnp`.

Harness: `scripts/benchmark.py`. For each enhancer, feed the pipeline its proximal gene and
record the rank of the element overlapping the true coordinates.

### Acceptance criteria

| Metric | v1 measured | v2 target |
|---|---|---|
| Validated cell type in top 5 | 14/16 | ≥ 14/16 |
| Enhancer inside the 500 kb window | 15/16 | ≥ 15/16 |
| Recovered as a candidate at all | 13/16 | ≥ 13/16 |
| **Median rank of true enhancer** | **29** | **≤ 5** |
| **Recovered in top 10** | **0/11** | **≥ 7/11** |

Per-enhancer v2 reference (log2FC ranking, 500 kb window, 5 target cell types, 40 background):

```
AiE0600m Nos1    rank 1   log2FC 3.86     AiE0779m Slc35d3 rank 1   3.05
AiE0780m Pdyn    rank 7   log2FC 1.67     AiE0785m Adora2a rank 27  2.74
AiE0782m Drd1    rank 3   log2FC 3.51     AiE0743m Tacr3   rank 2   2.13
AiE0784m Adora2a rank 25  log2FC 2.81     AiE0868m Tacr1   rank 6   2.03
AiE0869m Tacr1   rank 18  log2FC 1.57     AiE0873m Slc5a7  rank 1   3.50
AiE1404m Chodl   rank 1   log2FC 4.18
```

Known step-1 failures, not ranking failures: AiE0603m (Pou3f1) and AiE0769m (Pnp) rank their
validated cell type 14th and 27th, so the wrong cell types are targeted and no matching
element exists. AiE1426m (Nxph2) is outside even a 500 kb window.

---

## 8. Open questions worth addressing in v2

- **Background composition.** 40 random subclasses is arbitrary. Sampling matched for
  abundance, or using all 272, may sharpen the contrast. Measure against the benchmark.
- **Bin size.** 500 bp matches the element width. Finer binning may improve boundary accuracy
  at higher cost.
- **Taxonomic weighting of selectivity.** An element accessible in 5 subclasses that are all
  cerebellar interneurons is more useful than one in 5 unrelated types. The taxonomy makes
  this computable and it is currently ignored.
- **Window size.** 500 kb is taken from the Allen methods. It is not derived from anything
  here, and no TAD or contact data constrains it.
- **The two step-1 failures** suggest cell type ranking by mean expression alone is not always
  right. Fraction-expressing or a fold-change criterion may do better.
- Expected real-world hit rate for well-chosen candidates is ~30% in vivo. The deliverable is
  a testing queue, not a prediction.
