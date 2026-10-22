# cCRE Candidate Finder for Cell-Type-Selective AAV Enhancers

**Version:** 0.3
**Date:** 2026-10-22
**Status:** implemented and benchmarked against validated Allen enhancer AAVs
**Architecture:** cell-type-first, ranked on quantitative target-vs-background accessibility.

> This document is the **design history**: every measurement, and why each decision was made
> or reversed. For a self-contained build spec aimed at a clean reimplementation, see
> `BUILD_SPEC_v2.md`.

---

## 1. Purpose

Given a mouse gene *X*, return ranked candidate cCRE sequences likely to drive AAV transgene
expression in the brain cell type that most selectively expresses *X*.

Three steps, in this order:

1. **Find the cell type.** Rank brain cell types by enrichment for gene *X* in single-nucleus
   RNA data.
2. **Find its cCREs.** Take the accessible elements at the locus that are called in that cell
   type, and score how selectively they are called across all 275 subclasses.
3. **Rank them.** Score each element by **target-versus-background chromatin accessibility**
   (log2FC) read from the per-subclass bigWigs. This, not binary cCRE selectivity, is what
   makes the rankings usable (10.5).
4. **Check they are real.** Ask whether each element has any basis for acetylation in any
   tissue, as evidence that it is a functional regulatory element at all.

### 1.1 What this deliberately does not do

**It does not require brain-specific bulk acetylation.** Selectivity is a property of the cell
type, measured from the per-subclass cCRE calls in step 2. Bulk tissue acetylation answers a
different and much weaker question, namely whether the element does anything anywhere, so the
bar in step 3 is "any tissue" rather than "brain".

**It does not correlate acetylation against the gene's tissue profile.** An earlier draft
scored an "X-concordance" statistic for exactly that. It was dropped on 2026-10-16 after
measurement, for two reasons recorded in 10.3: the statistic is degenerate at the support
levels actually observed, and it answers a question about bulk tissue when the thing being
selected for is a cell type. The tissue transcriptome table it needed is retained, because it
remains the cheapest way to tell the user what else expresses their gene.

**It does not rank by how many of the top cell types call an element.** The top cell types for
a gene are often near-duplicates, so that metric rewards breadth. Selectivity across all 275
subclasses dominates the ranking instead.

### 1.2 Where it works, and where it does not

Measured 2026-10-15, not assumed. The chromatin atlas covers 275 of 338 transcriptomic
subclasses, and the 63 gaps are concentrated in hindbrain.

- **Strong**: isocortex, hippocampus, olfactory, thalamus, striatum, pallidum, cortical
  subplate, glia, vascular. Zero gap.
- **Usable**: midbrain, 8 to 11% of subclasses missing. Hypothalamus, roughly 27% missing.
- **Weak**: pons and medulla, 47% of subclasses missing.

This retires an early argument for the tool. It was pitched partly as serving brainstem and
hypothalamus, the territory published enhancer catalogues skip. Those are the worst-covered
regions here, because the atlas and the screens followed the same data-rich areas. Full
breakdown in 3.2.3.

### 1.3 Non-goals

- Does not check whether a validated enhancer already exists for the target cell type. That is
  the user's responsibility, via the Allen Genetic Tools Atlas and Addgene.
- No cross-species conservation analysis in v1.
- No isoform-level resolution.
- No spinal cord or peripheral nervous system.
- No sequence-level enhancer design or synthetic optimization.
- Does not predict in vivo activity. It produces a ranked testing queue.

---

## 2. Inputs and outputs

### Inputs

| Parameter | Type | Default | Notes |
|---|---|---|---|
| `gene` | string | required | MGI symbol |
| `flank` | int | 500000 | bp each side of the gene body |
| `celltypes` | int | 3 | how many top cell types to target |
| `max_candidates` | int | 10 | |

`taxonomy_level` is fixed at subclass: the chromatin atlas ships one file per subclass and
nothing finer, so there is nothing to pair a supertype or cluster against.

`nucleus` and `delivery` were dropped in v0.2. Region restriction comes from the injection,
not the sequence, and delivery route only mattered to the peripheral off-target weighting that
went with X-concordance.

### Outputs

1. **Ranked cell type table.** Mean expression, fraction expressing, log2 fold change over the
   median subclass, cell count. Flags for low sampling and for low overall specificity.
2. **Ranked candidate table.** Coordinates, how many of 275 subclasses call the element,
   selectivity, how many target cell types call it, acetylation support and in which tissues.
   Flags for ubiquitous elements and for zero acetylation support.
3. **FASTA.** mm10 sequence per candidate, fetched on demand, core plus 50 bp flanks.
4. **Uncoverable list.** Any target cell type with no chromatin data, named explicitly.
5. **Run report.** Data versions, parameters, and an explicit statement when nothing clears.

Heatmaps and a UCSC session remain planned but unimplemented.

---

## 3. Data sources

| Stage | Resource | Size | Access mode |
|---|---|---|---|
| Gene coordinates | Ensembl REST or MyGene.info | — | live web |
| H3K27ac, adult mouse tissues | ENCODE ChIP-seq, 17 experiments over 16 tissues | **approx 20 MB** of peaks; bigWigs range-queried | download peaks, stream signal |
| Matched tissue transcriptome | ENCODE mouse tissue RNA-seq, same biosamples where available | small | live web |
| cCRE registry | ~~ENCODE SCREEN~~ **the union of the 275 CATlas subclass BEDs** | included below | — |
| Per-subclass cCRE calls | CATlas `cCREs/`, 275 BED files, one per subclass | **1.06 GB**, consolidated to a 265 MB index | download once |
| Quantitative accessibility | CATlas `bigwig/`, approx 280 files | **100 to 150 GB total** | **HTTP range query, never downloaded** |
| cCRE master list | CATlas SI Table 7 | 48 MB | download once |
| Nucleus metadata, 2.3M nuclei | CATlas SI Table 2 | 348 MB | optional |
| snRNA cell types | Allen ABC Atlas, whole mouse brain 10Xv3 | see 3.2 | download once, derive, discard |
| Genome sequence | ~~mm10 2bit~~ **UCSC REST `getData/sequence`** | **0 MB**, 0.4 s per call | live web |
| Gene coordinates | UCSC `search`, mm10, curated tracks only | — | live web |

**Steady state on disk: roughly 3 to 5 GB.** See 3.2 for the one transient exception.

### 3.1 The bigWigs are range-queryable and must not be downloaded

The CATlas per-subclass signal tracks total well over 100 GB, with single files reaching
4.9 GB for abundant types such as oligodendrocytes and layer 2/3 cortical neurons. Downloading
them is unnecessary. bigWig is an indexed random-access format, so signal for a single
locus-sized window can be pulled from all 280 remote tracks over HTTP range requests using
pyBigWig or the UCSC utilities.

This collapses the heaviest component of the data layer to zero disk and a few seconds of
network per query. The per-subclass BED files give presence and absence across 275 subclasses
for the specificity index, and the remote bigWigs supply quantitative signal for candidate
windows only.

### 3.2 The snRNA side: resolved 2026-10-14

**Phase 0a is closed. No precomputed cluster-mean expression table exists.** Verified against
the ABC Atlas release manifest for `20261031`, the current release, covering 594 files across
43 datasets. The taxonomy metadata holds labels, colours and membership only. The one file that
sounds promising, `example_genes_all_cells_expression.csv`, covers example genes, not all genes.

It must be derived. Four findings constrain how.

**1. The real source is 94.7 GB, not 189 GB.** The whole mouse brain 10Xv3 expression matrices
total 189.4 GB because every region ships as both `raw` and `log2`. Only `log2` is needed, which
is 94.7 GB across 13 region files, the largest being midbrain at 13.7 GB.

**2. Per-gene remote reads are impossible.** `X` is stored as `csr_matrix`, cell-major, with
407M nonzeros in the cortical subplate file alone. One gene's values are scattered across every
cell's row, so extracting a single gene means touching the whole file. A gene-major `csc_matrix`
layout would have made the entire local data layer unnecessary. It is not.

**3. But the files are streamed, not stored.** Read each region file over HTTP, accumulate
per-group sums, discard. Peak disk is one file at a time, 13.7 GB worst case, and zero with
true streaming. Nothing from the 94.7 GB is retained.

**4. Measured throughput is 11.2 MB/s sustained** on a single connection, giving roughly
2.3 hours serial for the 13 region files. Compute is negligible beside it, at 11 seconds to
accumulate 387M nonzeros. Run once, never again.

The run must **checkpoint after every region and retry on network errors**. A single
unhandled blip two hours into an in-memory accumulation loses the whole pass. State is written
to `data/cache/ckpt_<level>.npz` after each region and a restart resumes from it.

Two further implementation notes earned the hard way. The cell metadata must be split into per-region
files in **one** pass, not re-parsed per region, which costs 18 seconds once instead of 13
times over 1 GB. And blocks must be sized by **nonzeros, not rows**: at roughly 4,300 nonzeros
per cell, a 50,000-row block allocates several GB on the dense regions. A 20M-nonzero target
caps peak block memory near 0.6 GB.

### 3.2.1 Derived table

Taxonomy level sizes, confirmed from the membership table:

| Level | Terms | Mean table, float32 |
|---|---|---|
| class | 34 | 4 MB |
| subclass | 338 | 44 MB |
| supertype | 1,201 | 155 MB |
| cluster | 5,322 | 687 MB |

32,285 genes. Storing means plus fraction-expressing at class, subclass and supertype costs
roughly **400 MB**. Cluster level would add 1.4 GB and is not worth it, for the reason in 3.2.2.

Join path, confirmed: `cell_metadata.csv` carries `cluster_alias` and `feature_matrix_label`,
and `cluster_to_cluster_annotation_membership.csv` maps each alias to all five annotation
levels. Metadata download is roughly 1 GB.

### 3.2.2 Working resolution is subclass. Phase 0c resolved 2026-10-15

The chromatin atlas ships **275** per-subclass BED files against **338** transcriptomic
subclasses, so RNA-ATAC pairing is a subclass-level operation. `taxonomy_level` cannot
meaningfully exceed subclass, because nothing exists to pair a supertype or cluster against.

**The join is clean.** After canonicalizing the numeric prefix, underscores, slashes and case,
**all 275 ATAC files match an RNA subclass exactly**. Zero ambiguous cases, zero requiring a
human decision. The hand-curation I expected is not needed. Mapping frozen at
`data/subclass_mapping.tsv`.

**63 RNA subclasses have no chromatin data**, and they are not randomly distributed.

### 3.2.3 Coverage gaps are concentrated in hindbrain, which narrows the scope

| Class | Subclasses | No ATAC | Gap |
|---|---|---|---|
| 24 MY Glut | 26 | 14 | 54% |
| 23 P Glut | 18 | 9 | 50% |
| 26 P GABA | 20 | 9 | 45% |
| 27 MY GABA | 25 | 10 | 40% |
| 12 HY GABA | 19 | 6 | 32% |
| 16 HY MM Glut | 2 | 2 | 100% |
| 14 HY Glut | 19 | 3 | 16% |
| 19 MB Glut | 37 | 4 | 11% |
| all others | — | — | 0 to 8% |

21 of 34 classes have complete coverage. Cortex, hippocampus, thalamus, striatum, olfactory
bulb, all glial classes and vascular are at **zero** gap. Pons and medulla together account for
42 of the 63 gaps, which is 47% of all hindbrain subclasses.

**This contradicts part of the value argument in section 1 and the argument loses.** The tool
was pitched as useful for territory the published enhancer catalogues skip, naming brainstem
and hypothalamus. Those are exactly the regions where the chromatin atlas is thinnest, because
both the enhancer screens and the atlas followed the same data-rich regions. Roughly half of
pons and medulla subclasses cannot be scored at all.

Revised honest scope:

- **Strong**: isocortex, hippocampus, olfactory, thalamus, striatum, pallidum, cortical
  subplate, glia, vascular. Full subclass coverage.
- **Usable with gaps**: midbrain at 8 to 11% missing, hypothalamus at roughly 27% missing.
- **Weak**: pons and medulla. Report the gap explicitly and do not pretend to a ranking.

A target subclass with no ATAC coverage must be **named in the output as uncoverable**, never
scored as zero. Zero accessibility and absent data are opposite findings.

### 3.3 Critical constraint: no region-query API for the atlases

Neither the Allen single-nucleus transcriptomic atlas nor the whole-brain chromatin atlas
exposes a REST endpoint that returns a slice for one gene or one genomic window. Both are
bulk-download resources queried locally. The transcriptomic atlas is distributed through S3
with a Python access package. The chromatin atlas is distributed as flat files from a
Washington University server.

Consequence for the agent workflow: stages 1 and 2 can run genuinely over the live web. Stages
3 and 4 cannot. The workable shape is an agent that orchestrates and reasons, calling thin
local helper scripts that slice the cached atlas files and return **aggregated summaries only**.
Raw matrices never enter the context window.

A web-only variant is possible but badly degraded. It would have to read cell-type accessibility
off browser screenshots, which gives no quantitative specificity score and therefore removes the
tool's main contribution.

### 3.4 ENCODE H3K27ac coverage: resolved 2026-10-14

The panel was measured rather than assumed. It was originally sized for X-concordance; that
statistic was dropped (10.3) and the panel now serves the stage 4 "any tissue" check, but the
measurements below still define what the panel is. Queried via the ENCODE portal API, mouse, tissue classification, released.

| | H3K27ac | RNA-seq | Both |
|---|---|---|---|
| Tissue experiments | 91 | 251 | — |
| Distinct tissues, all ages | 25 | 44 | **25** |
| Distinct tissues, adult only | 16 | 35 | **16** |

**Use the adult-only panel of 16 tissues.** Three reasons, all verified.

**Biosamples are matched, not merely co-named.** All 16 adult tissues have an H3K27ac and an
RNA-seq experiment whose biosample summaries agree exactly on strain, sex and age. This is a
genuinely paired panel, which is what concordance needs.

**Everything is mm10.** All 91 H3K27ac tissue experiments are processed on mm10. The build
mixing risk is eliminated for this stage.

**The all-ages set is a trap.** Of the 91 experiments, 65 are embryonic, 17 adult, 9 postnatal.
The extra nine tissues come almost entirely from the developmental time course. Mixing stages
would let an element active only at E11.5 score as a confident *X* enhancer while being useless
in an adult AAV experiment. Report the embryonic data as a secondary annotation, never in the
scored correlation.

**Files verified fetchable.** All 17 adult experiments carry mm10 peaks and signal tracks, and
**all 16 panel tissues have genuine replicated peaks**, not just pseudoreplicated. A fetch test
pulled 47,945 peaks from a 1.2 MB gzipped narrowPeak without incident.

The frozen panel is at `data/encode_panel.tsv`: tissue, category, H3K27ac experiment, peak file
accession and href, peak stringency, matched RNA-seq experiment, biosample summary.

> Note for anyone extending this. ENCODE's `output_type` strings make `"replicated" in s` true
> for `"pseudoreplicated peaks"`. Compare on the first token instead. An early version of the
> check reported four tissues as pseudoreplicated-only because of exactly this.

### 3.4.1 Power, and the one real limitation

| n tissues | abs(rho) needed, p < 0.05 |
|---|---|
| 16, adult panel | 0.50 |
| 25, all ages | 0.40 |

The adult panel splits 5 brain against 11 non-brain: cerebellum, cortical plate, layer of
hippocampus, left cerebral cortex and olfactory bulb, against bone marrow, brown adipose,
gastrocnemius, heart, kidney, liver, placenta, small intestine, spleen, testis and thymus.

The 5-against-11 split means any statistic computed across this panel is dominated by the
brain versus non-brain contrast rather than by fine tissue structure. That was one reason
X-concordance was dropped (10.3). For the "any tissue" check the split does not matter: the
question is only whether an element is acetylated somewhere, and 16 tissues spanning brain,
liver, muscle, gut and immune tissue is a reasonable net.

### 3.5 Genome build

Everything is pinned to **mm10**. The chromatin atlas and ENCODE mouse data are both mm10.
Do not mix in mm39 resources without an explicit liftOver step and a recorded provenance flag.

---

## 4. Pipeline

### Stage 1. Cell type identification

Rank brain cell types by enrichment for gene *X* from the derived per-subclass table
(`data/expression/wmb10xv3_subclass_all.h5`, phase 0b).

Per subclass: mean expression, fraction of cells expressing, and **log2 fold change over the
median subclass**, which is the enrichment figure the ranking uses. A single tau across all
subclasses reports whether the gene is specific at all; below 0.7 the gene is flagged as
broadly expressed.

**A minimum cell count is mandatory before ranking.** Subclasses of 22 and 28 cells topped the
brainwide list for two markers purely on noise during phase 0b validation. The floor is 100
cells, which excludes 17 of 334 populated subclasses. Those are flagged as insufficiently
sampled, never silently dropped, for the same reason the chromatin gaps are reported: absent
data and absent expression are opposite findings. Cerebellar Purkinje cells at 34 nuclei are
the clearest case, a major cell type the protocol recovers poorly rather than a rare one.

The top *k* cell types become the targets, default 3. Any target with no chromatin data is
named explicitly and dropped from steps 2 and 3.

### Stage 2. Locus definition

Resolve gene *X* to mm10 and take the gene body plus a flank, **default 500 kb** each
side. At 100 kb, six of the sixteen benchmark enhancers fall outside the window entirely and
can never be found (10.5); the Allen screens searched ~500 kb around marker genes.

**Gene resolution must be pinned to mm10 and to curated mouse tracks.** MyGene.info and
current Ensembl return GRCm39 by default. For Pvalb that is chr15:78,075,314 against the mm10
answer of chr15:78,191,112, an error of 116 kb. A window centred 116 kb off still returns
cCREs, still returns acetylation peaks and still produces a confident ranked list, so the
failure is silent and total. UCSC `search` against mm10 is the only source used, the non-mouse
`xenoRefGene` track is excluded, and the gene name must match exactly so a paralog cannot be
substituted.

### Stage 3. cCRE selection and selectivity

The chromatin atlas publishes a **shared 500 bp cCRE universe**; each of the 275 subclass BED
files states which of those elements are called in that subclass. Selectivity therefore has a
direct definition and needs no modelling:

```
n_subclasses = how many of 275 subclasses call this element
selectivity  = 1 - n_subclasses / 275
```

Observed range at a typical locus is 2 to 275. An element called in 2 subclasses is a strong
candidate; one called in 275 is a promoter or housekeeping element and is flagged
**UBIQUITOUS** at the 90 percent threshold.

Keep elements called in at least one target cell type. **This is now a recall filter only.**
The binary call set says whether an element is called in a subclass, not how strongly it is
open there, and that distinction decides whether the tool works. See stage 3b.

### Stage 3b. Quantitative accessibility — THE RANKING SIGNAL

Superseded `n_subclasses` as the ranking key on 2026-10-21 after measurement (10.5).

For the window, read signal from the per-subclass bigWigs over HTTP. Never download them:
they exceed 100 GB and are range-queryable.

```
nbins      = window_length // 500
target_sig = mean over target subclasses of values(chrom, ws, we, bins=nbins)
bg_sig     = mean over N background subclasses sampled from the other 272 (N = 40, seeded)
per element:
  tg     = mean(target_sig[bins covering the element])
  bg     = mean(bg_sig[  bins covering the element])
  log2FC = log2((tg + 0.05) / (bg + 0.05))
```

**Rank by `log2FC` descending.** Validated true positives score 1.57 to 4.18, so treat ~1.5
as the floor of interest. `n_subclasses` is retained as a reported column and a minor
tiebreaker, and still drives the **UBIQUITOUS** flag.

One windowed read per subclass, not one per element: 43 reads instead of hundreds. Reading
per element is the obvious performance trap.

### Stage 4. Acetylation check

For each candidate, intersect with the H3K27ac replicated peaks of the 16 matched adult
tissues and record how many tissues have a peak, the strongest signal, and which tissues.

The bar is **any tissue**. This step asks only whether the element is a real regulatory
element somewhere. Measured support runs from 33 percent for the most selective elements to
81 percent for the broadest, so a negative is weak evidence rather than disqualifying; see
10.4. It is reported, never used as a gate, because bulk tissue signal is
dominated by abundant cell types and an element restricted to a rare neuron subtype may be
invisible in every bulk track. An element with zero acetylation support is labelled as such
and still reported.

### Stage 5. Output

Up to *n* candidates, default 10, with coordinates, selectivity, target coverage, acetylation
support, and mm10 sequence fetched on demand from the UCSC endpoint.


## 5. Workflow schematic

```mermaid
flowchart TD
    A["Input: gene X"] --> B["STAGE 1 - LOCAL<br/>snRNA per-subclass table<br/>rank cell types by log2FC over median<br/>min 100 cells, tau flag"]
    B --> B2{"target cell type<br/>has chromatin data?"}
    B2 -- no --> B3["report as uncoverable<br/>63 of 338 subclasses"]
    B2 -- yes --> C

    A --> D["STAGE 2 - LIVE WEB<br/>resolve gene to mm10 via UCSC<br/>gene body +/- 500 kb"]
    D --> C["STAGE 3 - LOCAL<br/>cCREs in window<br/>keep those called in a target<br/>cell type (recall filter only)"]

    C --> Q["STAGE 3b - RANGE-READ<br/>snATAC bigWigs, 275 subclasses<br/>log2FC target vs 40 background<br/><b>THIS RANKS</b>"]
    Q --> E["STAGE 4 - LOCAL<br/>H3K27ac across 16 matched tissues<br/>any tissue counts<br/>reported, never a gate"]

    E --> F["Rank by accessibility log2FC<br/>~1.5 is the floor of interest<br/>n_subclasses = tiebreak + UBIQUITOUS flag"]
    F --> G["STAGE 5 - LIVE WEB<br/>mm10 sequence from UCSC<br/>ranked candidates + FASTA"]

    style B fill:#fce8e6,stroke:#ea4335
    style C fill:#fce8e6,stroke:#ea4335
    style E fill:#fce8e6,stroke:#ea4335
    style Q fill:#e8f0fe,stroke:#4285f4
    style D fill:#e8f0fe,stroke:#4285f4
    style G fill:#e8f0fe,stroke:#4285f4
    style B3 fill:#fef7e0,stroke:#f9ab00
```

Red is the local data layer, blue is live web. The yellow branch is the uncoverable-cell-type
path, which reports rather than scoring zero.


## 6. Token budget

Estimates, not measurements. The dominant lever is whether intermediate data enters the context
window. Helper scripts must return ranked summaries, never matrices.

| Scenario | 1 run | 10 runs |
|---|---|---|
| Disciplined. Summaries only, disk cache for the tissue panel and taxonomy tables | 350k to 500k | 2.5M to 4M |
| Ten genes in one session without isolation | — | 8M and up, plus context pressure |
| Naive. Accessibility matrices placed in context | 3M to 10M and up | not feasible |

Breakdown of a disciplined run. Peak context lands near 35k across roughly 15 tool round trips.
Cumulative input is the sum of context at each call, so most of the total is cached prefix
reads rather than fresh tokens.

| Component | Added to context |
|---|---|
| Workflow instructions and output schema | 8k, cached |
| ENCODE tissue panel discovery | 4k, cacheable to disk after first run |
| H3K27ac region summaries across tissues | 4k |
| Candidate element table | 2k |
| Cell type ranking, top 30 | 2k |
| Accessibility scores, candidates by top types | 4k |
| Output and reasoning | 15k to 25k |

Batch runs should fan out **one subagent per gene**. Per-gene intermediates stay isolated and
the parent sees only final tables. Marginal cost per gene then falls to roughly 250k to 350k
because the tissue panel, atlas metadata, and taxonomy tables are shared on disk.

### 6.1 Build cost, and why the recommendation changed

Writing code costs tokens once. Running code costs none. The comparison is therefore a
breakeven, not a ranking.

| Phase | Shared by both architectures | Est. build cost |
|---|---|---|
| 0, data layer and helper scripts | yes | 1.5M to 3M |
| 1, acetylation and ENCODE client | no | 1M to 2M |
| 2, atlas scoring | no | 1M to 2M |
| 3, outputs and three heatmaps | no | 1M to 2M |
| 4, benchmark harness | no | 0.5M to 1M |

Schema discovery against real files dominates phase 0. Plotting dominates phase 3, because the
render, inspect, adjust loop is unavoidable.

| | Build, incremental | Per run | Breakeven |
|---|---|---|---|
| Agent workflow | approx 0.5M on top of phase 0 | 350k to 500k | — |
| Coded pipeline | 3.5M to 7M on top of phase 0 | near zero, plus 20k to 50k to read output | **10 to 20 genes** |

**The breakeven is misleading in this tool's favour, and here is why.** Section 10 lists tau
thresholds and composite weights as open items to be fit empirically against the benchmark set
in phase 2. Fitting means re-running the whole benchmark set many times. A ten-gene benchmark
pass costs roughly 4M tokens under the agent workflow and is free under a coded pipeline. Two
or three tuning passes exceed the entire build cost of the coded version.

**Recommendation.** Write stages 1 through 6 as deterministic code and keep an agent as the
interface layer that selects parameters, interprets the ranked output, and writes the run
report. The helper scripts from phase 0 are required either way, so the incremental cost over
a pure agent workflow is smaller than the table suggests, and reruns become free. This also
makes the tool reproducible, which a conversational workflow is not.

---

## 7. Interfaces and deployment

### 7.1 Where the agent lives

A **project skill in this repository**, at `.claude/skills/ccre-finder/SKILL.md`, wrapping a
standalone Python CLI in `src/`. The agent is a Claude Code session running in the project
directory. Nothing is hosted, nothing needs an API key, and the workflow knowledge is version
controlled alongside the code it drives.

```
ccre-enhancer-tool/
  .claude/skills/ccre-finder/SKILL.md     agent instructions, judgment rules
  src/ccre_find/                          the pipeline, importable and CLI-exposed
  data/                                   3 to 5 GB local layer, gitignored
  runs/<gene>_<nucleus>_<date>/           per-run outputs
  benchmarks/hall_of_fame.tsv             positive control set
  SPEC.md
```

Alternatives considered. A standalone CLI with no skill loses the encoded judgment and makes
every session re-derive the same decisions. An Agent SDK program adds API key handling and cost
accounting for no gain at this scale. An MCP server is the right upgrade **if** the tool ever
needs to be callable from outside Claude Code, and the CLI boundary below is designed so that
wrapping it as MCP later is mechanical.

### 7.2 Agent to pipeline: the CLI contract

Every subcommand prints a **bounded JSON summary to stdout** and writes bulk output to the run
directory. This is the rule that keeps per-run token cost in the range given in section 6. The
agent never receives a matrix.

| Subcommand | Returns on stdout | Cost |
|---|---|---|
| `locus --gene X` | coordinates, window, promoter zone | free |
| `celltypes --gene X` | ranked cell types, log2FC, tau, low-sampling and uncoverable flags | local |
| `acetyl --run DIR` | per candidate: tissues with a peak, strongest signal, which tissues | local |
| `ccres --run DIR` | cCREs in window, n_subclasses of 275, selectivity, target coverage | local |
| `score --run DIR --delivery systemic` | re-ranked top 10 only | **free and instant** |
| `render --run DIR` | paths to three figures and the UCSC session | local |
| `benchmark --set hall_of_fame` | recall at 10, median rank | reuses cached runs |
| `run --gene X --nucleus Y` | all of the above in sequence | one shot |

`score` is deliberately separate from everything upstream. Threshold and weight tuning touches
only this subcommand, so a full benchmark re-rank is instant and costs nothing. This is what
makes the threshold-fitting work in section 11 tractable.

Flags: `--format json|tsv|human`, `--full` to divert everything to disk, `--max-candidates N`.

### 7.3 Human to agent

```
/ccre-finder Pvalb in primary visual cortex, systemic delivery
```

Or plain language in a session where the skill is loaded. The skill resolves loose phrasing to
parameters, runs the pipeline, and reports.

### 7.4 What the agent contributes beyond running the CLI

If the answer were only "execute these seven commands," the skill would be a shell script. The
judgment it encodes:

- Resolving a loose request to a gene, a CCF structure, and a taxonomy level.
- Widening the window and re-running when the first pass nominates nothing.
- Reading the ubiquity flag and pivoting to nucleus-restricted scoring instead of returning
  brainwide candidates that will never be specific.
- Noticing when every candidate at a locus is either ubiquitous or unsupported, and saying so
  rather than ranking ten weak elements.
- **Deciding to report no viable candidate** rather than returning the ten least bad. This is
  the single most important behaviour and the hardest to encode as a threshold.
- Writing the run report, including what was assumed and what was not verified.

### 7.5 Run directory contract

```
runs/Pvalb_VISp_20261014/
  candidates.tsv        ranked table, all scores
  candidates.fa         mm10 sequence, core plus 50 bp flanks
  candidates.bed        for the browser
  trimmed.fa            cores at or under 600 bp where defensible
  fig_expression.png    gene X across cell types
  fig_accessibility.png candidates across cell types
  fig_acetylation.png   candidates across tissues
  ucsc_session.txt      session URL
  run_report.md         agent-written prose
  provenance.json       data versions, parameters, timestamps
```

---

## 8. Validation

### 8.1 Positive control retrieval

The primary success criterion. Take published, in vivo validated enhancer AAVs, use each one's
anchor gene as input, and measure whether the known element is recovered.

**Metric:** recall at 10, plus median rank of the known element.

**Assembled and run, 2026-10-21. Results in 10.5.** 18 mouse enhancers with mm10 coordinates
from Table S1 of PMC11463465, frozen at `data/benchmark/allen_mouse_enhancers.tsv`; harness at
`scripts/benchmark.py`. Current figures: validated cell type in the top 5 for 14/16, enhancer
in-window 15/16, median rank 3, 8/11 recovered in the top ten.

~~Benchmark set drawn from the Allen Genetic Tools Atlas... **Exact
identifiers must be verified against the Genetic Tools Atlas during build rather than taken
from this document.**

### 8.2 Negative controls

- Random registry cCREs within the same window should rank below nominated candidates.
- Housekeeping gene loci should trigger the low-tau flag, and their locus elements should be
  called in most of the 275 subclasses rather than few.

### 8.3 Calibration expectation

Published screens that selected on cell-type-specific accessibility report roughly a 30 percent
in vivo hit rate. The tool should not imply better. The output is a testing queue, and the
report should state the expected hit rate explicitly.

---

## 9. Known risks

| Risk | Severity | Mitigation |
|---|---|---|
| Bulk acetylation misses rare-subtype elements | high | "any tissue" bar, reported and never a gate; zero-support elements still listed |
| Proximity does not establish regulatory linkage | high | the window is an assumption; unverified linkage stated in the report |
| Locus may genuinely contain no selective element | medium | tool permitted to return zero candidates with reasons |
| Promoter and housekeeping elements look accessible everywhere | medium | flagged UBIQUITOUS at 90 percent of subclasses; selectivity ranking demotes them |
| Top cell types are often near-duplicates | medium | rank on selectivity across all 275 subclasses, not on target coverage |
| Target cell type has no chromatin data | medium | 63 of 338 subclasses; named as uncoverable, never scored zero |
| Subclasses with few cells give noisy means | medium | 100-cell floor; 17 subclasses excluded and flagged |
| mm39 coordinates substituted for mm10 | high | silent 116 kb error; UCSC mm10 only, curated tracks, exact name match |
| Local data layer size | low | 2.4 GB steady state; bigWigs stay remote and range-queried |

---

## 10. Build phases

| Phase | Deliverable | Gate |
|---|---|---|
| 0a | **Done, 2026-10-14.** No precomputed snRNA means exist; derivation path, costs and join constraints established (3.2). ENCODE H3K27ac panel measured and fixed at 16 matched adult tissues, all mm10, files fetch-verified (3.4). | — |
| 0b | **Done, 2026-10-16.** All 13 regions derived in 2.6 h: 2,349,544 nuclei read, 2,341,350 mapped to a subclass, 11.79 billion nonzeros, 334 of 338 subclasses populated. Output `data/expression/wmb10xv3_subclass_all.h5`, 58 MB. Validation 16/17 (see 10.1). | Marker validation passed |
| 0c | **Done, 2026-10-15.** Subclass mapping built: 275/275 exact, no curation needed. 63 uncovered subclasses enumerated and their regional concentration measured (3.2.2, 3.2.3). Frozen at `data/subclass_mapping.tsv`. | — |
| 0 | **Done, 2026-10-16.** 275 cCRE BEDs (1.06 GB) consolidated into a 22.1M-interval index; remote bigWig reader via pybigtools; mm10 gene and sequence resolution via UCSC REST. End-to-end smoke test on Pvalb: **15.6 s**. See 10.2. | **PASS**, 15.6 s against a 30 s gate |
| 1 | **Done, 2026-10-16.** Pipeline implemented end to end as stages 1-5, `scripts/run_pipeline.py`, 5.0 s per gene. Reordered to cell-type-first and X-concordance dropped mid-phase; see 10.3. | Runs; benchmark gate still open |
| 2 | Benchmark set from the Allen catalogue; tune the selectivity and acetylation weighting against it. | Known elements recovered in the top 10 |
| 3 | Stages 5 and 6, outputs, heatmaps, UCSC session. | Full run on one gene end to end |
| 4 | Benchmark suite. | Recall at 10 reported across the positive control set |

### 10.1 Phase 0b validation result, 2026-10-16

Two tiers, because the obvious test is wrong on its own terms. Allen names a subclass after a
marker that distinguishes it **within** its class or region, not brainwide, so "is the subclass
named after gene X the top expressor of X" is not a correctness criterion.

| Tier | Criterion | Result |
|---|---|---|
| Strict, near-exclusive markers | must rank #1 | **10 / 10** |
| Loose, multi-population markers | named subclass in top 5 | 6 / 7 |

The strict tier is the real evidence, and it passed cleanly with large margins: microglia
separate by 8 log2 units, endothelium by 7.

The single loose miss is Pvalb, where the cortical `Pvalb Gaba` subclass ranks 8th. The seven
above it are cerebellar molecular layer interneurons, Purkinje-layer interneurons, cochlear and
vestibular nuclei, and the reticular thalamic nucleus. Every one is a textbook
parvalbumin-rich population. The data is correct and the expectation was wrong.

Two expectations were only repaired by the cell-count floor. Before it, 22-cell and 28-cell
subclasses topped Th and Lamp5; after it, the correct subclasses rank first. That is what
promoted the floor from a nicety to a requirement in stage 3.

### 10.2 Phase 0 data layer, closed 2026-10-16

End-to-end smoke test on Pvalb, `scripts/smoke_test.py`:

| Step | Time |
|---|---|
| Resolve gene to mm10, chr15:78,191,111-78,204,237 | 2.1 s |
| Rank 317 usable subclasses by expression, tau 0.912 | 0.03 s |
| Load the 22.1M-interval cCRE index | 0.25 s |
| Query the 213 kb window: 2,660 calls, 101 distinct elements | 0.01 s |
| Remote signal, 7 bigWigs in parallel | 12.8 s |
| Fetch 400 bp of sequence | 0.4 s |
| **Total** | **15.6 s** |

Remote signal dominates and is the only step worth optimising later. Everything local is
effectively free once the index is loaded.

Three dependencies were removed rather than built:

- **The 800 MB genome download.** UCSC's sequence endpoint returns a region in 0.4 s, and the
  deliverable is at most ten elements of a few hundred bp.
- **The ENCODE SCREEN registry.** The union of the 275 CATlas subclass BEDs is a larger and
  more relevant registry for a brain tool, and it is already on disk.
- **pyBigWig**, which has no Windows build. `pybigtools` is a single wheel with no
  dependencies and reads the remote tracks directly.

The smoke test also exercised the uncovered-subclass path for real: one of Pvalb's top eight
subclasses, `292 MV Nkx6-1 Gly-Gaba`, has no chromatin data, and it was named in the output
rather than silently dropped.

### 10.3 Why X-concordance was dropped, 2026-10-16

The earlier design scored each element by the Spearman correlation between its H3K27ac signal
across the 16 tissues and gene *X*'s expression in those same tissues. The reasoning was that
a 200 kb window contains other genes' enhancers, and concordance would tell them apart.
Implemented and measured, it failed on two independent grounds.

**It is degenerate at the support levels that actually occur.** Most elements carry a peak in
only one or two of sixteen tissues, so the vector is fourteen or fifteen tied zeros. The
correlation is then decided by *which* tissue holds the peak, not by any relationship. On the
Pvalb locus, 33 elements at breadth 1 produced only 7 distinct values. Requiring four or more
tissues makes the statistic valid but excludes exactly the cell-type-restricted elements the
tool exists to find, because bulk tissue dilutes them below the peak-calling threshold.

**It answers the wrong question.** Concordance measures agreement with a *bulk tissue* profile
while the thing being selected for is a *cell type*. Parvalbumin is the clean demonstration:
its top tissue is skeletal muscle at 3,658 TPM against 629 in cerebellum, a brain-to-periphery
ratio of 0.43. Concordance for Pvalb therefore ranks muscle enhancers highest. The statistic
was working correctly and the answer was useless.

What replaced it is simpler and measured directly rather than inferred: the number of the 275
subclasses that call an element. That is a cell type property, it needs no correlation, and it
is available from data already on disk.

Retained from the attempt: the 16-tissue H3K27ac panel, now used as a plain "any tissue"
check, and the tissue TPM table, now used to tell the user what else expresses their gene.

### 10.4 Acetylation support is anti-correlated with selectivity, 2026-10-16

Measured across five genes, binning each locus's candidate elements by how many of the 275
subclasses call them, and asking what fraction have an H3K27ac peak in any of the 16 tissues.

| Gene | selective, <20 subclasses | mid, 20-100 | broad, >100 |
|---|---|---|---|
| Pvalb | 67% | 75% | 78% |
| Sst | 20% | 45% | 83% |
| Gad1 | 25% | 83% | 100% |
| Vip | **0%** | **0%** | 60% |
| Snap25 | 38% | 69% | 80% |
| **pooled** | **33%** (17/52) | **62%** (38/61) | **81%** (30/37) |

The gradient is monotonic in every gene. **The more cell-type-selective an element is, the
less likely bulk tissue acetylation supports it.** This is the expected consequence of bulk
dilution: an element restricted to Sst or Vip interneurons, a few percent of cortical cells,
contributes almost nothing to a whole-tissue H3K27ac track. Vip is the extreme case, where
none of its twelve selective or mid-range elements has any acetylation peak at all.

**Consequence for stage 4.** Using acetylation as a filter would preferentially delete the
best candidates. It is reported and never gates, and an element with zero support is listed
with that stated rather than removed. The step answers "is there independent evidence this is
a real regulatory element", and a negative answer is weak evidence, not disqualifying.

This also means the step is most informative in the other direction. An element called in
most of the 275 subclasses *and* acetylated in most tissues is almost certainly a promoter or
housekeeping element, and that combination is a reliable way to recognise one.

### 10.5 Benchmark against validated Allen enhancer AAVs, 2026-10-21

The first real external test, and the one that changed the ranking signal.

**Ground truth.** Table S1 of the striatal enhancer-AAV paper (PMC11463465) gives 18 mouse
enhancers with mm10 coordinates, each validated in vivo and distributed via Addgene, each
with a target cell type and a proximal gene. Frozen at
`data/benchmark/allen_mouse_enhancers.tsv`. Their mouse enhancers were selected from the
same CATlas atlas this tool indexes, so they are certainly present in the data: any failure
to retrieve them is the pipeline's, not the atlas's.

Fetch the supplement from Europe PMC, not PMC directly, which serves an HTML interstitial:

```
https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11463465/supplementaryFiles
```

**Result, and why the window changed.** At the original 100 kb flank, six of sixteen
enhancers fell outside the search entirely. The Allen screens searched ~500 kb around marker
genes; adopting that took in-window coverage from 10/16 to 15/16.

| Metric | 100 kb window | 500 kb window |
|---|---|---|
| Validated cell type in top 5 | 14/16 | 14/16 |
| Enhancer inside the window | 10/16 | 15/16 |
| Recovered as a candidate at all | 8/16 | 13/16 |
| Recovered in the top 10 | 3/16 | 0/16 |
| Median rank when recovered | 14 | 33 |

Widening found them and buried them. **Step 1 was never the problem**: the validated cell
type lands in the top 5 for 14 of 16. The ranking was.

**The fix.** Binary selectivity says only "called in this subclass or not", and the validated
enhancers are selective by that measure, but so are dozens of others at the same locus.
Ranking instead on target-versus-background accessibility, on identical candidate pools:

| Ranking signal | Median rank of the true enhancer | Recovered in top 10 |
|---|---|---|
| Binary cCRE selectivity | 29 | 0 / 11 |
| **Quantitative accessibility log2FC** | **3** | **8 / 11** |

Per-enhancer reference at 500 kb, 5 target cell types, 40 background subclasses:

```
AiE0600m Nos1    rank 1   log2FC 3.86     AiE0779m Slc35d3 rank 1   3.05
AiE0780m Pdyn    rank 7   log2FC 1.67     AiE0785m Adora2a rank 27  2.74
AiE0782m Drd1    rank 3   log2FC 3.51     AiE0743m Tacr3   rank 2   2.13
AiE0784m Adora2a rank 25  log2FC 2.81     AiE0868m Tacr1   rank 6   2.03
AiE0869m Tacr1   rank 18  log2FC 1.57     AiE0873m Slc5a7  rank 1   3.50
AiE1404m Chodl   rank 1   log2FC 4.18
```

Known step-1 failures rather than ranking failures: AiE0603m (Pou3f1) and AiE0769m (Pnp)
rank their validated cell type 14th and 27th, so the wrong cell types are targeted and no
matching element exists. AiE1426m (Nxph2) lies outside even a 500 kb window.

**Caveat on scope.** These 18 enhancers come from one striatal paper and skew toward striatal
and interneuron targets. A pipeline that hits these numbers is validated on that slice, not
brainwide.

### 10.6 Independent check against the Allen Institute's own ranker

PeakRankR (AllenInstitute/PeakRankR, MIT) ranks peaks for exactly this purpose. Its
`rank_by_specificity` was vendored unmodified into `vendor/pypeakranker/` and run on our 136
Glp1r candidates. Only `rank.py` and `_utils.py` are needed; they import nothing but numpy
and pandas. The rest of the package requires pyBigWig, which has no Windows build.

| Spearman agreement, 136 candidates | 0.981 |
|---|---|
| Shared in the top ten | 8 / 10 |
| Top two | identical |

The two formulas differ in three ways and it barely changes the order: they include the
target columns in the background mean, use a raw ratio rather than log2, and min-max
normalise across the candidate set.

**What this means.** Our ranking is a reproduction of their *specificity* component, arrived
at independently. It is not a new signal. Their full composite additionally weights
**sensitivity** (how few groups share the peak, which is our `n_subclasses`) and
**magnitude** (absolute signal), as a weighted sum of all three min-max normalised. That
composite lives in the R package, which needs R and bedtools, neither installed here.

Adopting the three-term composite is the clearest remaining improvement, and it reconciles
two signals this spec previously treated as rivals: v0.2 ranked on sensitivity alone, v0.3
ranks on specificity alone, and Allen sums both plus magnitude.

---

## 11. Open items

- Which Hi-C or TAD resource to use for window clipping, if any. The flank is a flat 500 kb,
  taken from the Allen screens rather than derived from contact data, and the report says so.
- What to do when the top-ranked cell type is one of the 63 with no chromatin data. Current
  behaviour names it and continues with the next covered type. Needs a decision on whether to
  substitute silently, stop, or widen.
- Whether selectivity should be weighted by how closely related the calling subclasses are. An
  element called in 5 subclasses that are all cerebellar interneurons is more useful than one
  called in 5 unrelated types, and the taxonomy makes that computable.
- Whether acetylation support should be weighted at all, given a candidate whose only evidence
  is skeletal muscle is weaker for a brain vector than one supported in cortex. Currently all
  tissues count equally, per the "any tissue" rule.
- ~~The positive-control benchmark set still needs assembling.~~ **Done 2026-10-21; see 10.5.**
- **Adopt PeakRankR's three-term composite** (specificity + sensitivity + magnitude) in place
  of specificity alone, and re-run the benchmark to see whether median rank improves on 3.
  This is the clearest remaining improvement; see 10.6.
- Background composition for the log2FC denominator. 40 random subclasses is arbitrary;
  abundance-matched sampling, or all 272, may sharpen the contrast. Measure against 10.5.
- ATAC track depth is unscreened. The 100-cell floor applies to the RNA side only, so a target
  cell type can pass it and still have a thin accessibility track. Tracks are depth-normalised
  (verified: mean coverage 0.066-0.082 across a 660-fold range in track size), so the risk is
  variance rather than bias, but a shallow track can still produce an extreme log2FC from very
  little evidence.
