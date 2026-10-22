// Build the Glp1r enhancer-candidate deck from pre-rendered PNG figures.
//   node scripts/build_deck.js
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");

const FIG = "data/deck/figures";
const OUT = "data/deck/Glp1r_enhancer_candidates.pptx";

const THEME = {
  name: "Enhancer Discovery",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "11161F", lt1: "FFFFFF",
    dk2: "1E2761", lt2: "F2F5FA",
    accent1: "2A78D6", accent2: "EB6834", accent3: "D03B3B",
    accent4: "1BAF7A", accent5: "6250D6", accent6: "898781",
    hlink: "2A78D6", folHlink: "6250D6",
  },
};

// PNG header: width/height are big-endian uint32 at bytes 16..24
function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) };
}

// fit an image inside a box, preserving aspect, centred
function fit(file, bx, by, bw, bh) {
  const { w, h } = pngSize(file);
  const s = Math.min(bw / w, bh / h);
  const iw = w * s, ih = h * s;
  return { x: bx + (bw - iw) / 2, y: by + (bh - ih) / 2, w: iw, h: ih };
}

const SLIDES = [
  {
    fig: "fig1_pipeline.png",
    title: "How the pipeline works",
    kicker: "Gene in, ranked ~500 bp mm10 elements out",
    notes:
      "Cell-type-first design. RNA picks the target cell type; snATAC does all the ranking; " +
      "bulk H3K27ac is annotation only and never affects the order.\n\n" +
      "CAVEAT: the 500 kb window is taken from the Allen screens, not derived from contact data. " +
      "Proximity does not establish that an element regulates this gene.\n\n" +
      "CAVEAT: gene coordinates are pinned to mm10 via UCSC curated tracks. MyGene and current " +
      "Ensembl return GRCm39, which for Pvalb is 116 kb off and fails silently.",
  },
  {
    fig: "fig2_expression.png",
    title: "Glp1r is sharply restricted, and septum is only its second home",
    kicker: "snRNA, Allen ABC atlas, 275 subclasses with chromatin data",
    notes:
      "tau = 0.94, so Glp1r is one of the more cell-type-restricted genes in the atlas.\n\n" +
      "CAVEAT, important: the two highest-expressing subclasses for Glp1r are RO-RPA Pkd2l1 Gaba " +
      "and GRN-IRN-MDRNd Ikzf1 Gly-Gaba, and NEITHER has chromatin data. They were skipped. " +
      "This is the hindbrain coverage gap: 47% of medulla subclasses are missing from the atlas, " +
      "and it lands exactly where GLP-1R biology lives.\n\n" +
      "The pipeline therefore targeted ranks 2, 4 and 5: lateral septum, a pontine glutamatergic " +
      "type, and DMH-LHA. NTS Dbh Glut sits at rank 7 and was NOT targeted.\n\n" +
      "CAVEAT: subclasses under 100 nuclei are excluded as insufficiently sampled; 17 of 334 fall out.",
  },
  {
    fig: "fig3_atac.png",
    title: "The top candidates are open in septum and almost nowhere else",
    kicker: "snATAC coverage, top 15 and bottom 15 cCREs by log2FC",
    notes:
      "Same column order as the expression slide, so the two heatmaps are directly comparable.\n\n" +
      "The contrast between the top and bottom blocks is the whole argument for ranking on " +
      "quantitative accessibility rather than binary cCRE calls. Binary selectivity put the " +
      "validated Allen enhancers at median rank 29 and never in the top 10; this signal puts " +
      "them at median rank 3 with 8 of 11 in the top 10.\n\n" +
      "CAVEAT: accessibility is permissive, not activity. An open element may still not drive " +
      "expression. Expect roughly 30% in vivo success for well-chosen candidates.",
  },
  {
    fig: "fig4_concordance.png",
    title: "Our ranking reproduces the Allen Institute's, independently",
    kicker: "PeakRankR rank_by_specificity, their code, run on our candidates",
    notes:
      "This is the Allen Institute's own ranking function (AllenInstitute/PeakRankR, " +
      "python-package branch), vendored unmodified and run on our 136 Glp1r candidates. " +
      "Only rank.py and _utils.py are needed; they depend on numpy and pandas alone.\n\n" +
      "Spearman 0.981 across all 136, 8 of 10 shared in the top ten, identical top two. The two " +
      "formulas differ in three ways (they include the target in the background mean, use a raw " +
      "ratio not log2, and min-max normalise) and it barely changes the order.\n\n" +
      "CAVEAT: this is only ONE of PeakRankR's three components. Their full composite adds " +
      "sensitivity and magnitude, and lives in the R package, which needs R and bedtools; " +
      "neither is installed here. So our ranking equals their specificity term, not their " +
      "composite. Adopting the full composite is the obvious next improvement.",
  },
  {
    fig: "fig5_browser.png",
    title: "Where the acetylation evidence comes from",
    kicker: "snATAC by subclass and ENCODE H3K27ac fold-change signal",
    notes:
      "The acetylation column in the candidate table counts how many of 16 matched adult mouse " +
      "tissues have an H3K27ac replicated peak at the element. For CAND1 and CAND2 that count is " +
      "1, and the tissue is layer of hippocampus.\n\n" +
      "CAVEAT: acetylation is reported and never gates the ranking, deliberately. Measured across " +
      "five genes, support is ANTI-correlated with selectivity: 33% for the most selective " +
      "elements versus 81% for the broadest. For Vip, none of its 12 selective elements has a " +
      "peak in any tissue. Filtering on acetylation would delete the best candidates.\n\n" +
      "It is most useful inverted: broadly called AND broadly acetylated means promoter.",
  },
  {
    fig: "fig6_panels.png",
    title: "Both candidates track Glp1r across septum, and stop at its border",
    kicker: "Left: lateral septum subclasses. Right: peak signal by taxonomy class",
    notes:
      "Left panel pairs each candidate's log2FC with Glp1r expression in the same subclass. " +
      "Right panel asks where else in the brain either candidate is open at all.\n\n" +
      "Across all 92 brainstem subclasses (midbrain, pons, medulla) there is exactly ONE cCRE " +
      "call between the two candidates, and peak signal never exceeds 0.21 against 2.93 in " +
      "septum. Hypothalamic classes are similarly quiet.\n\n" +
      "CAVEAT: the CNU-HYa GABA class reaches 0.65, roughly 15x the brainwide median. Call that " +
      "weak preoptic leakage rather than clean silence.\n\n" +
      "CAVEAT, circularity: LSX Prdm12 Zeb2 was one of the three targeted cell types, so a high " +
      "score there is partly built in. The informative part is the gradient across the five " +
      "OTHER lateral septum subclasses, which were never targeted.",
  },
];

async function main() {
  const pres = new pptxgen();
  pres.layout = "LAYOUT_WIDE";            // 13.3 x 7.5 in
  pres.theme = { headFontFace: THEME.headFontFace,
                 bodyFontFace: THEME.bodyFontFace };
  pres.author = "ccre-enhancer-tool";
  pres.title = "Glp1r enhancer candidates";

  pres.defineSlideMaster({
    title: "TITLE_DARK",
    background: { color: THEME.colors.dk2 },
    objects: [
      { placeholder: { options: { name: "title", type: "title",
          x: 0.9, y: 2.3, w: 11.5, h: 1.5, fontSize: 40, bold: true,
          color: "FFFFFF", align: "left" }, text: " " } },
      { placeholder: { options: { name: "body", type: "body",
          x: 0.9, y: 3.9, w: 11.5, h: 2.2, fontSize: 15,
          color: THEME.colors.lt2, align: "left" }, text: " " } },
    ],
  });

  pres.defineSlideMaster({
    title: "FIGURE",
    background: { color: THEME.colors.lt1 },
    objects: [
      { placeholder: { options: { name: "title", type: "title",
          x: 0.45, y: 0.26, w: 12.4, h: 0.52, fontSize: 24, bold: true,
          color: THEME.colors.dk2, align: "left", margin: 0 }, text: " " } },
      { placeholder: { options: { name: "body", type: "body",
          x: 0.47, y: 0.78, w: 12.4, h: 0.34, fontSize: 12,
          color: THEME.colors.accent6, align: "left", margin: 0 }, text: " " } },
    ],
    slideNumber: { x: 12.7, y: 7.05, fontSize: 10,
                   color: THEME.colors.accent6 },
  });

  // ---- title slide -----------------------------------------------------
  pres.addSection({ title: "Overview" });
  const s0 = pres.addSlide({ masterName: "TITLE_DARK",
                             sectionTitle: "Overview" });
  s0.addText([
    { text: "Enhancer candidates for ", options: { color: "FFFFFF" } },
    { text: "Glp1r", options: { color: THEME.colors.accent2, italic: true } },
  ], { placeholder: "title" });
  s0.addText(
    "Cell-type-selective cCREs from paired snRNA and snATAC, mouse mm10\n" +
    "Target: lateral septum  |  136 candidates screened  |  2 taken forward",
    { placeholder: "body" });
  s0.addText("chr17:30,866,078-30,867,086   |   log2FC 3.29 and 3.06",
    { x: 0.9, y: 6.2, w: 11.5, h: 0.4, fontSize: 13, isTextBox: true,
      color: THEME.colors.accent1, fontFace: "Consolas" });
  s0.addNotes(
    "Deck covers the pipeline, the Glp1r cell-type profile, the accessibility evidence, " +
    "an independent check against the Allen Institute's own ranker, and where the two " +
    "chosen elements are and are not open.\n\n" +
    "HEADLINE CAVEAT: nothing here is validated in vivo. The benchmark that calibrated this " +
    "ranking was 18 striatal and interneuron enhancers, not hypothalamic or brainstem ones.\n\n" +
    "BETA CELLS: GLP-1R is a major beta-cell gene, and we have NO data on whether these " +
    "elements are active in pancreas. ENCODE has one mouse pancreas experiment, RNA-seq, with " +
    "no chromatin data and no islet samples. For systemic delivery that off-target is unchecked.");

  // ---- figure slides ---------------------------------------------------
  pres.addSection({ title: "Results" });
  for (const sl of SLIDES) {
    const file = path.join(FIG, sl.fig);
    if (!fs.existsSync(file)) { console.warn(`skip missing ${sl.fig}`); continue; }
    const s = pres.addSlide({ masterName: "FIGURE", sectionTitle: "Results" });
    s.addText(sl.title, { placeholder: "title" });
    s.addText(sl.kicker, { placeholder: "body" });
    const box = fit(file, 0.45, 1.22, 12.4, 5.65);
    s.addImage({ path: file, ...box });
    s.addNotes(sl.notes);
  }

  await pres.writeFile({ fileName: OUT });
  console.log("wrote", OUT);
}

main().catch((e) => { console.error(e); process.exit(1); });
