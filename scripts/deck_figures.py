"""Render every figure for the Glp1r slide deck as PNG."""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

sys.path.insert(0, "src")
sys.path.insert(0, "scripts")
import deck_style as S                                   # noqa: E402

DATA = "data/deck/glp1r_data.npz"
META = "data/deck/glp1r_meta.json"
RANKED = "data/benchmark/peakrankr_ranked.tsv"
BWJSON = "data/deck/encode_h3k27ac_bigwigs.json"
FIG = "data/deck/figures"

# the two elements we are going with
CAND1 = (30866587, 30867086)
CAND2 = (30866078, 30866577)


def load():
    z = np.load(DATA, allow_pickle=False)
    d = {k: z[k] for k in z.files}
    d["subclasses"] = [str(x) for x in d["subclasses"]]
    d["classes"] = [str(x) for x in d["classes"]]
    d["markers"] = [str(x) for x in d["markers"]]
    d["targets"] = [str(x) for x in d["targets"]]
    d["chrom"] = str(d["chrom"])
    return d


def class_order(d):
    """Column order: by taxonomy class, then subclass. Returns idx + blocks."""
    idx = sorted(range(len(d["subclasses"])),
                 key=lambda i: (d["classes"][i], d["subclasses"][i]))
    blocks, start = [], 0
    for p in range(1, len(idx) + 1):
        if p == len(idx) or d["classes"][idx[p]] != d["classes"][idx[start]]:
            blocks.append((d["classes"][idx[start]], start, p))
            start = p
    return idx, blocks


def class_bands(ax, blocks, y, h, fontsize=4.5, label_min=4):
    """Hairline separators + sparse class labels under a heatmap."""
    for name, a, b in blocks:
        ax.plot([b, b], [y, y + h], color=S.AXIS, lw=0.4, clip_on=False)
        if b - a >= label_min:
            ax.text((a + b) / 2, y + h, name.split(None, 1)[-1][:14],
                    rotation=90, va="bottom", ha="center",
                    fontsize=fontsize, color=S.MUTED)


# --------------------------------------------------------------------------
def fig1_pipeline():
    fig, ax = plt.subplots(figsize=(13, 6.6))
    ax.set_xlim(0, 100); ax.set_ylim(0, 56); ax.axis("off")

    LOC, REM, OUTC = "#eef4fd", "#fdf2ec", "#f3f1fb"

    def box(x, y, w, h, num, title, body, fc, ec, badge=None):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.55",
                                    fc=fc, ec=ec, lw=1.5))
        ax.text(x + 2.0, y + h - 2.6, num, ha="left", va="top",
                fontsize=15, color=ec, fontweight="bold")
        ax.text(x + 6.2, y + h - 3.0, title, ha="left", va="top",
                fontsize=10.5, color=S.INK, fontweight="bold")
        if badge:
            bx = x + w - 11.5
            ax.add_patch(FancyBboxPatch((bx, y + h - 4.2), 9.6, 3.0,
                                        boxstyle="round,pad=0.25",
                                        fc=S.CRITICAL, ec="none"))
            ax.text(bx + 4.8, y + h - 2.7, badge, ha="center", va="center",
                    fontsize=7.2, color="#ffffff", fontweight="bold")
        ax.text(x + w / 2, y + h - 6.6, body, ha="center", va="top",
                fontsize=8.0, color=S.INK2, linespacing=1.55)

    def arrow(pts):
        for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
            last = (x2, y2) == pts[-1]
            ax.add_patch(FancyArrowPatch(
                (x1, y1), (x2, y2),
                arrowstyle="-|>" if last else "-", mutation_scale=13,
                color=S.MUTED, lw=1.3, shrinkA=0, shrinkB=2 if last else 0))

    ax.text(0, 53.5, "Gene-anchored cCRE candidate finder",
            fontsize=14, fontweight="bold", color=S.INK)
    ax.text(0, 50.2, "input: a mouse gene symbol        output: ranked "
            "~500 bp mm10 elements for AAV testing",
            fontsize=8.6, color=S.INK2)

    W, H = 28, 16
    X = [1, 35.5, 70]
    Y1, Y2 = 29, 6

    box(X[0], Y1, W, H, "1", "Cell type",
        "snRNA, Allen ABC atlas\n2.34M nuclei / 334 subclasses\n"
        "rank by log2 FC over median\nmin 100 cells; tau flag",
        LOC, S.SERIES[0])
    box(X[1], Y1, W, H, "2", "Locus",
        "UCSC mm10, curated tracks\ngene body +/- 500 kb\n"
        "mm39 would be 116 kb off\nand fail silently",
        REM, S.SERIES[1])
    box(X[2], Y1, W, H, "3", "Elements",
        "CATlas shared 500 bp universe\n22.1M calls / 275 subclasses\n"
        "keep those called in\na target cell type",
        LOC, S.SERIES[0])

    box(X[0], Y2, W, H, "4", "Quantify",
        "snATAC bigWigs, range-read\ntarget vs 40 background\n"
        "log2FC = log2(tg+.05 / bg+.05)\none read per subclass",
        LOC, S.SERIES[0], badge="RANKS")
    box(X[1], Y2, W, H, "5", "Acetylation",
        "ENCODE H3K27ac\n16 matched adult tissues\n"
        "ANY tissue counts\nreported, never gates",
        REM, S.SERIES[1])
    box(X[2], Y2, W, H, "6", "Output",
        "ranked candidates\n+ mm10 FASTA from UCSC\n"
        "flags: ubiquitous,\nno acetylation support",
        OUTC, S.SERIES[6])

    mid1, mid2 = Y1 + H / 2, Y2 + H / 2
    arrow([(X[0] + W, mid1), (X[1], mid1)])
    arrow([(X[1] + W, mid1), (X[2], mid1)])
    arrow([(X[0] + W, mid2), (X[1], mid2)])
    arrow([(X[1] + W, mid2), (X[2], mid2)])
    # wrap from 3 down to 4
    arrow([(X[2] + W / 2, Y1), (X[2] + W / 2, Y1 - 3.0),
           (X[0] + W / 2, Y1 - 3.0), (X[0] + W / 2, Y2 + H)])

    ax.add_patch(Rectangle((1, 0.2), 3.4, 2.0, fc=LOC, ec=S.SERIES[0], lw=1.3))
    ax.text(5.6, 1.2, "local data layer, 2.4 GB", va="center",
            fontsize=8, color=S.INK2)
    ax.add_patch(Rectangle((35.5, 0.2), 3.4, 2.0, fc=REM, ec=S.SERIES[1], lw=1.3))
    ax.text(40.1, 1.2, "live web / range-read, >100 GB never downloaded",
            va="center", fontsize=8, color=S.INK2)

    out = f"{FIG}/fig1_pipeline.png"
    fig.savefig(out); plt.close(fig)
    return out


# --------------------------------------------------------------------------
def fig2_expression(d):
    """All subclasses passing the 100-cell floor, INCLUDING those with no
    chromatin data. The two highest-Glp1r subclasses are uncoverable, and a
    figure drawn only over covered subclasses would hide that."""
    import csv as _csv
    import h5py
    sys.path.insert(0, "src")
    from ccre_find import atac as _A

    mapping = _A.load_mapping()
    s2c = {}
    with open("data/taxonomy/cluster_to_cluster_annotation_membership.csv",
              encoding="utf-8") as fh:
        by = {}
        for r in _csv.DictReader(fh):
            by.setdefault(r["cluster_alias"], {})[
                r["cluster_annotation_term_set_name"]] = \
                r["cluster_annotation_term_name"]
    for lv in by.values():
        if lv.get("subclass") and lv.get("class"):
            s2c.setdefault(lv["subclass"], lv["class"])

    with h5py.File("data/expression/wmb10xv3_subclass_all.h5", "r") as f:
        groups = [s.decode() for s in f["groups"][:]]
        syms = np.array([s.decode() for s in f["gene_symbol"][:]])
        ncell = f["n_cells"][:]
        gi_all = {}
        for i, s in enumerate(syms):
            gi_all.setdefault(s, i)
        markers = [m for m in d["markers"] if m in gi_all]
        E = np.vstack([f["mean"][:, gi_all[m]] for m in markers])

    ok = [i for i in range(len(groups)) if ncell[i] >= 100]
    ok.sort(key=lambda i: (s2c.get(groups[i], "?"), groups[i]))
    names = [groups[i] for i in ok]
    cls = [s2c.get(n, "?") for n in names]
    covered = np.array([n in mapping for n in names])
    expr = E[:, ok]
    gi = markers.index("Glp1r")
    glp = expr[gi]
    hi = glp >= np.percentile(glp, 95)

    blocks, st = [], 0
    for p in range(1, len(ok) + 1):
        if p == len(ok) or cls[p] != cls[st]:
            blocks.append((cls[st], st, p)); st = p

    fig = plt.figure(figsize=(14, 7.8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.25, 3.0, 1.45],
                          hspace=0.55, top=0.87, bottom=0.07,
                          left=0.085, right=0.94)
    fig.suptitle(f"Glp1r expression across all {len(ok)} sufficiently "
                 "sampled brain cell subclasses", fontsize=12.5,
                 fontweight="bold", color=S.INK, x=0.012, ha="left", y=0.975)
    fig.text(0.012, 0.935, "ordered by taxonomy class; red = top 5% by Glp1r; "
             "hatched = NO chromatin data, so the pipeline cannot use it",
             fontsize=8.6, color=S.INK2)

    ax0 = fig.add_subplot(gs[0])
    for j, v in enumerate(glp):
        c = S.CRITICAL if hi[j] else "#c6d8ef"
        ax0.bar(j, v, width=1.0, color=c, lw=0,
                hatch="///" if not covered[j] else None,
                edgecolor="#ffffff" if not covered[j] else "none")
    ax0.set_ylabel("Glp1r\nlog2 CPM", fontsize=8.4, color=S.INK2)
    ax0.set_xlim(-0.5, len(glp) - 0.5)
    ax0.set_ylim(0, float(glp.max()) * 2.25)
    ax0.set_xticks([]); ax0.tick_params(labelsize=7.4)

    top = list(np.argsort(glp)[::-1][:4])
    N = len(glp)
    for rank, j in enumerate(top):
        nm = names[j].split(None, 1)[1]
        lab = nm[:22] + ("" if covered[j] else "  — NO CHROMATIN DATA")
        tx = min(max(j, N * 0.10), N * 0.80)      # keep the label on-canvas
        ax0.annotate(lab, xy=(j, glp[j]),
                     xytext=(tx, glp.max() * (1.12 - 0.26 * rank)),
                     fontsize=7.0,
                     fontweight="bold" if not covered[j] else "normal",
                     color=S.CRITICAL if covered[j] else "#8c1f1f",
                     ha="center", va="bottom",
                     arrowprops=dict(arrowstyle="-", color=S.MUTED, lw=0.5,
                                     shrinkA=1, shrinkB=1))

    ax1 = fig.add_subplot(gs[1])
    rmax = expr.max(axis=1, keepdims=True); rmax[rmax == 0] = 1.0
    im = ax1.imshow(expr / rmax, aspect="auto", cmap=S.SEQ, vmin=0, vmax=1,
                    interpolation="nearest")
    ax1.set_yticks(range(len(markers)))
    ax1.set_yticklabels(markers, fontsize=7.8)
    for t in ax1.get_yticklabels():
        if t.get_text() == "Glp1r":
            t.set_color(S.CRITICAL); t.set_fontweight("bold")
    ax1.set_xticks([])
    ax1.add_patch(Rectangle((-0.5, gi - 0.5), len(glp), 1, fill=False,
                            ec=S.CRITICAL, lw=1.8))
    for name, a, b in blocks:
        ax1.plot([b, b], [-0.5, len(markers) - 0.5], color=S.AXIS, lw=0.4,
                 clip_on=False)
        if b - a >= 4:
            ax1.text((a + b) / 2, len(markers) - 0.4,
                     name.split(None, 1)[-1][:14], rotation=90, va="top",
                     ha="center", fontsize=4.6, color=S.MUTED)
    cb = fig.colorbar(im, ax=ax1, pad=0.008, fraction=0.013)
    cb.set_label("fraction of that marker's own maximum", fontsize=7,
                 color=S.INK2)
    cb.ax.tick_params(labelsize=6)

    ax2 = fig.add_subplot(gs[2])
    sep = [j for j in range(len(names)) if cls[j].endswith("LSX GABA")]
    sep.sort(key=lambda j: -glp[j])
    cols = [S.CRITICAL if names[j] in d["targets"] else S.SERIES[0]
            for j in sep]
    vals = [float(glp[j]) for j in sep]
    ax2.barh(range(len(sep)), vals, color=cols, height=0.62)
    ax2.set_yticks(range(len(sep)))
    ax2.set_yticklabels([names[j].split(None, 1)[1] for j in sep], fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlabel("Glp1r mean log2 CPM", fontsize=8.4, color=S.INK2)
    ax2.set_xlim(0, max(vals) * 1.22)
    ax2.tick_params(labelsize=7.4)
    ax2.set_title("Lateral septum subclasses   (red = the subclass our "
                  "candidates target)", fontsize=9.8, color=S.INK, loc="left")
    for i, v in enumerate(vals):
        ax2.text(v + max(vals) * 0.015, i, f"{v:.2f}", va="center",
                 fontsize=7.2, color=S.INK2)

    out = f"{FIG}/fig2_expression.png"
    fig.savefig(out); plt.close(fig)
    return out



# --------------------------------------------------------------------------
def fig3_atac(d):
    idx, blocks = class_order(d)
    sig = d["sig"]                       # subclasses x regions
    rs, re_ = d["reg_start"], d["reg_end"]
    lfc = d["reg_lfc"]

    keep = list(range(30))               # first 15 top, next 15 bottom
    rows, labels, is_hit = [], [], []
    for k in keep:
        rows.append(sig[idx, k])
        se = (int(rs[k]), int(re_[k]))
        hit = se in (CAND1, CAND2)
        is_hit.append(hit)
        tag = "  <-- CAND1" if se == CAND1 else ("  <-- CAND2" if se == CAND2 else "")
        labels.append(f"{se[0]:,}  lfc {lfc[k]:+.2f}{tag}")
    mat = np.vstack(rows)

    fig, ax = plt.subplots(figsize=(14, 7.4))
    # scale to the 95th pct: one ubiquitous element saturates the 99.5th and
    # washes the candidate rows out. Values above vmax clip, which is fine --
    # a clipped row IS the broadly-accessible signature.
    vmax = float(np.percentile(mat, 95)) or 1.0
    im = ax.imshow(mat, aspect="auto", cmap=S.SEQ, vmin=0, vmax=vmax,
                   interpolation="nearest")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=6.6, fontfamily="monospace")
    for t, h in zip(ax.get_yticklabels(), is_hit):
        if h:
            t.set_color(S.CRITICAL); t.set_fontweight("bold")
    for r, h in enumerate(is_hit):
        if h:
            ax.add_patch(Rectangle((-0.5, r - 0.5), mat.shape[1], 1,
                                   fill=False, ec=S.CRITICAL, lw=1.8))
    ax.axhline(14.5, color=S.INK, lw=1.0, ls=(0, (4, 3)))
    ax.annotate("TOP 15", xy=(-0.145, 0.76), xycoords="axes fraction",
                rotation=90, va="center", ha="center", fontsize=9,
                color=S.INK, fontweight="bold", annotation_clip=False)
    ax.annotate("BOTTOM 15", xy=(-0.145, 0.25), xycoords="axes fraction",
                rotation=90, va="center", ha="center", fontsize=9,
                color=S.MUTED, fontweight="bold", annotation_clip=False)
    ax.set_xticks([])
    class_bands(ax, blocks, -0.5, len(labels), fontsize=4.4)
    cb = fig.colorbar(im, ax=ax, pad=0.008, fraction=0.012)
    cb.set_label("snATAC coverage (depth-normalised)", fontsize=7, color=S.INK2)
    cb.ax.tick_params(labelsize=6)
    ax.set_title("Accessibility of the top and bottom 15 cCREs near Glp1r, "
                 "across all 275 subclasses",
                 fontsize=11, fontweight="bold", color=S.INK, loc="left")
    out = f"{FIG}/fig3_atac.png"
    fig.savefig(out); plt.close(fig)
    return out


# --------------------------------------------------------------------------
def fig4_concordance():
    import csv
    rows = list(csv.DictReader(open(RANKED, encoding="utf-8"), delimiter="\t"))
    rows.sort(key=lambda r: int(r["specificity_rank"]))
    rows = rows[:10]
    n = len(rows)
    se = [(int(float(r["start"])), int(float(r["end"]))) for r in rows]
    pos = [f"chr17:{a:,}-{b:,}" for a, b in se]
    spec = np.array([float(r["specificity_score"]) for r in rows])
    lfc = np.array([float(r["our_lfc"]) for r in rows])
    nsub = [int(float(r["n_subclasses"])) for r in rows]
    act = [int(float(r["ac_tissues"])) for r in rows]
    tag = ["CAND1" if x == CAND1 else ("CAND2" if x == CAND2 else "") for x in se]
    hit = [bool(t) for t in tag]

    fig = plt.figure(figsize=(12.6, 5.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[2.5, 0.42, 0.42, 0.85],
                          wspace=0.06)

    # --- text column -----------------------------------------------------
    axT = fig.add_subplot(gs[0]); axT.axis("off")
    axT.set_xlim(0, 1); axT.set_ylim(n - 0.5, -1.4)
    axT.text(0.00, -1.0, "rank", fontsize=9, color=S.INK2, fontweight="bold")
    axT.text(0.12, -1.0, "position (mm10)", fontsize=9, color=S.INK2,
             fontweight="bold")
    for i in range(n):
        c = S.CRITICAL if hit[i] else S.INK
        w = "bold" if hit[i] else "normal"
        if hit[i]:
            axT.axhspan(i - 0.42, i + 0.42, xmin=0, xmax=1,
                        color="#fdecec", zorder=0)
        axT.text(0.02, i, str(i + 1), fontsize=9.5, color=c, fontweight=w,
                 va="center")
        axT.text(0.12, i, pos[i], fontsize=9.5, color=c, fontweight=w,
                 va="center", fontfamily="monospace")
        if tag[i]:
            axT.text(0.80, i, tag[i], fontsize=9, color=S.CRITICAL,
                     fontweight="bold", va="center")

    def strip(gi_, vals, label, fmt, cmap):
        ax = fig.add_subplot(gs[gi_])
        norm = (vals - vals.min()) / max(float(np.ptp(vals)), 1e-9)
        ax.imshow(norm.reshape(-1, 1), aspect="auto", cmap=cmap,
                  vmin=-0.12, vmax=1.0)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_ylim(n - 0.5, -1.4)          # match the text columns exactly
        ax.set_xlim(-0.5, 0.5)
        ax.set_title(label, fontsize=8.6, color=S.INK2, fontweight="bold",
                     pad=6)
        for i, v in enumerate(vals):
            ax.text(0, i, fmt.format(v), ha="center", va="center",
                    fontsize=9,
                    color="#ffffff" if norm[i] > 0.55 else S.INK)
        for i in range(n):
            if hit[i]:
                ax.add_patch(Rectangle((-0.5, i - 0.5), 1, 1, fill=False,
                                       ec=S.CRITICAL, lw=1.8))
        return ax

    strip(1, spec, "PeakRankR\nspec score", "{:.3f}", S.SEQ)
    strip(2, lfc, "our\nlog2FC", "{:+.2f}", S.SEQ)

    axN = fig.add_subplot(gs[3]); axN.axis("off")
    axN.set_xlim(0, 1); axN.set_ylim(n - 0.5, -1.4)
    axN.text(0.18, -1.0, "/275", fontsize=8.6, color=S.INK2,
             fontweight="bold", ha="center")
    axN.text(0.72, -1.0, "acetyl\ntissues", fontsize=8.6, color=S.INK2,
             fontweight="bold", ha="center")
    for i in range(n):
        axN.text(0.18, i, str(nsub[i]), fontsize=9, color=S.INK2,
                 ha="center", va="center")
        axN.text(0.72, i, str(act[i]), fontsize=9, ha="center", va="center",
                 color=S.INK2 if act[i] else S.MUTED)

    fig.suptitle("Allen PeakRankR specificity vs our log2FC   "
                 "(Spearman 0.981 over 136 candidates; 8 of 10 shared top ten)",
                 fontsize=11.5, fontweight="bold", color=S.INK,
                 x=0.012, ha="left", y=0.985)
    fig.text(0.012, 0.015, "strips shaded by column-normalised value; both "
             "are target-over-background accessibility, computed differently",
             fontsize=8, color=S.MUTED)
    out = f"{FIG}/fig4_concordance.png"
    fig.savefig(out); plt.close(fig)
    return out


# --------------------------------------------------------------------------
def fig5_browser(d):
    import pybigtools
    from concurrent.futures import ThreadPoolExecutor

    ws, we = CAND2[0] - 9000, CAND1[1] + 9000
    nb = (we - ws) // 100
    chrom = d["chrom"]

    atac_rows = [("LSX Prdm12 Zeb2 Gaba", True), ("LSX Prdm12 Slit2 Gaba", True),
                 ("LSX Sall3 Lmo1 Gaba", True), ("LSX Nkx2-1 Gaba", True),
                 ("DMH-LHA Gsx1 Gaba", False), ("NTS Dbh Glut", False),
                 ("Oligo NN", False)]
    sys.path.insert(0, "src")
    from ccre_find import atac as A
    mp = A.load_mapping()
    full = {s.split(None, 1)[1]: s for s in mp}
    want = [(lab, mp[full[lab]]["bigwig"]) for lab, _ in atac_rows if lab in full]
    sig = A.signal(chrom, ws, we, [b for _, b in want], bins=nb, workers=10)

    bw = json.load(open(BWJSON, encoding="utf-8"))
    ac_show = ["layer of hippocampus", "left cerebral cortex", "liver",
               "gastrocnemius"]

    def read_remote(t):
        try:
            b = pybigtools.open(bw[t]["url"])
            return t, np.asarray(b.values(chrom, ws, we, bins=nb,
                                          summary="mean", fillna=0.0),
                                 dtype=np.float32)
        except Exception:
            return t, None
    with ThreadPoolExecutor(max_workers=4) as ex:
        ac = dict(ex.map(read_remote, [t for t in ac_show if t in bw]))

    tracks = [(lab, sig.get(b), S.SERIES[0] if hl else "#b9b7b0", hl)
              for (lab, hl), (_, b) in zip(
                  [(l, h) for l, h in atac_rows if l in full], want)]
    actracks = [(t, ac.get(t), S.SERIES[1]) for t in ac_show if t in ac]

    n = len(tracks) + len(actracks) + 1
    fig, axes = plt.subplots(n, 1, figsize=(12.6, 0.62 * n + 1.6),
                             sharex=True,
                             gridspec_kw={"hspace": 0.0,
                                          "height_ratios": [1] * (n - 1) + [0.55]})
    x = np.linspace(ws, we, nb)

    amax = max([np.nanmax(v) for _, v, _, _ in tracks if v is not None] + [1])
    for ax, (lab, v, col, hl) in zip(axes, tracks):
        if v is not None:
            ax.fill_between(x, 0, v, color=col, lw=0)
        ax.set_ylim(0, amax * 1.05)
        ax.set_yticks([])
        ax.set_ylabel(lab[:22], rotation=0, ha="right", va="center",
                      fontsize=7.2,
                      color=S.INK if hl else S.MUTED,
                      fontweight="bold" if hl else "normal")
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_visible(False)

    cmax = max([np.nanmax(v) for _, v, _ in actracks if v is not None] + [1])
    for ax, (lab, v, col) in zip(axes[len(tracks):], actracks):
        if v is not None:
            ax.fill_between(x, 0, v, color=col, lw=0)
        ax.set_ylim(0, cmax * 1.05); ax.set_yticks([])
        SHORT = {"layer of hippocampus": "hippocampus",
                 "left cerebral cortex": "cortex",
                 "gastrocnemius": "muscle"}
        ax.set_ylabel(f"H3K27ac  {SHORT.get(lab, lab)}", rotation=0,
                      ha="right", va="center", fontsize=7.6,
                      color=S.SERIES[1])
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_visible(False)

    for ax in axes:
        for (s, e), name in ((CAND2, "CAND2"), (CAND1, "CAND1")):
            ax.axvspan(s, e, color=S.CRITICAL, alpha=0.11, lw=0, zorder=0)
            ax.axvline(s, color=S.CRITICAL, lw=0.5, alpha=0.5, zorder=0)
            ax.axvline(e, color=S.CRITICAL, lw=0.5, alpha=0.5, zorder=0)

    axl = axes[-1]
    axl.set_ylim(0, 1); axl.set_yticks([])
    for sp in ("top", "right", "left"):
        axl.spines[sp].set_visible(False)
    for (s, e), name in ((CAND2, "CAND2"), (CAND1, "CAND1")):
        axl.add_patch(Rectangle((s, 0.45), e - s, 0.32, fc=S.CRITICAL, lw=0))
        # the two elements are adjacent and ~500 bp each, far too narrow for
        # a centred label -- push each one outward with a leader
        off = -1500 if name == "CAND2" else 1500
        axl.annotate(name, xy=((s + e) / 2, 0.45),
                     xytext=((s + e) / 2 + off, 0.12),
                     ha="right" if off < 0 else "left", va="center",
                     fontsize=8, color=S.CRITICAL, fontweight="bold",
                     arrowprops=dict(arrowstyle="-", color=S.CRITICAL,
                                     lw=0.7))
    axl.set_xlim(ws, we)
    axl.set_xlabel(f"{chrom} (mm10)", fontsize=8, color=S.INK2)
    axl.ticklabel_format(axis="x", style="plain", useOffset=False)
    axl.tick_params(labelsize=7)

    axes[0].set_title("snATAC coverage by subclass (blue) and bulk-tissue "
                      "H3K27ac signal (orange) at the two candidates",
                      fontsize=10.5, fontweight="bold", color=S.INK, loc="left")
    out = f"{FIG}/fig5_browser.png"
    fig.savefig(out); plt.close(fig)
    return out


# --------------------------------------------------------------------------
def fig6_panels(d):
    gi = d["markers"].index("Glp1r")
    rs, re_ = d["reg_start"], d["reg_end"]

    def region_idx(se):
        for k in range(len(rs)):
            if (int(rs[k]), int(re_[k])) == se:
                return k
        return None
    k1, k2 = region_idx(CAND1), region_idx(CAND2)
    p1, p2 = d["sig"][:, k1], d["sig"][:, k2]
    bgm = float(np.median(np.concatenate([p1, p2])))

    sep = [i for i in range(len(d["subclasses"]))
           if d["classes"][i].endswith("LSX GABA")]
    sep.sort(key=lambda i: -p1[i])
    L = np.vstack([np.log2((p1[sep] + .05) / (bgm + .05)),
                   np.log2((p2[sep] + .05) / (bgm + .05))]).T
    Lex = d["expr"][gi, sep][:, None]

    classes = sorted(set(d["classes"]))
    rows = []
    for c in classes:
        ii = [i for i in range(len(d["subclasses"])) if d["classes"][i] == c]
        rows.append((c, float(p1[ii].max()), float(p2[ii].max()),
                     float(d["expr"][gi, ii].max())))
    rows.sort(key=lambda r: -max(r[1], r[2]))
    rows = rows[:16]
    R = np.array([[r[1], r[2]] for r in rows])
    Rex = np.array([[r[3]] for r in rows])

    fig = plt.figure(figsize=(14.2, 7.4))
    gs = fig.add_gridspec(1, 5, width_ratios=[1.12, 0.36, 0.52, 1.24, 0.40],
                          wspace=0.10)

    axA = fig.add_subplot(gs[0])
    vm = float(np.abs(L).max()) or 1.0
    imA = axA.imshow(L, aspect="auto", cmap=S.DIV, vmin=-vm, vmax=vm)
    axA.set_xticks([0, 1])
    axA.set_xticklabels(["CAND1", "CAND2"], fontsize=8.6,
                        color=S.CRITICAL, fontweight="bold")
    axA.set_yticks(range(len(sep)))
    axA.set_yticklabels([d["subclasses"][i].split(None, 1)[1] for i in sep],
                        fontsize=8.2)
    for i in range(L.shape[0]):
        for j in range(2):
            axA.text(j, i, f"{L[i, j]:+.1f}", ha="center", va="center",
                     fontsize=7.6,
                     color="#ffffff" if abs(L[i, j]) > vm * 0.55 else S.INK)
    axA.set_title("Lateral septum subclasses\nlog2FC vs locus median",
                  fontsize=10, fontweight="bold", color=S.INK, loc="left")
    fig.colorbar(imA, ax=axA, fraction=0.035, pad=0.02).ax.tick_params(labelsize=6)

    axB = fig.add_subplot(gs[1])
    imB = axB.imshow(Lex, aspect="auto", cmap=S.SEQ2, vmin=0,
                     vmax=float(max(Lex.max(), 1e-6)))
    axB.set_xticks([0])
    axB.set_xticklabels(["Glp1r"], fontsize=8.6, color=S.SERIES[1],
                        fontweight="bold")
    axB.set_yticks([])
    for i in range(Lex.shape[0]):
        axB.text(0, i, f"{Lex[i,0]:.2f}", ha="center", va="center",
                 fontsize=7.6,
                 color="#ffffff" if Lex[i, 0] > Lex.max() * 0.55 else S.INK)
    axB.set_title("expression\nlog2 CPM", fontsize=9, color=S.INK2, loc="left")

    axC = fig.add_subplot(gs[3])
    vmc = float(R.max()) or 1.0
    imC = axC.imshow(R, aspect="auto", cmap=S.SEQ, vmin=0, vmax=vmc)
    axC.set_xticks([0, 1])
    axC.set_xticklabels(["CAND1 max", "CAND2 max"], fontsize=8.6,
                        color=S.CRITICAL, fontweight="bold")
    axC.set_yticks(range(len(rows)))
    axC.set_yticklabels([r[0].split(None, 1)[-1] for r in rows],
                        fontsize=8.4)
    for i in range(R.shape[0]):
        for j in range(2):
            axC.text(j, i, f"{R[i, j]:.2f}", ha="center", va="center",
                     fontsize=7.6,
                     color="#ffffff" if R[i, j] > vmc * 0.55 else S.INK)
    axC.set_title("Peak accessibility by taxonomy class\n(max over subclasses)",
                  fontsize=10, fontweight="bold", color=S.INK, loc="left")
    fig.colorbar(imC, ax=axC, fraction=0.035, pad=0.02).ax.tick_params(labelsize=6)

    axD = fig.add_subplot(gs[4])
    imD = axD.imshow(Rex, aspect="auto", cmap=S.SEQ2, vmin=0,
                     vmax=float(max(Rex.max(), 1e-6)))
    axD.set_xticks([0])
    axD.set_xticklabels(["Glp1r max"], fontsize=8.6, color=S.SERIES[1],
                        fontweight="bold")
    axD.set_yticks([])
    for i in range(Rex.shape[0]):
        axD.text(0, i, f"{Rex[i,0]:.2f}", ha="center", va="center",
                 fontsize=7.6,
                 color="#ffffff" if Rex[i, 0] > Rex.max() * 0.55 else S.INK)
    axD.set_title("expression\nlog2 CPM", fontsize=9, color=S.INK2, loc="left")

    out = f"{FIG}/fig6_panels.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    os.makedirs(FIG, exist_ok=True)
    S.apply()
    d = load()
    made = [fig1_pipeline()]
    for fn in (fig2_expression, fig3_atac, fig6_panels):
        made.append(fn(d))
    made.append(fig4_concordance())
    try:
        made.append(fig5_browser(d))
    except Exception as e:                               # noqa: BLE001
        print(f"!! fig5 failed: {type(e).__name__}: {e}")
    for m in made:
        print("wrote", m, os.path.getsize(m) // 1024, "KB")


if __name__ == "__main__":
    main()
