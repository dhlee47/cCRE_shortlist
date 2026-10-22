"""Does quantitative accessibility rank the true enhancers better than
binary cCRE calls alone?

Binary calls say only "called in subclass or not". The validated enhancers are
selective by that measure, but so are many other elements, so they land at a
median rank of 33. The bigWigs carry the actual signal, which the pipeline has
never used. This tests whether a target-versus-background signal ratio
separates the true positives.
"""
import random
import sys

import numpy as np

sys.path.insert(0, "src")
from ccre_find import acetyl, atac, locus                # noqa: E402

exec(open("scripts/run_pipeline.py").read().split("def main")[0])  # noqa: S102
exec(open("scripts/benchmark.py").read().split("def main")[0]
     .split("exec(open")[0])                              # noqa: S102

from openpyxl import load_workbook                        # noqa: E402

XLSX = "data/benchmark/striatum_supp/media-1.xlsx"
GENE_FIX = {"Drd1a": "Drd1", "TacR3": "Tacr3", "TacR1": "Tacr1", "Pnp2": "Pnp"}
FLANK = 500_000
N_BG = 40           # background subclasses sampled for the denominator
BIN = 500


def load_truth():
    ws = load_workbook(XLSX, read_only=True, data_only=True)["Table S1"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(h) if h else "" for h in rows[0]]
    out = []
    for r in rows[1:]:
        if not r or not r[1]:
            continue
        d = dict(zip(hdr, r))
        if str(d["Genome assembly"]) != "mm10":
            continue
        c = str(d["Genome coordinates (cloned)"])
        if ":" not in c:
            continue
        ch, rng = c.split(":")
        s, e = rng.split("-")
        g = GENE_FIX.get(str(d["Proximal gene"]).strip(),
                         str(d["Proximal gene"]).strip())
        if g in ("n/a", "None", ""):
            continue
        out.append({"id": str(d["enhancer ID"]).strip(), "gene": g,
                    "chrom": ch, "start": int(s), "end": int(e)})
    return out


def main():
    random.seed(0)
    truth = load_truth()
    panel = acetyl.Panel()
    idx = atac.CcreIndex()
    mapping = atac.load_mapping()
    all_sub = sorted(mapping)

    print(f"{'enhancer':10s} {'gene':8s} {'n':>4} {'binary':>7} {'quant':>7} {'log2FC':>7}")
    print("-" * 52)
    b_ranks, q_ranks = [], []
    for t in truth:
        try:
            loc = locus.resolve(t["gene"])
        except Exception:                                  # noqa: BLE001
            continue
        chrom, ws_, we_ = loc.window(FLANK)
        if not (t["chrom"] == chrom and t["start"] < we_ and t["end"] > ws_):
            continue

        rows, _, _ = step1_celltypes(t["gene"], top_n=30)
        targets = [r["subclass"] for r in rows[:5] if r["subclass"] in mapping]
        cands = [c for c in step2_ccres(idx, chrom, ws_, we_, targets, mapping)
                 if c["in_target"]]
        if not cands:
            continue

        # binary ranking, as the pipeline does it today
        binary = sorted(cands, key=lambda c: (c["n_subclasses"], -c["in_target"]))
        b_rank = next((i for i, c in enumerate(binary, 1)
                       if c["start"] < t["end"] and c["end"] > t["start"]), None)

        # quantitative: one windowed read per subclass, target vs background
        bg = random.sample([s for s in all_sub if s not in targets],
                           min(N_BG, len(all_sub) - len(targets)))
        tg_bw = [mapping[s]["bigwig"] for s in targets]
        bg_bw = [mapping[s]["bigwig"] for s in bg]
        nbins = max(1, (we_ - ws_) // BIN)
        sig = atac.signal(chrom, ws_, we_, tg_bw + bg_bw, bins=nbins, workers=16)

        def profile(names):
            arrs = [sig[n] for n in names if sig.get(n) is not None]
            return np.mean(arrs, axis=0) if arrs else None

        tg, bgp = profile(tg_bw), profile(bg_bw)
        if tg is None or bgp is None:
            continue
        for c in cands:
            i0 = max(0, (c["start"] - ws_) // BIN)
            i1 = max(i0 + 1, min(nbins, (c["end"] - ws_) // BIN + 1))
            c["tg"] = float(tg[i0:i1].mean())
            c["bg"] = float(bgp[i0:i1].mean())
            c["lfc"] = float(np.log2((c["tg"] + 0.05) / (c["bg"] + 0.05)))

        quant = sorted(cands, key=lambda c: -c["lfc"])
        q_rank = lfc = None
        for i, c in enumerate(quant, 1):
            if c["start"] < t["end"] and c["end"] > t["start"]:
                q_rank, lfc = i, c["lfc"]
                break
        if b_rank:
            b_ranks.append(b_rank)
        if q_rank:
            q_ranks.append(q_rank)
        print(f"{t['id']:10s} {t['gene']:8s} {len(cands):4d} "
              f"{(str(b_rank) if b_rank else '-'):>7s} "
              f"{(str(q_rank) if q_rank else '-'):>7s} "
              f"{(f'{lfc:.2f}' if lfc is not None else '-'):>7s}")

    def summ(name, r):
        if not r:
            print(f"{name}: none recovered")
            return
        print(f"{name}: n={len(r)}  median rank={int(np.median(r))}  "
              f"top10={sum(1 for x in r if x <= 10)}  top20={sum(1 for x in r if x <= 20)}")
    print()
    summ("binary (current)", b_ranks)
    summ("quantitative    ", q_ranks)


if __name__ == "__main__":
    main()
