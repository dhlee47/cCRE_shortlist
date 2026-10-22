"""Phase 1 data dependency: per-tissue gene expression for X-concordance.

X-concordance (SPEC stage 2) correlates an element's H3K27ac signal against
gene X expression across the 16 matched adult tissues. That needs a gene by
tissue TPM table, which does not exist as a single file anywhere.

Built from ENCODE RSEM gene quantifications, GENCODE M21 only. M21 is the one
annotation available for all 16 panel tissues; M4 covers 13 and uses legacy
numeric gene ids. Mixing annotations across a correlation would be a quiet
way to produce nonsense.
"""
import csv
import os
import time

import h5py
import numpy as np
import requests

PANEL = "data/encode_panel.tsv"
EXPR = "data/expression/wmb10xv3_subclass_all.h5"
OUT = "data/encode_tissue_tpm.h5"
ANNOTATION = "M21"
BASE = "https://www.encodeproject.org"


def gene_quant_files(acc):
    js = requests.get(f"{BASE}/experiments/{acc}/?format=json",
                      headers={"Accept": "application/json"}, timeout=180).json()
    return [f for f in js.get("files", [])
            if f.get("output_type") == "gene quantifications"
            and f.get("file_format") == "tsv"
            and f.get("status") == "released"
            and f.get("assembly") == "mm10"
            and f.get("genome_annotation") == ANNOTATION]


def read_tpm(href, attempts=4):
    """gene_id (version stripped) -> TPM, ENSMUSG rows only."""
    last = None
    for i in range(1, attempts + 1):
        try:
            r = requests.get(BASE + href, timeout=600)
            r.raise_for_status()
            break
        except Exception as e:                       # noqa: BLE001
            last = e
            if i == attempts:
                raise RuntimeError(f"download failed {href}") from last
            time.sleep(3 * i)

    out, skipped = {}, 0
    txt = r.content.decode("utf-8", "replace")
    rdr = csv.DictReader(txt.splitlines(), delimiter="\t")
    for row in rdr:
        gid = row.get("gene_id", "")
        if not gid.startswith("ENSMUSG"):
            skipped += 1
            continue
        try:
            out[gid.split(".")[0]] = float(row["TPM"])
        except (KeyError, ValueError):
            skipped += 1
    return out, skipped


def main():
    panel = list(csv.DictReader(open(PANEL, encoding="utf-8"), delimiter="\t"))
    print(f"panel tissues: {len(panel)}   annotation: {ANNOTATION}\n")

    per_tissue, categories = {}, {}
    for row in panel:
        tissue = row["tissue"]
        categories[tissue] = row["category"]
        accs = [a for a in row["rna_experiments"].split(",") if a]
        reps = []
        for acc in accs:
            for f in gene_quant_files(acc):
                d, skipped = read_tpm(f["href"])
                reps.append(d)
                print(f"  {tissue:24s} {acc} {f['accession']} "
                      f"{len(d):,} genes (skipped {skipped:,})", flush=True)
            if reps:
                break            # one experiment per tissue is enough
        if not reps:
            print(f"  {tissue:24s} NO M21 QUANTIFICATION")
            continue
        keys = set(reps[0])
        for d in reps[1:]:
            keys &= set(d)
        per_tissue[tissue] = {g: float(np.mean([d[g] for d in reps])) for g in keys}
        print(f"  {tissue:24s} -> {len(reps)} replicate(s), "
              f"{len(per_tissue[tissue]):,} genes in common")

    tissues = [r["tissue"] for r in panel if r["tissue"] in per_tissue]
    genes = sorted(set.intersection(*(set(per_tissue[t]) for t in tissues)))
    print(f"\ntissues: {len(tissues)}   genes common to all: {len(genes):,}")

    mat = np.zeros((len(genes), len(tissues)), np.float32)
    for j, t in enumerate(tissues):
        d = per_tissue[t]
        mat[:, j] = [d[g] for g in genes]

    # symbols from the table already built in phase 0b
    with h5py.File(EXPR, "r") as f:
        ids = [s.decode() for s in f["gene_identifier"][:]]
        syms = [s.decode() for s in f["gene_symbol"][:]]
    id2sym = dict(zip(ids, syms))
    symbols = [id2sym.get(g, "") for g in genes]
    print(f"mapped to a symbol: {sum(1 for s in symbols if s):,}/{len(symbols):,}")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with h5py.File(OUT, "w") as f:
        f.create_dataset("tpm", data=mat, compression="gzip", compression_opts=4)
        st = h5py.string_dtype()
        f.create_dataset("gene_id", data=np.array(genes, dtype=st))
        f.create_dataset("gene_symbol", data=np.array(symbols, dtype=st))
        f.create_dataset("tissue", data=np.array(tissues, dtype=st))
        f.create_dataset("category",
                         data=np.array([categories[t] for t in tissues], dtype=st))
        f.attrs["annotation"] = ANNOTATION
        f.attrs["source"] = "ENCODE polyA RNA-seq gene quantifications, mm10"
    print(f"wrote {OUT} ({os.path.getsize(OUT)/1e6:.1f} MB)")

    # sanity: a brain gene and a liver gene should separate
    sym2i = {s: i for i, s in enumerate(symbols) if s}
    for g in ("Snap25", "Alb", "Pvalb"):
        i = sym2i.get(g)
        if i is None:
            continue
        order = np.argsort(mat[i])[::-1]
        top = ", ".join(f"{tissues[j]}={mat[i, j]:.0f}" for j in order[:3])
        print(f"  {g:8s} top tissues: {top}")


if __name__ == "__main__":
    main()
