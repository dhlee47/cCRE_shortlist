"""Phase 0b: derive per-subclass mean expression and fraction-expressing from
the ABC Atlas WMB-10Xv3 log2 matrices.

No precomputed table exists (SPEC 3.2), and X is CSR cell-major so per-gene
remote reads are impossible. The only route is one streaming pass: download a
region file, accumulate group sums, delete it, move on.

Usage:
  python scripts/derive_expression.py --regions OLF            # test one region
  python scripts/derive_expression.py --all                    # full 94.7 GB pass
"""
import argparse
import csv
import io
import os
import time
from collections import defaultdict

import h5py
import numpy as np
import requests

S3 = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com"
MAT = f"{S3}/expression_matrices/WMB-10Xv3/20230630"
META = f"{S3}/metadata/WMB-10X/20241115/cell_metadata.csv"
TAX = "data/taxonomy/cluster_to_cluster_annotation_membership.csv"
CACHE = "data/cache"
OUT = "data/expression"

REGIONS = ["CB", "CTXsp", "HPF", "HY", "Isocortex-1", "Isocortex-2", "MB",
           "MY", "OLF", "P", "PAL", "STR", "TH"]
TARGET_NNZ = 20_000_000   # caps peak block memory near 0.6 GB


def human(n):
    return f"{n/1e9:.2f} GB" if n >= 1e9 else f"{n/1e6:.1f} MB"


def fetch(url, dest, label, attempts=5):
    """Download with retry. One transient blip must not kill a 2+ hour run."""
    last = None
    for i in range(1, attempts + 1):
        try:
            return _fetch_once(url, dest, label)
        except Exception as e:                      # noqa: BLE001
            last = e
            part = dest + ".part"
            if os.path.exists(part):
                os.remove(part)
            if i < attempts:
                wait = min(60, 5 * 2 ** (i - 1))
                print(f"  !! {label} attempt {i}/{attempts} failed: "
                      f"{type(e).__name__}: {e}. retrying in {wait}s")
                time.sleep(wait)
    raise RuntimeError(f"{label}: all {attempts} attempts failed") from last


def _fetch_once(url, dest, label):
    if os.path.exists(dest):
        print(f"  cached {label} ({human(os.path.getsize(dest))})")
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    t0, done, last = time.time(), 0, 0.0
    with requests.get(url, stream=True, timeout=600) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        tmp = dest + ".part"
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(8 << 20):
                fh.write(chunk)
                done += len(chunk)
                now = time.time()
                if now - last >= 30:        # one line per 30s, not per chunk
                    last = now
                    pct = 100 * done / total if total else 0
                    print(f"    {label}: {pct:5.1f}%  {human(done)}  "
                          f"{done/(now-t0)/1e6:.1f} MB/s", flush=True)
    os.replace(tmp, dest)
    el = time.time() - t0
    print(f"  {label}: {human(done)} in {el:.0f}s ({done/el/1e6:.1f} MB/s)")
    return dest


def load_taxonomy(level):
    """cluster_alias -> group label, plus the ordered group list."""
    alias2group = {}
    with open(TAX, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["cluster_annotation_term_set_name"] == level:
                alias2group[row["cluster_alias"]] = row["cluster_annotation_term_name"]
    groups = sorted(set(alias2group.values()))
    return alias2group, groups


def split_cell_metadata():
    """One pass over the 1 GB metadata, writing a small file per matrix label.

    Previously this file was re-parsed once per region, 13 times over.
    """
    outdir = f"{CACHE}/cellmap"
    marker = f"{outdir}/_complete"
    if os.path.exists(marker):
        return outdir
    path = fetch(META, f"{CACHE}/cell_metadata.csv", "cell_metadata")
    os.makedirs(outdir, exist_ok=True)
    t0, n, handles = time.time(), 0, {}
    try:
        with open(path, encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                lab = row["feature_matrix_label"]
                h = handles.get(lab)
                if h is None:
                    h = handles[lab] = open(f"{outdir}/{lab}.tsv", "w",
                                            encoding="utf-8")
                h.write(f"{row['cell_label']}\t{row['cluster_alias']}\n")
                n += 1
    finally:
        for h in handles.values():
            h.close()
    with open(marker, "w", encoding="utf-8") as fh:
        fh.write(str(n))
    print(f"  split cell_metadata: {n:,} rows -> {len(handles)} files "
          f"in {time.time()-t0:.0f}s")
    return outdir


def load_cell_map(region, alias2group):
    """cell_label -> cluster_alias, restricted to one region's matrix."""
    outdir = split_cell_metadata()
    p = f"{outdir}/WMB-10Xv3-{region}.tsv"
    out = {}
    if not os.path.exists(p):
        return out
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            a, _, b = line.rstrip("\n").partition("\t")
            out[a] = b
    return out


def ckpt_path(level):
    return f"{CACHE}/ckpt_{level}.npz"


def save_ckpt(level, sums, counts, ncells, done, groups, genes, gene_ids):
    """Persist after every region. A 2.4 hour run must not restart from zero."""
    os.makedirs(CACHE, exist_ok=True)
    tmp = ckpt_path(level) + ".tmp.npz"
    np.savez(tmp, sums=sums, counts=counts,
             ncells=np.array([ncells[i] for i in range(len(groups))], np.int64),
             done=np.array(sorted(done)),
             genes=np.array(genes), gene_ids=np.array(gene_ids))
    os.replace(tmp, ckpt_path(level))
    print(f"  checkpoint saved ({len(done)}/{len(REGIONS)} regions)")


def load_ckpt(level):
    p = ckpt_path(level)
    if not os.path.exists(p):
        return None
    try:
        z = np.load(p, allow_pickle=False)
        return (z["sums"], z["counts"], z["ncells"],
                set(str(x) for x in z["done"]),
                [str(x) for x in z["genes"]], [str(x) for x in z["gene_ids"]])
    except Exception as e:                           # noqa: BLE001
        print(f"  !! checkpoint unreadable ({e}); starting fresh")
        return None


def nnz_blocks(indptr, n_cells, target):
    """Row ranges whose combined nonzeros stay under `target`.

    Fixed row blocks allocate multiple GB on the dense regions, where a cell
    carries ~5k nonzeros. Blocking on nonzeros caps peak memory instead.
    """
    s = 0
    while s < n_cells:
        e = min(int(np.searchsorted(indptr, indptr[s] + target)), n_cells)
        if e <= s:
            e = min(s + 1, n_cells)
        yield s, e
        s = e


def process_region(region, level, alias2group, groups, sums, counts, ncells):
    gidx = {g: i for i, g in enumerate(groups)}
    url = f"{MAT}/WMB-10Xv3-{region}-log2.h5ad"
    local = f"{CACHE}/WMB-10Xv3-{region}-log2.h5ad"
    fetch(url, local, f"{region} matrix")

    cmap = load_cell_map(region, alias2group)
    print(f"  metadata rows for {region}: {len(cmap):,}")

    with h5py.File(local, "r") as f:
        X = f["X"]
        n_cells, n_genes = X.attrs["shape"]
        labels = f["obs"]["cell_label"].asstr()[:]
        indptr = X["indptr"][:]
        data_ds, idx_ds = X["data"], X["indices"]

        row_group = np.full(n_cells, -1, np.int32)
        miss = 0
        for i, lab in enumerate(labels):
            a = cmap.get(lab)
            g = alias2group.get(a) if a else None
            if g is None:
                miss += 1
            else:
                row_group[i] = gidx[g]
        print(f"  cells {n_cells:,}  genes {n_genes:,}  unmapped {miss:,}")

        t0 = time.time()
        ml = len(groups) * n_genes
        for s, e in nnz_blocks(indptr, n_cells, TARGET_NNZ):
            lo, hi = int(indptr[s]), int(indptr[e])
            if hi <= lo:
                continue
            dat = data_ds[lo:hi].astype(np.float64)
            ind = idx_ds[lo:hi].astype(np.int64)
            grp = np.repeat(row_group[s:e], np.diff(indptr[s:e + 1]))
            keep = grp >= 0
            if not keep.all():
                dat, ind, grp = dat[keep], ind[keep], grp[keep]
            flat = grp * n_genes + ind
            sums += np.bincount(flat, weights=dat, minlength=ml).reshape(len(groups), n_genes)
            counts += np.bincount(flat, minlength=ml).reshape(len(groups), n_genes)
            del dat, ind, grp, flat
        print(f"  accumulated {n_cells:,} rows, {int(indptr[-1]):,} nonzeros "
              f"in {time.time()-t0:.0f}s")

        valid = row_group[row_group >= 0]
        for i, c in enumerate(np.bincount(valid, minlength=len(groups))):
            if c:
                ncells[i] += int(c)
        genes = f["var"]["gene_symbol"].asstr()[:]
        gene_ids = f["var"]["_index"].asstr()[:] if "_index" in f["var"] \
            else f["var"]["gene_identifier"].asstr()[:]
    return genes, gene_ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", nargs="*", default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--level", default="subclass")
    ap.add_argument("--keep", action="store_true", help="keep matrices on disk")
    ap.add_argument("--fresh", action="store_true", help="ignore any checkpoint")
    a = ap.parse_args()
    regions = REGIONS if a.all else (a.regions or ["OLF"])

    alias2group, groups = load_taxonomy(a.level)
    print(f"level={a.level}  groups={len(groups)}  regions={regions}")

    sums = counts = None
    ncells = defaultdict(int)
    genes = gene_ids = None
    done = set()

    ck = None if a.fresh else load_ckpt(a.level)
    if ck:
        sums, counts, nc0, done, genes, gene_ids = ck
        for i, c in enumerate(nc0):
            if c:
                ncells[i] = int(c)
        todo = [r for r in regions if r not in done]
        print(f"resuming: {len(done)} regions already accumulated, "
              f"{len(todo)} to go -> {todo}")

    for r in regions:
        if r in done:
            continue
        print(f"\n=== {r} ===")
        if sums is None:
            # lazy alloc once we know n_genes
            url = f"{MAT}/WMB-10Xv3-{r}-log2.h5ad"
            local = f"{CACHE}/WMB-10Xv3-{r}-log2.h5ad"
            fetch(url, local, f"{r} matrix")
            with h5py.File(local, "r") as f:
                n_genes = int(f["X"].attrs["shape"][1])
            sums = np.zeros((len(groups), n_genes), np.float64)
            counts = np.zeros((len(groups), n_genes), np.int64)
        genes, gene_ids = process_region(r, a.level, alias2group, groups,
                                         sums, counts, ncells)
        if not a.keep:
            p = f"{CACHE}/WMB-10Xv3-{r}-log2.h5ad"
            if os.path.exists(p):
                os.remove(p)
                print(f"  removed {p}")
        done.add(r)
        save_ckpt(a.level, sums, counts, ncells, done, groups, genes, gene_ids)

    if sums is None:
        print("nothing to do: all requested regions already in the checkpoint")
        return

    nc = np.array([ncells[i] for i in range(len(groups))], np.int64)
    denom = np.maximum(nc, 1)[:, None]
    mean = (sums / denom).astype(np.float32)
    frac = (counts / denom).astype(np.float32)

    os.makedirs(OUT, exist_ok=True)
    tag = "-".join(regions) if not a.all else "all"
    path = f"{OUT}/wmb10xv3_{a.level}_{tag}.h5"
    with h5py.File(path, "w") as f:
        f.create_dataset("mean", data=mean, compression="gzip", compression_opts=4)
        f.create_dataset("fraction", data=frac, compression="gzip", compression_opts=4)
        f.create_dataset("n_cells", data=nc)
        f.create_dataset("groups", data=np.array(groups, dtype=h5py.string_dtype()))
        f.create_dataset("gene_symbol", data=np.array(genes, dtype=h5py.string_dtype()))
        f.create_dataset("gene_identifier", data=np.array(gene_ids, dtype=h5py.string_dtype()))
        f.attrs["level"] = a.level
        f.attrs["regions"] = ",".join(regions)
        f.attrs["source"] = "ABC Atlas WMB-10Xv3 20230630 log2"
    print(f"\nwrote {path}  ({human(os.path.getsize(path))})")
    print(f"groups with cells: {(nc>0).sum()}/{len(groups)}   total cells: {nc.sum():,}")


if __name__ == "__main__":
    main()
