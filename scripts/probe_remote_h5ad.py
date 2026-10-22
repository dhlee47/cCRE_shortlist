"""Probe an ABC Atlas h5ad on S3 over HTTP range requests, without downloading it.

Question: can we pull one gene's expression vector across all cells remotely?
That depends on whether X is stored CSC (gene-major, contiguous per gene) or
CSR (cell-major, requires touching the whole file for one gene).
"""
import sys
import time

import fsspec
import h5py

URL = (
    "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/"
    "expression_matrices/WMB-10Xv3/20230630/WMB-10Xv3-CTXsp-log2.h5ad"
)


def main(url=URL):
    t0 = time.time()
    fs = fsspec.filesystem("http", block_size=2 * 1024 * 1024)
    fobj = fs.open(url, "rb")
    f = h5py.File(fobj, "r")
    print(f"opened in {time.time() - t0:.1f}s")

    print("\n-- root keys --")
    print(list(f.keys()))

    x = f["X"]
    print("\n-- X --")
    print("  h5 type   :", type(x).__name__)
    attrs = dict(x.attrs)
    print("  attrs     :", {k: (v.decode() if isinstance(v, bytes) else v)
                            for k, v in attrs.items()})
    if isinstance(x, h5py.Group):
        for k in x.keys():
            d = x[k]
            print(f"  {k:10s} shape={d.shape} dtype={d.dtype} chunks={d.chunks}")
    else:
        print(f"  dense shape={x.shape} dtype={x.dtype} chunks={x.chunks}")

    for grp in ("var", "obs"):
        if grp in f:
            print(f"\n-- {grp} --")
            g = f[grp]
            print("  keys:", list(g.keys())[:12])
            print("  attrs:", {k: (v.decode() if isinstance(v, bytes) else v)
                               for k, v in dict(g.attrs).items()})

    enc = attrs.get("encoding-type", b"")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    print("\n-- verdict --")
    if enc == "csc_matrix":
        print("  CSC: gene-major. One gene is a contiguous slab.")
        print("  Remote per-gene read is CHEAP. No bulk download needed.")
    elif enc == "csr_matrix":
        print("  CSR: cell-major. One gene is scattered across every cell's row.")
        print("  Remote per-gene read would touch the whole file. Bulk download needed.")
    else:
        print(f"  encoding-type={enc!r} -- inspect manually.")

    f.close()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else URL)
