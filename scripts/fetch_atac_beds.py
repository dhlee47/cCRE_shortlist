"""Phase 0: fetch the 275 CATlas per-subclass cCRE BED files.

These give presence/absence of a called cCRE per subclass, which is what the
S_brain / S_local specificity indices are computed from (SPEC stage 4).
Quantitative signal comes from the remote bigWigs instead, never downloaded.
"""
import os
import re
import sys
import time

import requests

BASE = "https://decoder-genetics.wustl.edu/data/catlas/wholemousebrain/cCREs/"
OUT = "data/atac/cCREs"


def human(n):
    return f"{n/1e9:.2f} GB" if n >= 1e9 else f"{n/1e6:.1f} MB"


def main():
    os.makedirs(OUT, exist_ok=True)
    html = requests.get(BASE, timeout=180).text
    names = sorted(set(re.findall(r'href="([^"]+?\.bed)"', html)))
    print(f"found {len(names)} BED files")

    done = got = skipped = 0
    t0 = time.time()
    for i, name in enumerate(names, 1):
        dest = os.path.join(OUT, name)
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            skipped += 1
            got += os.path.getsize(dest)
            continue
        for attempt in range(1, 4):
            try:
                r = requests.get(BASE + name, timeout=300)
                r.raise_for_status()
                tmp = dest + ".part"
                with open(tmp, "wb") as fh:
                    fh.write(r.content)
                os.replace(tmp, dest)
                got += len(r.content)
                done += 1
                break
            except Exception as e:                   # noqa: BLE001
                if attempt == 3:
                    print(f"  FAILED {name}: {e}")
                else:
                    time.sleep(3 * attempt)
        if i % 25 == 0 or i == len(names):
            el = time.time() - t0
            print(f"  {i}/{len(names)}  {human(got)}  {el:.0f}s", flush=True)

    print(f"\ndownloaded {done}, already present {skipped}, total {human(got)}")

    # sanity: row counts and column shape of one file
    sample = sorted(os.listdir(OUT))[0]
    with open(os.path.join(OUT, sample), encoding="utf-8") as fh:
        first = fh.readline().rstrip("\n")
        n = 1 + sum(1 for _ in fh)
    print(f"sample {sample}: {n:,} rows, first row has "
          f"{len(first.split(chr(9)))} columns -> {first[:80]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
