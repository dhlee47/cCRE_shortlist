"""Follow-up on encode_coverage.py: assembly availability, donor matching,
and the statistical power of X-concordance at the observed tissue counts.
"""
import collections
import json
import math

d = json.load(open("data/encode_coverage.json", encoding="utf-8"))
ac, rna = d["h3k27ac"], d["rnaseq"]


def is_adult(r):
    if "adult" in r["life_stage"]:
        return True
    if r["age_units"] == "week":
        try:
            return max(float(a) for a in r["age"].split(",") if a) >= 7
        except ValueError:
            return False
    return False


print("=" * 70)
print("1. ASSEMBLY AVAILABILITY  (H3K27ac tissue experiments)")
print("=" * 70)
asm = collections.Counter(r["assembly"] or "<none>" for r in ac)
for k, v in asm.most_common():
    print(f"  {v:4d}  {k}")
adult_ac = [r for r in ac if is_adult(r)]
asm_a = collections.Counter(r["assembly"] or "<none>" for r in adult_ac)
print("  -- adult subset --")
for k, v in asm_a.most_common():
    print(f"  {v:4d}  {k}")

print()
print("=" * 70)
print("2. LIFE STAGE MIX  (all-ages H3K27ac)")
print("=" * 70)
st = collections.Counter(r["life_stage"] or "<none>" for r in ac)
for k, v in st.most_common():
    print(f"  {v:4d}  {k}")

print()
print("=" * 70)
print("3. ADULT TISSUES: is H3K27ac matched to RNA on the SAME donor?")
print("=" * 70)
print("   (donor ids are not in the trimmed field set; comparing biosample")
print("    summaries instead, which carry strain, sex and age)")


def donors(recs, tissue):
    return {r["summary"] for r in recs if r["tissue"] == tissue and is_adult(r)}


adult_t = sorted({r["tissue"] for r in adult_ac} &
                 {r["tissue"] for r in rna if is_adult(r)})
exact = 0
for t in adult_t:
    a, b = donors(adult_ac, t), donors([r for r in rna if is_adult(r)], t)
    hit = bool(a & b)
    exact += hit
    print(f"  {'MATCH ' if hit else '      '} {t}")
    if not hit:
        print(f"           ac : {sorted(a)[0] if a else '-'}")
        print(f"           rna: {sorted(b)[0] if b else '-'}")
print(f"\n  exact biosample-summary matches: {exact}/{len(adult_t)}")

print()
print("=" * 70)
print("4. POWER OF SPEARMAN X-CONCORDANCE")
print("=" * 70)


def rho_crit(n, alpha_t=2.0):
    """|rho| needed for p<0.05 two-tailed, via the t approximation."""
    df = n - 2
    tcrit = {4: 2.776, 6: 2.447, 8: 2.306, 10: 2.228, 12: 2.179,
             14: 2.145, 18: 2.101, 23: 2.069, 28: 2.048}.get(df, 2.0)
    t2 = tcrit ** 2
    return math.sqrt(t2 / (df + t2))


print(f"  {'n tissues':>10s}  {'|rho| needed for p<0.05':>26s}")
for n in (6, 8, 10, 16, 20, 25, 30):
    print(f"  {n:10d}  {rho_crit(n):26.2f}")
print()
print(f"  adult-only set   n = {len(adult_t):2d}  ->  |rho| >= {rho_crit(len(adult_t)):.2f}")
allt = sorted({r['tissue'] for r in ac} & {r['tissue'] for r in rna})
print(f"  all-ages set     n = {len(allt):2d}  ->  |rho| >= {rho_crit(len(allt)):.2f}")
