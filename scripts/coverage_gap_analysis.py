"""Where are the 63 ATAC-less subclasses concentrated?

Scoping question. If the gaps sit in brainstem, hypothalamus and other deep
structures, that is exactly the territory the tool was meant to serve, and the
scope statement in SPEC 1 needs revising.
"""
import csv
from collections import defaultdict

TAX = "data/taxonomy/cluster_to_cluster_annotation_membership.csv"
MAP = "data/subclass_mapping.tsv"

# cluster_alias -> {level: term_name}
by_alias = defaultdict(dict)
with open(TAX, encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        by_alias[row["cluster_alias"]][row["cluster_annotation_term_set_name"]] = \
            row["cluster_annotation_term_name"]

subclass_to_class = {}
for levels in by_alias.values():
    sc, cl = levels.get("subclass"), levels.get("class")
    if sc and cl:
        subclass_to_class.setdefault(sc, cl)

has_atac = {}
with open(MAP, encoding="utf-8") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        has_atac[row["rna_subclass"]] = bool(row["atac_bed"])

tot = defaultdict(int)
gap = defaultdict(int)
for sc, cl in subclass_to_class.items():
    tot[cl] += 1
    if not has_atac.get(sc, False):
        gap[cl] += 1

print(f"{'class':46s} {'subcl':>6s} {'noATAC':>7s} {'%gap':>6s}")
print("-" * 70)
rows = sorted(tot.items(), key=lambda kv: (-gap[kv[0]], -kv[1]))
for cl, n in rows:
    g = gap[cl]
    flag = "  <<<" if g and g / n >= 0.5 else ""
    print(f"{cl:46s} {n:6d} {g:7d} {100*g/n:5.0f}%{flag}")

print("-" * 70)
print(f"{'TOTAL':46s} {sum(tot.values()):6d} {sum(gap.values()):7d} "
      f"{100*sum(gap.values())/sum(tot.values()):5.0f}%")

full = [cl for cl, n in tot.items() if gap[cl] == 0]
heavy = [cl for cl, n in tot.items() if n and gap[cl] / n >= 0.5]
print(f"\nclasses with FULL ATAC coverage : {len(full)}/{len(tot)}")
print(f"classes >=50% missing           : {len(heavy)}")
for cl in sorted(heavy):
    print(f"  {cl}  ({gap[cl]}/{tot[cl]})")
