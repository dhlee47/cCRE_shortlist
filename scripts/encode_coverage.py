"""Phase 0 check: ENCODE mouse H3K27ac tissue coverage, and whether matched
RNA-seq exists on the same biosamples.

X-concordance (SPEC 4, stage 2) correlates element H3K27ac signal against gene X
expression across tissues. It is only meaningful if enough tissues carry BOTH
assays. This script counts them.
"""
import collections
import json
import sys
import urllib.parse

import requests

BASE = "https://www.encodeproject.org/search/"
FIELDS = [
    "accession",
    "assay_title",
    "target.label",
    "biosample_ontology.term_name",
    "biosample_ontology.classification",
    "biosample_summary",
    "assembly",
    "replicates.library.biosample.age",
    "replicates.library.biosample.age_units",
    "replicates.library.biosample.life_stage",
    "replicates.library.biosample.donor.accession",
]


def query(**kw):
    params = [("type", "Experiment"), ("status", "released"),
              ("limit", "all"), ("format", "json")]
    params += [("field", f) for f in FIELDS]
    for k, v in kw.items():
        k = k.replace("__", ".")
        for item in (v if isinstance(v, list) else [v]):
            params.append((k, item))
    url = BASE + "?" + urllib.parse.urlencode(params)
    r = requests.get(url, headers={"Accept": "application/json"}, timeout=180)
    r.raise_for_status()
    return r.json().get("@graph", [])


def summarize(exp):
    reps = exp.get("replicates") or []
    ages, units, stages = set(), set(), set()
    for rep in reps:
        bs = ((rep.get("library") or {}).get("biosample") or {})
        if bs.get("age"):
            ages.add(str(bs["age"]))
        if bs.get("age_units"):
            units.add(bs["age_units"])
        if bs.get("life_stage"):
            stages.add(bs["life_stage"])
    return {
        "accession": exp.get("accession"),
        "tissue": (exp.get("biosample_ontology") or {}).get("term_name"),
        "classification": (exp.get("biosample_ontology") or {}).get("classification"),
        "assay": exp.get("assay_title"),
        "age": ",".join(sorted(ages)),
        "age_units": ",".join(sorted(units)),
        "life_stage": ",".join(sorted(stages)),
        "assembly": ",".join(exp.get("assembly") or []),
        "summary": exp.get("biosample_summary", ""),
    }


def is_adult(rec):
    if "adult" in rec["life_stage"]:
        return True
    if rec["age_units"] == "week":
        try:
            return max(float(a) for a in rec["age"].split(",") if a) >= 7
        except ValueError:
            return False
    return False


def main():
    org = "Mus musculus"
    print("querying ENCODE ...")

    ac = [summarize(e) for e in query(
        assay_title="Histone ChIP-seq",
        target__label="H3K27ac",
        replicates__library__biosample__donor__organism__scientific_name=org,
        biosample_ontology__classification="tissue",
    )]
    rna = [summarize(e) for e in query(
        assay_title=["polyA plus RNA-seq", "total RNA-seq", "polyA minus RNA-seq"],
        replicates__library__biosample__donor__organism__scientific_name=org,
        biosample_ontology__classification="tissue",
    )]
    print(f"H3K27ac tissue experiments : {len(ac)}")
    print(f"RNA-seq  tissue experiments: {len(rna)}")

    def tissues(recs, adult_only):
        out = collections.defaultdict(set)
        for r in recs:
            if adult_only and not is_adult(r):
                continue
            if r["tissue"]:
                out[r["tissue"]].add(r["accession"])
        return out

    for label, adult_only in (("ALL AGES", False), ("ADULT ONLY", True)):
        ta, tr = tissues(ac, adult_only), tissues(rna, adult_only)
        both = sorted(set(ta) & set(tr))
        print("\n" + "=" * 68)
        print(f"{label}")
        print("=" * 68)
        print(f"  tissues with H3K27ac      : {len(ta)}")
        print(f"  tissues with RNA-seq      : {len(tr)}")
        print(f"  tissues with BOTH         : {len(both)}")
        print(f"\n  {'tissue':34s} {'H3K27ac':>8s} {'RNA':>5s}")
        for t in both:
            print(f"  {t:34s} {len(ta[t]):8d} {len(tr[t]):5d}")
        only_ac = sorted(set(ta) - set(tr))
        if only_ac:
            print(f"\n  H3K27ac but no RNA-seq ({len(only_ac)}): {', '.join(only_ac)}")

    with open("data/encode_coverage.json", "w", encoding="utf-8") as fh:
        json.dump({"h3k27ac": ac, "rnaseq": rna}, fh, indent=1)
    print("\nwrote data/encode_coverage.json")


if __name__ == "__main__":
    sys.exit(main())
