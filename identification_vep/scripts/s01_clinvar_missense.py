"""Parse the ClinVar GRCh38 VCF into a missense SNV table and a Mendelian-gene list.

Usage: python -I s01_clinvar_missense.py <project_root>
Outputs (work/):
  clinvar_missense_snv.tsv.gz  one row per missense SNV record
  mendelian_genes.txt          genes with >=1 single-gene P/LP record (any variant type, >=1 star)
  s01_summary.txt              counts by class and stars
"""
import collections
import gzip
import os
import sys

ROOT = sys.argv[1]
VCF = os.path.join(ROOT, "data", "clinvar", "clinvar.vcf.gz")
OUT = os.path.join(ROOT, "work")

P_SET = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
B_SET = {"Benign", "Likely_benign", "Benign/Likely_benign"}
STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
}


def classify(clnsig):
    primary = clnsig.split("|")[0]
    if primary in P_SET:
        return "P"
    if primary in B_SET:
        return "B"
    if primary == "Uncertain_significance":
        return "VUS"
    if primary.startswith("Conflicting"):
        return "CONF"
    return "OTHER"


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


cols = ["chrom", "pos", "ref", "alt", "vid", "gene", "n_genes", "clnsig", "cls", "stars",
        "revstat", "af_exac", "af_esp", "af_tgp", "af_max", "mc_other"]
summary = collections.Counter()
mendelian = set()
n_total = 0
with gzip.open(VCF, "rt", encoding="utf-8") as f, \
        gzip.open(os.path.join(OUT, "clinvar_missense_snv.tsv.gz"), "wt", encoding="utf-8") as out:
    out.write("\t".join(cols) + "\n")
    for line in f:
        if line.startswith("#"):
            continue
        n_total += 1
        chrom, pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")
        d = {}
        for kv in info.split(";"):
            k, _, v = kv.partition("=")
            d[k] = v
        clnsig = d.get("CLNSIG", "")
        cls = classify(clnsig) if clnsig else "NONE"
        revstat = d.get("CLNREVSTAT", "")
        stars = STARS.get(revstat, 0)
        genes = [g.split(":")[0] for g in d.get("GENEINFO", "").split("|") if g]
        if cls == "P" and stars >= 1 and len(genes) == 1:
            mendelian.add(genes[0])
        mc = d.get("MC", "")
        if d.get("CLNVC") != "single_nucleotide_variant" or "missense_variant" not in mc:
            continue
        others = sorted({m.split("|")[1] for m in mc.split(",") if "|" in m} - {"missense_variant"})
        afs = [fnum(d.get(k)) for k in ("AF_EXAC", "AF_ESP", "AF_TGP")]
        known = [a for a in afs if a is not None]
        af_max = max(known) if known else None
        row = [chrom, pos, ref, alt, vid, genes[0] if genes else "", str(len(genes)), clnsig, cls,
               str(stars), revstat] + ["" if a is None else repr(a) for a in afs] + \
              ["" if af_max is None else repr(af_max), ",".join(others)]
        out.write("\t".join(row) + "\n")
        summary[(cls, stars)] += 1

with open(os.path.join(OUT, "mendelian_genes.txt"), "w", encoding="utf-8") as g:
    g.write("\n".join(sorted(mendelian)) + "\n")

lines = [f"ClinVar records read: {n_total:,}", f"missense SNV records: {sum(summary.values()):,}",
         f"Mendelian genes (single-gene P/LP, >=1 star, any variant type): {len(mendelian):,}", "",
         "class x stars (missense SNVs):"]
for cls in ("P", "B", "VUS", "CONF", "OTHER", "NONE"):
    parts = [f"{s}*={summary[(cls, s)]:,}" for s in range(5) if summary[(cls, s)]]
    lines.append(f"  {cls:5s} total={sum(summary[(cls, s)] for s in range(5)):>9,}  " + "  ".join(parts))
open(os.path.join(OUT, "s01_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
