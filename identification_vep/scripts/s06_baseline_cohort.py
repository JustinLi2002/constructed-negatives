"""VEP phase 1a, step 1: parse the baseline ClinVar release (2023-12-03).

Pre-registration: prereg/PREREG_phase1a_vus_cohort.md (sha256 in prereg/PREREG_phase1a.sha256).
Usage: python -I s06_baseline_cohort.py <project_root>
Input: data/clinvar_20231203/clinvar_20231203.vcf.gz
Outputs (work/):
  s06_baseline_missense_snv.tsv.gz  every baseline missense SNV record (s01 columns + vid_dup)
  s06_revstat_baseline.tsv          CLNREVSTAT values over all records: count and mapped stars
  s06_summary.txt
Parsing, classify() and the star map are copied unchanged from s01. Reads no follow-up data.
"""
import collections
import gzip
import os
import sys

ROOT = sys.argv[1]
VCF = os.path.join(ROOT, "data", "clinvar_20231203", "clinvar_20231203.vcf.gz")
OUT = os.path.join(ROOT, "work")

# ---- copied unchanged from s01 ----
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
# ---- end of the s01 copy ----


def stratum(af):
    if af is None or af <= 0:
        return 0
    for k, hi in enumerate((1e-4, 1e-3, 1e-2, 5e-2), start=1):
        if af <= hi:
            return k
    return 5


cols = ["chrom", "pos", "ref", "alt", "vid", "gene", "n_genes", "clnsig", "cls", "stars",
        "revstat", "af_exac", "af_esp", "af_tgp", "af_max", "mc_other"]
rows = []
summary = collections.Counter()
revstat_n = collections.Counter()
vid_n = collections.Counter()
n_total = 0
with gzip.open(VCF, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        n_total += 1
        chrom, pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")
        vid_n[vid] += 1
        d = {}
        for kv in info.split(";"):
            k, _, v = kv.partition("=")
            d[k] = v
        clnsig = d.get("CLNSIG", "")
        cls = classify(clnsig) if clnsig else "NONE"
        revstat = d.get("CLNREVSTAT", "")
        revstat_n[revstat] += 1
        stars = STARS.get(revstat, 0)
        genes = [g.split(":")[0] for g in d.get("GENEINFO", "").split("|") if g]
        mc = d.get("MC", "")
        if d.get("CLNVC") != "single_nucleotide_variant" or "missense_variant" not in mc:
            continue
        others = sorted({m.split("|")[1] for m in mc.split(",") if "|" in m} - {"missense_variant"})
        afs = [fnum(d.get(k)) for k in ("AF_EXAC", "AF_ESP", "AF_TGP")]
        known = [a for a in afs if a is not None]
        af_max = max(known) if known else None
        rows.append([chrom, pos, ref, alt, vid, genes[0] if genes else "", str(len(genes)), clnsig, cls,
                     str(stars), revstat] + ["" if a is None else repr(a) for a in afs] +
                    ["" if af_max is None else repr(af_max), ",".join(others)])
        summary[(cls, stars)] += 1

dups = {v for v, n in vid_n.items() if n > 1}
with gzip.open(os.path.join(OUT, "s06_baseline_missense_snv.tsv.gz"), "wt", encoding="utf-8") as out:
    out.write("\t".join(cols + ["vid_dup"]) + "\n")
    for r in rows:
        out.write("\t".join(r + ["1" if r[4] in dups else "0"]) + "\n")

with open(os.path.join(OUT, "s06_revstat_baseline.tsv"), "w", encoding="utf-8") as g:
    g.write("revstat\trecords\tstars\tin_star_map\n")
    for rv, n in revstat_n.most_common():
        g.write(f"{rv}\t{n}\t{STARS.get(rv, 0)}\t{int(rv in STARS)}\n")

# Cohort description (baseline only).
coh = collections.Counter()
zero = collections.Counter()
by_k = collections.Counter()
n_dup_coh = 0
for r in rows:
    if r[8] != "VUS":
        continue
    af = None if r[14] == "" else float(r[14])
    region = "O" if (af is not None and af > 0.01) else "U"
    if r[4] in dups:
        n_dup_coh += int(r[9]) >= 1
        continue
    if int(r[9]) >= 1:
        coh[region] += 1
        by_k[stratum(af)] += 1
    else:
        zero[region] += 1

lines = [f"Baseline release: {VCF}",
         f"ClinVar records read: {n_total:,}; distinct VariationIDs: {len(vid_n):,}; "
         f"VariationIDs on more than one line: {len(dups):,}",
         f"missense SNV records: {len(rows):,}", "",
         "class x stars (missense SNVs):"]
for cls in ("P", "B", "VUS", "CONF", "OTHER", "NONE"):
    parts = [f"{s}*={summary[(cls, s)]:,}" for s in range(5) if summary[(cls, s)]]
    lines.append(f"  {cls:5s} total={sum(summary[(cls, s)] for s in range(5)):>9,}  " + "  ".join(parts))
lines += ["",
          f"Cohort (missense SNV, VUS, >=1 star, VariationID unique): {coh['O'] + coh['U']:,}",
          f"  O (baseline af_max > 1%, R1-eligible): {coh['O']:,}",
          f"  U (af_max <= 1% or no record, excluded by R1): {coh['U']:,}",
          f"  excluded as duplicated VariationIDs: {n_dup_coh:,}",
          "  baseline strata: " + ", ".join(f"k{k}={by_k[k]:,}" for k in range(6)),
          f"Baseline VUS with 0 stars (outside the cohort): O {zero['O']:,}, U {zero['U']:,}",
          "",
          "CLNREVSTAT values outside the star map (all records; counted as 0 stars):"]
for rv, n in revstat_n.most_common():
    if rv not in STARS:
        lines.append(f"  {rv or '(absent)'}: {n:,}")
open(os.path.join(OUT, "s06_summary.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
