"""Print the structure of each phase 0 input (columns, a few rows, label counts).

Usage: python -I inspect_inputs.py <project_root>
Looks only at structure and label composition; computes no predictor performance.
"""
import collections
import csv
import gzip
import io
import os
import sys
import zipfile

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = os.path.join(sys.argv[1], "data")


def head(title, lines):
    print(f"\n######## {title}")
    for ln in lines:
        print("  " + ln[:300])


# 1. ClinVar VCF: INFO definitions and two records.
vcf = os.path.join(D, "clinvar/clinvar.vcf.gz")
info, recs = [], []
with gzip.open(vcf, "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("##INFO"):
            info.append(line.strip())
        elif line.startswith("#CHROM"):
            recs.append(line.strip())
        elif not line.startswith("#"):
            recs.append(line.strip())
            if len(recs) >= 3:
                break
head("ClinVar INFO fields", [i.split(",Description=")[0] + " | " + i.split("Description=")[1][:120] for i in info])
head("ClinVar first records", recs)

# 2. AlphaMissense: comment lines, header and two rows.
am = os.path.join(D, "alphamissense/AlphaMissense_hg38.tsv.gz")
out = []
with gzip.open(am, "rt", encoding="utf-8", errors="replace") as f:
    for i, line in enumerate(f):
        out.append(line.rstrip("\n"))
        if i >= 6:
            break
head("AlphaMissense first lines", out)

# 3. ESM1b benchmark CSV: columns, rows, label composition.
esm = os.path.join(D, "esm1b_benchmark/ClinVar_gnomAD_benchmark_with_predictions.csv")
with open(esm, encoding="utf-8", errors="replace", newline="") as f:
    r = csv.reader(f)
    cols = next(r)
    rows = list(r)
head("ESM1b benchmark columns", [", ".join(cols)])
head("ESM1b benchmark first rows", [", ".join(x) for x in rows[:3]])
print(f"  rows: {len(rows):,}")
for c in cols:
    vals = [x[cols.index(c)] for x in rows]
    distinct = set(vals)
    if 1 < len(distinct) <= 12:
        print(f"  {c}: {collections.Counter(vals).most_common()}")

# 4-6. Zip archives: list members; show the first lines of up to two text members.
for rel in ("proteingym_clinical/clinical_ProteinGym_substitutions.zip",
            "proteingym_scores/zero_shot_clinical_substitutions_scores.zip",
            "revel/revel-v1.3_all_chromosomes.zip"):
    z = zipfile.ZipFile(os.path.join(D, rel))
    infos = z.infolist()
    files = [i for i in infos if not i.is_dir()]
    tot = sum(i.file_size for i in files)
    head(f"{rel}: {len(files)} files, {tot / 1e6:,.1f} MB uncompressed",
         [f"{i.file_size:>12,}  {i.filename}" for i in files[:8]] + (["..."] if len(files) > 8 else []))
    dirs = collections.Counter(os.path.dirname(i.filename) for i in files)
    print("  folders:", dirs.most_common(6))
    shown = 0
    for i in files:
        if i.filename.lower().endswith((".csv", ".tsv", ".txt")) and shown < 2:
            with z.open(i) as fh:
                t = io.TextIOWrapper(fh, encoding="utf-8", errors="replace")
                lines = [next(t, "").rstrip("\n") for _ in range(3)]
            head(f"first lines of {i.filename}", lines)
            shown += 1
