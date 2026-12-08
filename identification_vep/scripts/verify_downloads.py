"""Verify phase 0 downloads and write DOWNLOADS.tsv at the project root.

Usage: python -I verify_downloads.py <project_root>
Checks size and the checksum each source publishes (ClinVar .md5 file, Zenodo md5,
GitHub git-blob sha1). ProteinGym publishes no checksum, so only the size from the
server's Content-Length (recorded before download) is checked. Records md5 and
sha256 of every file so later runs can confirm the inputs are unchanged.
"""
import csv
import gzip
import hashlib
import os
import sys

ROOT = sys.argv[1]
D = os.path.join(ROOT, "data")

# item, relative path, expected bytes, (kind, expected digest) or None, licence, source
EXPECTED = [
    ("1", "clinvar/clinvar.vcf.gz", 201641562, ("md5file", "clinvar/clinvar.vcf.gz.md5"),
     "public domain (NCBI)", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"),
    ("2", "alphamissense/AlphaMissense_hg38.tsv.gz", 642961469, ("md5", "9fd167735f16a1b87da6eb3e4c25fcb5"),
     "CC BY 4.0", "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz (= Zenodo 10813168)"),
    ("3", "esm1b_benchmark/ClinVar_gnomAD_benchmark_with_predictions.csv", 13087616,
     ("gitblob", "f874acc277bfa7f4c03096c6cec6f0cd7ffbdb13"), "MIT",
     "https://github.com/ntranoslab/esm-variants/blob/main/benchmarks/ClinVar_gnomAD_benchmark_with_predictions.csv"),
    ("4", "proteingym_clinical/clinical_ProteinGym_substitutions.zip", 3356697, None, "MIT",
     "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/clinical_ProteinGym_substitutions.zip"),
    ("5", "proteingym_scores/zero_shot_clinical_substitutions_scores.zip", 13241411, None, "MIT",
     "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/zero_shot_clinical_substitutions_scores.zip"),
    ("6", "revel/revel-v1.3_all_chromosomes.zip", 667102707, ("md5", "3ea2bc33e6b5455fc7e9899da863b5fe"),
     "free for non-commercial use", "Zenodo 7072866"),
]


def digests(path, size):
    md5, sha = hashlib.md5(), hashlib.sha256()
    blob = hashlib.sha1(b"blob %d\0" % size)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            md5.update(chunk)
            sha.update(chunk)
            blob.update(chunk)
    return md5.hexdigest(), sha.hexdigest(), blob.hexdigest()


rows = []
for item, rel, nbytes, check, licence, source in EXPECTED:
    p = os.path.join(D, rel)
    if not os.path.exists(p):
        rows.append([item, rel, source, "", "", "", "MISSING", licence])
        print(f"item {item}: MISSING {rel}")
        continue
    size = os.path.getsize(p)
    md5, sha, blob = digests(p, size)
    ok = size == nbytes
    how = "size"
    if check:
        kind, val = check
        if kind == "md5file":
            val = open(os.path.join(D, val), encoding="ascii").read().split()[0].lower()
            kind = "md5"
        got = md5 if kind == "md5" else blob
        ok = ok and got == val
        how = f"size+{kind}"
    status = ("verified " if ok else "FAILED ") + how
    rows.append([item, rel, source, size, md5, sha, status, licence])
    print(f"item {item}: {status}  {size:,} B  {rel}")

with open(os.path.join(ROOT, "DOWNLOADS.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["item", "file", "source", "bytes", "md5", "sha256", "check", "licence"])
    w.writerows(rows)

# Record the ClinVar release date from the VCF header.
vcf = os.path.join(D, "clinvar/clinvar.vcf.gz")
if os.path.exists(vcf):
    with gzip.open(vcf, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("##"):
                break
            if line.startswith(("##fileDate", "##source", "##reference")):
                print("ClinVar header:", line.strip())
