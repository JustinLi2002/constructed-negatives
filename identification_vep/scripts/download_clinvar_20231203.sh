#!/usr/bin/env bash
# Approved 2026-12-01: ClinVar GRCh38 VCF of 2023-12-03 (baseline of the VEP time split) and its MD5.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BASE=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2023
D="$ROOT/data/clinvar_20231203"
LOG="$ROOT/work/download_log_clinvar_20231203.tsv"
printf "file\turl\thttp_code\tbytes\tfinished_utc\n" > "$LOG"
for f in clinvar_20231203.vcf.gz clinvar_20231203.vcf.gz.md5; do
  code=$(curl -L --fail --retry 3 --retry-delay 10 -sS -A "Mozilla/5.0" -w "%{http_code}" -o "$D/$f" "$BASE/$f")
  printf "%s\t%s\t%s\t%s\t%s\n" "$f" "$BASE/$f" "$code" "$(stat -c %s "$D/$f")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
  echo "$f HTTP $code $(stat -c %s "$D/$f") bytes"
done
