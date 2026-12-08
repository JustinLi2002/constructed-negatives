#!/usr/bin/env bash
# Phase 0 downloads for the VEP domain (approved by Justin 2026-12-01: items 1-6).
# Each source goes into its own folder under data/. Verification: scripts/verify_downloads.py.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
D="$ROOT/data"
LOG="$ROOT/work/download_log.tsv"
printf "item\tfile\turl\thttp_code\tbytes\tseconds\tfinished_utc\n" > "$LOG"

get() {  # item, destination folder, url
  local item="$1" dest="$2" url="$3"
  local name t0 code
  name="$(basename "${url%%\?*}")"
  [ "$name" = "content" ] && name="$(basename "$(dirname "$url")")"
  t0=$(date +%s)
  code=$(curl -L --fail --retry 3 --retry-delay 10 -sS -A "Mozilla/5.0" \
         -w "%{http_code}" -o "$D/$dest/$name" "$url")
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$item" "$dest/$name" "$url" "$code" \
    "$(stat -c %s "$D/$dest/$name" 2>/dev/null || echo NA)" "$(( $(date +%s) - t0 ))" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
  echo "done item $item: $dest/$name (HTTP $code)"
}

get 1 clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.md5
get 1 clinvar https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
get 3 esm1b_benchmark https://raw.githubusercontent.com/ntranoslab/esm-variants/main/benchmarks/ClinVar_gnomAD_benchmark_with_predictions.csv
get 4 proteingym_clinical https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/clinical_ProteinGym_substitutions.zip
get 5 proteingym_scores https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/zero_shot_clinical_substitutions_scores.zip
get 2 alphamissense https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz
get 6 revel https://zenodo.org/api/records/7072866/files/revel-v1.3_all_chromosomes.zip/content
echo "all done"
