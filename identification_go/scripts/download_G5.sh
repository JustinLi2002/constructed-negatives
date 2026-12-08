#!/usr/bin/env bash
# G5 substitute approved 2026-12-01: GOA human GPI release 220 (same release as the baseline GAF).
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
URL=https://ftp.ebi.ac.uk/pub/databases/GO/goa/old/HUMAN/goa_human.gpi.220.gz
OUT="$ROOT/data/goa_gpi_220/goa_human.gpi.220.gz"
LOG="$ROOT/work/download_log_G5.tsv"
code=$(curl -L --fail --retry 3 --retry-delay 10 -sS -A "Mozilla/5.0" -w "%{http_code}" -o "$OUT" "$URL")
printf "item\tfile\turl\thttp_code\tbytes\tfinished_utc\n" > "$LOG"
printf "G5\tgoa_gpi_220/goa_human.gpi.220.gz\t%s\t%s\t%s\t%s\n" "$URL" "$code" "$(stat -c %s "$OUT")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
echo "G5 HTTP $code, $(stat -c %s "$OUT") bytes"
