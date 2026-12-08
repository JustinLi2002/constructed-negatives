#!/usr/bin/env bash
# GO phase 0 downloads, approved by Justin on 2026-12-01: G1, G2, G4 (G3 deferred).
# G4 is the ontology release public on 2023-12-04 (GO release 2023-11-15), as instructed.
# Each source goes into its own folder under data/.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
D="$ROOT/data"
LOG="$ROOT/work/download_log.tsv"
printf "item\tfile\turl\thttp_code\tbytes\tfinished_utc\n" > "$LOG"

get() {  # item, destination folder, url
  local item="$1" dest="$2" url="$3" name code
  name="$(basename "$url")"
  code=$(curl -L --fail --retry 3 --retry-delay 10 -sS -A "Mozilla/5.0" -w "%{http_code}" \
         -o "$D/$dest/$name" "$url")
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$item" "$dest/$name" "$url" "$code" \
    "$(stat -c %s "$D/$dest/$name" 2>/dev/null || echo NA)" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
  echo "done $item: $dest/$name (HTTP $code)"
}

get G1 goa_248_current https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz
get G2 goa_220 https://ftp.ebi.ac.uk/pub/databases/GO/goa/old/HUMAN/goa_human.gaf.220.gz
get G4 go_obo_20231115 https://release.geneontology.org/2023-11-15/ontology/go-basic.obo
