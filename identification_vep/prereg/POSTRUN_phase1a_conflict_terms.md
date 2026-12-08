# Phase 1a correction to the descriptive breakdown of conflicting classifications

This correction was made after the first run on the real data on 2026-12-01.
The original pre-registration, frozen scripts, and their outputs are preserved.

The s07 parser removed the terminal count from `Likely_benign_(2)` but left
the underscore. Its exact match for `Likely_benign` then failed. The toy VCF
had represented the count as `Likely_benign(2)`. Only the descriptive
subclassification of records already labelled CONF uses this field. The eight
follow-up categories, the B/LB endpoint, both denominators, and s08 use separate fields.

Run `python scripts/s07_conflict_terms_correction.py .` from the project root
after s07. The corrected counts for the primary cohort are in
`work/s07_conflict_counts_corrected.tsv`. For individual records, use
`conf_side_corrected` in `work/s07_conflict_terms_corrected.tsv.gz`, joined by
VariationID (`vid`), in place of the original s07 `conf_side` column.
The corrected counts sum to the frozen main table's conflict totals within each region.

Correction script SHA-256: `5ce1d981186c09c5b329c1adb742012a21836ef987564d559993d078cc016374`.
