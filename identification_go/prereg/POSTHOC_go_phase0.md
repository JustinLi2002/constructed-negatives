# GO phase 0: analyses added after the results were seen

Each entry is a diagnostic chosen after g02's outputs existed. None changes the
pre-registered main analysis.

1. 2026-12-01, after g02 ran 18:43–18:44Z. **UniProt-assigned EXP lines.**
   - The follow-up GAF has 14,049 UniProt-assigned EXP lines, against 5 at baseline. They
     are mostly CC: nucleus, cytoplasm, plasma membrane and so on. 12,851 of them are dated
     after 2023-12-04.
   - Only 1,749 of their 8,627 distinct direct protein–term pairs lacked a direct baseline
     annotation.
   - If these lines reflect a change in UniProt's export of earlier curation, some "gains"
     record database practice rather than new findings.
   - Check: g02 rerun unchanged on the follow-up GAF without these lines
     (`scripts/g03_posthoc_filter_t1.py`, output prefix `g02_gpi_noUPEXP`).
