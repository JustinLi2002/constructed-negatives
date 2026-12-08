# GO phase 0: implementation details fixed before any counts

Written 2026-12-01 after the pre-registration (`PREREG_go_phase0.md`, sha256 9ececaa2…,
18:11:02Z) and before any region count or follow-up outcome was computed. State of the
work at that point:

- The 2023-11-15 ontology and the baseline GAF (release 220) had been parsed
  (`scripts/g01_parse.py`, `work/g01_summary_t0.txt`).
- The counting script (`scripts/g02_counts.py`) had been checked against hand-computed
  values on a toy ontology.
- The follow-up GAF (release 248) had been opened only to read its header.

This note adds detail where the pre-registration leaves a choice open. It changes no
definition in it. The scripts and this note are hashed together in
`IMPLEMENTATION_go_phase0.sha256`.

1. **Namespace.** An annotation's namespace is that of its mapped term in the 2023-11-15
   ontology. The GAF aspect column agrees on every baseline line.
2. **Universe.**
   - Canonical human UniProtKB entries of the GPI: no parent entry and no isoform suffix.
   - If the GPI is used, the counts are also reported with the universe limited to GPI
     entries present in the baseline GAF. This removes proteins that had no annotation of
     any kind at baseline; under every rule, all of their pairs fall in U.
   - Lines for proteins outside the universe are ignored and counted.
3. **Propagation.**
   - Closure over `is_a` and `part_of` within the namespace. go-basic.obo has no
     cross-namespace edges of these two types, as the parse confirmed.
   - Other relationship types, such as regulates, are not used.
   - The roots are the three terms without parents.
4. **ND lines.** The "any" set includes ND lines, which annotate a root and mean that no
   data were found, as the pre-registration's definition reads. Proteins that are
   SB-eligible only through ND are counted as a diagnostic.
5. **SIB.**
   - The direct parents of t are its `is_a` and `part_of` parents.
   - A protein is eligible if it has a propagated non-IEA annotation (NOT lines excluded)
     to at least one of them.
   - Eligibility applies only within the baseline-unannotated pairs of t.
6. **Depth T = 1** is identical to SB-exp by construction and is reported once, as SB-exp.
7. **The variant baseline** (experimental set at t0) is computed for every rule.
8. **Pooling** sums numerators and denominators over terms (pair level), by namespace and
   over all three.
9. **Diagnostics.** None of these changes the outcome:
   - gained pairs whose supporting follow-up experimental lines are all dated on or before
     2023-12-04 (GAF date column), for example remapped or late-imported annotations;
   - baseline-unannotated pairs with a NOT annotation at follow-up to t or to an ancestor
     of t;
   - universe proteins with no follow-up line at all;
   - follow-up experimental lines dropped because their term is absent from the
     2023-11-15 ontology.
10. **Known limitations.**
    - Both GAFs are GOA's redundancy-filtered files, as their headers state.
    - Terms created after 2023-11-15 cannot receive gains, so their annotations add
      nothing to their ancestors either. Every proportion is therefore a lower bound in
      both regions.
