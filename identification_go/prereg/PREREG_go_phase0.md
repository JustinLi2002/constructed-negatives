# GO domain, phase 0: pre-registration (counting only, no models)

Written 2026-12-01 before any annotation counts were computed. Only file headers had
been read at that point. Later changes are added below as dated amendments; the original
text stays as written.

## Question

For a named negative-eligibility rule, what proportion of protein–term pairs that are
unannotated at baseline acquire an experimental positive annotation during follow-up?
This is reported separately for the rule's eligible region (O) and its excluded region
(U).

How to read the result:

- A pair that gains a positive annotation reveals that treating it as a negative at
  baseline would have been a mislabel.
- A pair still unannotated at the end of follow-up is **unknown**, not a confirmed
  negative.
- The proportion is therefore a lower bound on mislabelling in each region. It does not
  recover the true-negative AUROC of U.
- Youngs et al. 2014 tracked false negatives across two GO versions in the same way.

## Data

- **Baseline (t0):**
  - GOA human GAF release 220, generated 2023-12-04 (it cites go-plus 2023-11-06).
  - GO ontology `go-basic.obo` release 2023-11-15, the release public on 2023-12-04.
    This ontology fixes the term set and the hierarchy for both time points.
- **Follow-up (t1):** GOA human GAF release 248, generated 2026-11-30, used only to find
  annotations added later.
- **Protein universe:** the GOA human GPI file from release 220, if approved (decision
  pending). The GAF header states that proteins without GO annotation are absent from the
  GAF, so the universe cannot be taken from it. If the GPI is not approved, the fallback
  is every protein in GAF 220, and the omission of unannotated proteins is stated as a
  limitation.

## Definitions

**Terms**
- Non-obsolete terms of the 2023-11-15 ontology, analysed separately by namespace (BP,
  MF, CC).
- Propagation follows `is_a` and `part_of` edges to ancestors within the same namespace.

**Annotation sets**
- "Any": GAF lines without a NOT qualifier, all evidence codes including IEA.
- "Experimental": evidence codes EXP, IDA, IPI, IMP, IGI, IEP, HTP, HDA, HMP, HGI and
  HEP, without NOT.
- GO identifiers that are an `alt_id` are mapped to the primary term. Obsolete terms with
  `replaced_by` are mapped to the replacement.
- At t1, annotations to terms absent from the t0 ontology are dropped. Their number is
  reported.

**Pairs and outcome**
- *Baseline-unannotated pair* (the denominator unit): protein p in the universe and term
  t in the term set, with no "any" annotation to t or a descendant at t0. This follows
  NoGO, whose negatives exclude proteins annotated to the function, IEA included.
- *Variant:* use the experimental set at t0 instead.
- *Outcome:* the pair has an experimental annotation to t or a descendant at t1.
- Pairs carrying an explicit NOT annotation for t at t1 are counted descriptively.

## Rules (O = eligible pairs, U = all other baseline-unannotated pairs)

- **Primary, same branch (SB).** Source: the restriction of Youngs et al. 2013
  (ALBias/ALBNeg), as described in Youngs et al. 2014 (NoGO): a protein must already
  have an annotation in the same GO branch as the term to be chosen as a negative.
  - "Branch" means the namespace of t.
  - Eligibility uses the "any" set, NoGO's convention.
  - Variant SB-exp: eligibility uses the experimental set.
- **Secondary named rule, sibling (SIB).** Source: Cesa-Bianchi & Valentini 2010, the
  baseline in Youngs et al. 2014.
  - O: p is annotated to a direct parent of t (non-IEA codes, as NoGO describes this
    heuristic) and not to t.
  - NoGO's fallback for terms with no eligible protein (all non-positive proteins) is not
    used to define regions. The number of such terms is reported.
- **Sensitivity, self-defined depth thresholds.** O: p has at least T distinct
  directly-annotated experimental terms in the namespace of t at t0, for T = 1, 3 and 10.

## Term sets

- **Primary:** terms with 3 to 300 annotated proteins at t0 ("any" set, after
  propagation), following NoGO's category-size window. NoGO's extra restriction to terms
  that gained annotations during the holdout is not applied, because it conditions on
  the outcome.
- **Sensitivity:** all non-root terms with at least one annotated protein at t0.

## Reporting

For each rule, by namespace and pooled, report for O and for U:

- the denominator (pairs), the numerator (pairs that gained) and the proportion;
- proteins and terms involved;
- W, the share of baseline-unannotated pairs in U;
- the U/O ratio of proportions;
- the share of all gained pairs that fall in U.

Counts are exact. Pairs are not independent, so no p-values are given. Whether GO enters
the main text is the author's decision after seeing these counts; no threshold is
pre-specified.

## Amendments

(none)
