# VEP phase 1a: time-split cohort of missense VUS (ClinVar 2023-12-03 to 2026-11-29)

Written 2026-12-01 (time in `PREREG_phase1a.sha256`). At that point the baseline release
had been downloaded and verified, but no record in it had been counted, and no baseline
record had been looked up in the follow-up release. `PREREG_phase0.md` and
`PREREG_phase0b_vus_target.md` are unchanged.

## What had already been seen

- **Baseline release:** `data/clinvar_20231203/clinvar_20231203.vcf.gz`, 85,063,612 bytes.
  - Its MD5 (6b34d1527462ddf074535fdb7cd78bb8) equals the MD5 NCBI publishes beside it.
  - Only the header had been read: fileDate 2023-12-03, GRCh38, and the INFO definitions
    of CLNSIG, CLNREVSTAT, CLNSIGCONF, CLNVC, MC, GENEINFO, AF_EXAC, AF_ESP and AF_TGP.
- **Follow-up release (fileDate 2026-11-29):** everything from phases 0 and 0b,
  including the coverage table: 73 of 2,159,013 missense VUS with at least one star had
  af_max > 1%.
- **Not seen:** baseline counts of any kind, and the follow-up classification of any
  baseline record.

## Question

Of the missense VUS registered at baseline, how many had a benign or likely benign
classification in the follow-up release? And in which region of R1 had they been at
baseline? The main table answers this with two denominators:

- **(a)** For each region, all baseline VUS in that region.
- **(b)** All baseline VUS that were B/LB at follow-up, pooled over both regions. The
  quantity is the share that R1 had excluded at baseline.

The two snapshots fix the classification at the start and at the end. They cannot date
the first change, and they miss changes that were reversed within the window.

## Data

- **Baseline:** ClinVar GRCh38 VCF of 2023-12-03 (`vcf_GRCh38/archive_2.0/2023`).
  - Its date matches the GO phase 0 baseline (GOA release 220, 2023-12-04).
  - Every phase 0 predictor was released before this date.
- **Follow-up:** the phase 0 ClinVar GRCh38 VCF of 2026-11-29.
- **Window:** 1,092 days, just under three years.

## Definitions (identical in both releases)

- **Record parsing** is copied unchanged from s01:
  - Missense SNV means CLNVC `single_nucleotide_variant` with `missense_variant` among
    the MC consequences.
  - **Class** comes from `classify()`, which reads the first CLNSIG term. The classes are:
    - P for Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic;
    - B for Benign, Likely benign or Benign/Likely benign;
    - VUS for Uncertain significance;
    - CONF for any term beginning with "Conflicting";
    - OTHER for any other term;
    - NONE when CLNSIG is absent.
  - **Stars** come from the s01 map of CLNREVSTAT:
    - practice guideline: 4;
    - expert panel: 3;
    - multiple submitters with no conflicts: 2;
    - single submitter, or conflicting classifications: 1;
    - any other value: 0.
  - Every distinct CLNREVSTAT value is reported with its count and mapped stars, for
    both releases.
- **Star threshold, fixed now:** at least one star at both ends.
- **af_max:** the largest of AF_EXAC, AF_ESP and AF_TGP in the record. It is missing when
  none of the three fields is present.
- **VariationID:** the VCF ID column.

## Cohort

- **Members:** every baseline record that is a missense SNV of class VUS with at least one
  star.
- **Duplicates:** a VariationID on more than one line of the baseline release is excluded
  from the cohort and counted.

## Region (R1, judged at baseline)

- **O (R1-eligible):** baseline af_max > 0.01.
- **U (excluded by R1):** baseline af_max ≤ 0.01, or no frequency record.
- **Baseline strata k0–k5** (descriptive only) are defined as in s03:
  - k0: no frequency record, or a reported 0;
  - k1: (0, 1e-4]; k2: (1e-4, 1e-3]; k3: (1e-3, 1e-2]; k4: (1e-2, 5e-2]; k5: > 5e-2.
- **Rules not used:** only R1 is analysed.
  - R2 is defined by the review level of benign records, so it does not apply to VUS at
    baseline.
  - R3 is not part of this phase.

## Linking

- **Primary:** match by VariationID against every record of the follow-up release,
  whatever its type or consequence annotation in that release.
- **Follow-up duplicates:** a VariationID that occurs on more than one follow-up line is
  treated as unmatched and counted.
- **Sensitivity S1:** a baseline record with no VariationID match is matched by GRCh38
  chrom-pos-ref-alt. If exactly one follow-up record has that key, its classification is
  used in a sensitivity version of tables (a) and (b).

## Follow-up categories

The categories are mutually exclusive and exhaustive:

1. **B/LB with at least one star.** This is the event.
2. B/LB with 0 stars.
3. P/LP with at least one star.
4. P/LP with 0 stars.
5. VUS, any review level.
6. Conflicting (CONF).
7. Other (class OTHER or NONE).
8. Unmatched.

Every category is a separate column of the main table. This includes the ones the
question singles out: still VUS (5), conflicting (6) and unmatched (8).

## Main table

- **Rows:** O, U and total.
- **Columns:** baseline VUS (n), the counts in categories 1–8, and the event proportion
  x/n.
- **(a)** p_O = x_O / n_O and p_U = x_U / n_U, with their ratio p_O / p_U and their
  difference p_O − p_U.
- **(b)** s_U = x_U / (x_O + x_U).
- **Intervals:**
  - **Gene-cluster bootstrap (primary)**, for p_O, p_U, p_O / p_U, p_O − p_U and s_U:
    - Clusters are genes, taken as the first GENEINFO symbol at baseline. A record
      without a gene is its own cluster.
    - Genes are resampled with replacement: 1,000 replicates, seed 20261203, percentile
      95% intervals.
    - The number of replicates in which each quantity is defined is reported.
  - **Clopper–Pearson 95% intervals** for p_O, p_U and s_U, as a variant-level reference
    that ignores clustering.

## Descriptive tables

- **By baseline stratum:** k0–k5 × follow-up category, with the event proportion in each
  stratum and each stratum's share of all events.
- **Conflicting records at follow-up**, split by the terms in CLNSIGCONF:
  - benign-side only (Benign, Likely benign or Benign/Likely benign, but no term
    beginning with Pathogenic or Likely pathogenic);
  - pathogenic-side only;
  - both;
  - neither.
- **Other:** the first CLNSIG terms found, with their counts.
- **Baseline VUS with 0 stars** (outside the cohort): counts by region.

## Sensitivities

Neither of these changes the main table.

- **S1, position matching:** as described under Linking.
- **S2, any review level at both ends:**
  - the cohort becomes every baseline missense VUS, whatever its review level;
  - the event becomes B/LB at any review level.

## Diagnostics

None of these changes any result.

- **VariationIDs on more than one line:**
  - all lines of the baseline release;
  - at follow-up, the lines that carry a cohort VariationID.
- **Matched records whose follow-up line changed:**
  - the line is no longer a missense SNV (its CLNVC or MC changed);
  - the GRCh38 position or alleles differ from baseline.
- **Frequency between releases:** matched records whose af_max differs, and how many
  would change region if the follow-up af_max were used. Follow-up af_max is not used in
  any result.
- **Review status values** outside the star map, for both releases.

## Secondary: the three comparisons on newly benign VUS

This analysis is secondary by design. It is reported after the main table and does not
change it.

- **Pairs:** the three confirmatory pairs of phase 0. Scores, the orientation rule and
  common support are as in s04 and s05.
- **Positives:** the phase 0 target positives (2026 P/LP with at least one star) that
  both models score. They are unchanged.
- **Negatives:** phase 0 target negatives whose VariationID is in the cohort with
  follow-up category 1. There are three sets:
  - those in O at baseline;
  - those in U at baseline;
  - all of them.
- **Minimum size:** a set is analysed only if it has at least 100 negatives scored by
  both models, from at least 20 genes. Otherwise the table reports only those two counts.
- **Δ_new** = AUROC(A) − AUROC(B) on that set.
  - Uncertainty comes from the s05 bootstrap: genes of the target, positives and
    negatives resampled together, 1,000 replicates, seed 20261203.
- **References:**
  - Δ_O under R1 and Δ_target from s04, both reproduced as checks;
  - Δ_VUS from s05.
- **Label:** Δ_new for all newly benign negatives is labelled relative to R1's Δ_O with
  the phase 0 rules, as in 0b.
- **Regional contrast:** if both the O set and the U set are analysable,
  c_new = |Δ_new,U − Δ_new,O| is also reported.
- **Dropouts:** newly benign cohort records that are no longer in the target are counted.
  This happens when the follow-up line is no longer a missense SNV.

## Scripts

Each script is hashed into `PREREG_phase1a.sha256` before its first run on real data.
Each was first checked on toy VCFs with hand-computed answers.

- `s06_baseline_cohort.py`: parses the baseline release. It reads no follow-up data.
- `s07_link_followup.py`: links the cohort to the follow-up release, then produces the
  main table, the descriptive tables, the sensitivities and the diagnostics.
- `s08_newly_benign.py`: runs the secondary comparison.

## Interpretation limits, fixed now

1. **Two snapshots.** Only the classes at the start and at the end are known. Changes
   reversed within the window, and the date of the first change, are invisible.
   - Text will say "classified B/LB in the 2026-11-29 release".
   - It will not say "reclassified within N months".
2. **Changes depend on attention.** Classification changes depend on testing volume and
   on submitter activity, such as laboratory re-review programmes and ClinGen expert
   panels.
   - Regional rates therefore reflect attention as well as the variants themselves.
   - They are not error rates of R1.
   - s_U describes coverage: the share of later-benign VUS that R1's negative pool could
     not have contained at baseline.
3. **Benign evidence and predictors overlap.** Benign classifications made after
   baseline commonly use population frequency (BS1, BA1; now often from gnomAD v4) and
   computational evidence (BP4).
   - ClinGen calibrated REVEL and BayesDel, among others, for PP3 and BP4 (Pejaver et al.
     2022). Later calibrations covered further predictors (Bergquist et al. 2025).
   - Newly benign labels are therefore not independent of frequency or of these scores.
   - The secondary comparison can favour the predictors that classifiers used.
4. **Frequency fields.** af_max covers three older resources.
   - A missing value means no record in these fields, not absence from the population.
   - The 1% threshold is R1's eligibility rule, not ClinGen's BA1 threshold.
5. **Scores come from the 2026 target.** The secondary comparison uses the 2026 scores and
   target membership, so newly benign records that are no longer missense SNVs drop out.
   They are counted.
6. **Unmatched records** are reported, not imputed, except in S1.
