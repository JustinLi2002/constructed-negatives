# VEP phase 0b: three confirmatory comparisons under a VUS-matched target

Written 2026-12-01 (time in `PREREG_phase0b.sha256`), before any per-stratum AUROC over all
genes was computed. This is a separate pre-registration. `PREREG_phase0.md` is unchanged.

## What had already been seen

- **Phase 0 results (s04, `work/s04_results.tsv`)** for each pair and rule:
  - Δ_O, the pooled Δ̄_U, Δ_target, h, c, c* and W_S;
  - the exploratory pairs and the ranking.
- **Tier-level effects used only inside h.** Per-tier values were not printed:
  - R1 tiers k4 and k5 within O;
  - R3 tiers k0–k4 within Mendelian genes.
- **The label-free coverage counts below.**

## Purpose

R1's eligible range (af_max > 1%) is almost absent among registered missense VUS. This
analysis asks how the three pre-specified comparisons change when known benign controls
are reweighted to the allele-frequency profile of VUS. The pathogenic positives stay the
same.

The main text gets the coverage table. The reweighted comparison is a sensitivity
analysis.

## Coverage table (label-free)

Source: `work/clinvar_missense_snv.tsv.gz`, the ClinVar VCF of 2026-11-29, missense SNVs.
Class comes from s01's `classify()`, which reads the first CLNSIG term.

| Missense SNVs, same release | Total | af_max > 1% (R1-eligible range) | Share |
|---|---|---|---|
| VUS, all review levels | 2,182,138 | 94 | 0.00431% |
| VUS, ≥1 star | 2,159,013 | 73 | 0.00338% |
| B/LB, ≥1 star (phase 0 target negatives) | 148,401 | 13,856 | 9.34% |

- **VUS frequency records (all review levels):** 1,740,575 (79.8%) have none of the three
  frequency fields, and 915 have a largest reported frequency of exactly 0.
- **Target B/LB frequency records:** 70,544 have none of the fields, and 59 report 0.
- **Reconciliation with an earlier count.** A quick count earlier the same day gave
  93/2,182,115. It used an exact CLNSIG match (`Uncertain_significance`), which drops 23
  records with a secondary term, such as `Uncertain_significance|other`. One of those 23 is
  in the R1 range. The table above uses `classify()`, as for the target.

## Target

- **Positives:** the target P/LP, ≥1 star, as in phase 0.
- **Negatives:** the target B/LB, ≥1 star. Within each pair's common support (both scores
  present), negatives are weighted so that their allele-frequency strata have the same
  shares as ≥1-star VUS:
  - w_i = π^VUS_k(i) / n_k(i), where n_k is the number of scored negatives in stratum k.
- **Strata, exactly as in s03:**
  - k0: no frequency record, or a reported 0;
  - k1: (0, 1e-4]; k2: (1e-4, 1e-3]; k3: (1e-3, 1e-2]; k4: (1e-2, 5e-2]; k5: > 5e-2.
- **Empty strata.** A stratum with π^VUS_k > 0 but no scored negatives for a pair has its
  weight spread proportionally over the other strata. The lost weight is reported.

## Comparisons

The three confirmatory pairs of `PREREG_phase0.md`, with the same scores, orientation rule
and common support:

1. BayesDel (addAF) versus BayesDel (noAF);
2. AlphaMissense versus ESM1b (ProteinGym's, else the ESM1b table);
3. AlphaMissense versus REVEL.

No other pair is analysed.

## Quantities, per pair

- **Per stratum k:**
  - scored negatives n_k;
  - π^B_k, the share in the uniform target;
  - π^VUS_k;
  - AUROC of each model with all positives against negatives in k;
  - Δ_k, with a 95% interval.
- **Δ_target** (uniform weights). It must reproduce s04's value.
- **Δ_O under R1** (k4 and k5). It must reproduce s04's value.
- **Δ_VUS = Σ_k π^VUS_k Δ_k.** It is checked against the directly weighted AUROC
  difference.
- **W of R1 under the VUS-matched target:** 1 − (π^VUS_k4 + π^VUS_k5).
- **Uncertainty:**
  - gene-cluster bootstrap, 1,000 replicates, seed 20261202, percentile intervals;
  - the same gene resampling for every pair;
  - within a replicate, stratum weights stay at π^VUS_k, because the target definition is
    fixed and VUS shares are not resampled.
- **Outcome label:** the phase 0 rules (reversal, shrinkage, amplification, stable), with
  Δ_VUS in place of Δ_target and R1's Δ_O as the reference.

## Interpretation limits, fixed now

- **This is a standardised comparison, not accuracy on patients' VUS.**
  - Known benign controls are reweighted to the VUS frequency profile.
  - The eventual benign members of the VUS may differ from classified benign variants in
    the same stratum, for example in gene composition or review history.
- **Allele frequency is the largest of three ClinVar VCF fields** (ExAC, ESP, 1000 Genomes).
  A missing field means no frequency record, not absence from the population. Text will
  say "about 80% lack a frequency record in these three fields".
- **The 1% threshold is R1's eligibility rule, not the ClinGen BA1 threshold.** The
  near-absence of VUS above 1% is reported, not attributed to BA1 or BS1.
- **Phase 0 limitations still apply:** training overlap of clinical-trained predictors,
  frequency evidence inside benign labels, and the ExAC/ESP/1000 Genomes stand-in for
  gnomAD.
