# VEP domain, phase 0: pre-registration

Written 2026-12-01, before any predictor performance (AUROC or otherwise) was computed on
these data. At this point only file structure, row counts, label counts and score coverage
had been inspected. Any later change is logged at the end as a dated amendment with its
reason; the original text stays unchanged.

## Purpose

Phase 0 decides whether missense variant-effect prediction (VEP) can serve paper 2 as a
validation domain in which the excluded region U has measured labels. It is not a search
for a new VEP finding: prior work already documents gene-level circularity (Grimm et al.
2015; the 2026 gene-identity preprint), frequency-derived benign labels and
population-tuned predictors (Brandes et al. 2023; Livesey & Marsh 2025), and the loss of
performance of allele-frequency-feature predictors on very rare benign variants (Rastogi
et al. 2025).

## Data (all verified against published checksums or sizes; see DOWNLOADS.tsv)

- ClinVar GRCh38 VCF, fileDate 2026-11-29: classifications, review status, gene,
  molecular consequence, ExAC/ESP/1000 Genomes allele frequencies.
- AlphaMissense hg38 canonical predictions (Zenodo 10813168).
- REVEL v1.3 (Zenodo 7072866).
- ESM1b benchmark table with ESM1b and EVE scores (ntranoslab/esm-variants).
- ProteinGym v1.3 clinical substitutions and their scores for 30 predictors.

## Declared target

- Unit: one ClinVar germline missense SNV record (GRCh38), weighted uniformly.
- Positives (held fixed): classification Pathogenic, Likely pathogenic or
  Pathogenic/Likely pathogenic, review status at least one star.
- Target negatives: Benign, Likely benign or Benign/Likely benign, at least one star.
- A comparison uses only variants scored by both predictors of the pair (common support).
  The excluded share of the full target, W, and the share within the scored subset, W_S,
  are reported separately, as paper 2 keeps reference coverage and reconstruction
  weights apart.
- Allele frequency: af_max, the largest of the ExAC, ESP and 1000 Genomes ALT allele
  frequencies in the ClinVar VCF; a missing value means not observed in any of them.

## Frequency strata (k)

k0 not observed; k1 (0, 1e-4]; k2 (1e-4, 1e-3]; k3 (1e-3, 1e-2]; k4 (1e-2, 5e-2]; k5 > 5e-2.

## Eligibility rules (O = eligible negatives, U = excluded negatives; positives unchanged)

- R1, common-variant benign (Brandes et al. 2023, gnomAD MAF > 1%): O = k4 and k5;
  U = k0 to k3. Sensitivity version R1b: the ESM1b table's own common_gnomad flag, on the
  variants that table contains.
- R2, benign-side review stars: O = benign with at least two stars; U = benign with one
  star.
- R3, CAGI6 rule (Rastogi et al. 2025): O = benign with af_max at most 0.05 in a Mendelian
  gene, defined as a gene with at least one single-gene P/LP record (any variant type, at
  least one star) in this ClinVar release; U = all other target negatives. The CAGI6
  post-2021 date filter cannot be reconstructed from the VCF and is omitted.
- ProteinGym clinical membership is reported only as a coverage statistic (W), because
  membership also reflects the release date of its ClinVar snapshot.

## Comparisons

Confirmatory pairs (A versus B), fixed now:

1. BayesDel (addAF) versus BayesDel (noAF), ProteinGym scores: the same model with and
   without an allele-frequency feature, a mechanism control.
2. AlphaMissense versus ESM1b: population-tuned versus population-free. ESM1b scores
   come from ProteinGym where available, otherwise from the ESM1b table.
3. AlphaMissense versus REVEL: population-tuned versus clinical-trained, on all scored
   current ClinVar variants.

Exploratory (reported as such): ClinPred versus ESM1b; MetaRNN versus EVE; ESM1b versus
EVE; the full ProteinGym predictor set plus AlphaMissense, ranked by AUROC within O and
on the target (Kendall tau and the number of pairwise order changes).

Every comparison is run under R1, R2 and R3.

## Quantities (paper 2 notation)

- AUROC with ties counted as one half; positives fixed within a comparison.
- Delta_k: AUROC(A) minus AUROC(B) with negatives restricted to stratum or region k.
- Delta_O, Delta_U-bar, Delta_target; check numerically that
  Delta_target = (1 - W_S) Delta_O + W_S Delta_U-bar.
- c = |Delta_U-bar - Delta_O|; c* = |Delta_O| / W_S.
- h: the largest |Delta_k - Delta_O| over the tiers within O (R1: k4, k5; R2: two
  stars, three or more stars; R3: k0 to k4 within Mendelian genes).
- Uncertainty: gene-level cluster bootstrap with genes resampled with replacement,
  1,000 replicates, seed 20261201, percentile 95% intervals.

## Outcome labels (fixed before seeing results)

- Reversal: Delta_target has the opposite sign to Delta_O and its 95% interval excludes 0.
- Shrinkage: same sign, or an interval including 0, with |Delta_target| at most half of
  |Delta_O|.
- Amplification: same sign with |Delta_target| greater than |Delta_O| and c greater than
  the bootstrap half-width of Delta_O.
- Stable: anything else.
- Also reported for every comparison: whether c exceeds c*, and whether c exceeds h
  (whether variation within O understates the regional difference).

## Go / no-go (feasibility only, independent of the outcome labels)

Go if both hold:

1. At least two of R1, R2 and R3 have W greater than 0.3 on the full declared target.
2. Under R1, U contains at least 1,000 benign variants from at least 200 genes that carry
   scores from at least three predictors.

Any outcome (reversal, shrinkage, amplification or stable) is reported as found.

## Known limitations, stated in advance

- ExAC/ESP/1000 Genomes frequencies stand in for gnomAD v4 in phase 0; their resolution
  differs, and unobserved variants fall in k0.
- Benign classifications partly rest on frequency evidence (BS1, BA1). Criteria codes are
  not in the VCF, so labels in U are not frequency-free.
- Clinical-trained predictors (REVEL, ClinPred, MetaRNN, BayesDel, VARITY) were trained on
  earlier ClinVar or HGMD releases. Variant-level overlap inflates their absolute AUROC.
  The analysis concerns how a rule changes a comparison, not generalisation.
- The ProteinGym and ESM1b subsets come from earlier ClinVar snapshots; current ClinVar
  classifications are used throughout.

## Amendments

**Amendment 1.**

- Decided on 2026-12-01, between 17:48:42Z (when the s03 label-free checks finished) and
  17:49:25Z (when this amendment was saved; sha256 1969ce1b…).
- s04, the first run that computed any AUROC, started at 17:49:45Z and finished at
  17:55:39Z.

Label-free checks in s03 showed:

- ProteinGym's ESM1b matches the ESM1b table: Pearson 0.9996, 67.5% of values equal
  within 1e-3. Combining the two sources for confirmatory pair 2 therefore stands as
  written.
- ProteinGym's REVEL matches the Zenodo REVEL: 98.5% equal within 1e-3.
- The two EVE sources are on different scales and in opposite orientations (Pearson
  0.01, Spearman -0.86). EVE sources are therefore never mixed: the exploratory EVE
  comparisons use ProteinGym's EVE only.
- Score orientation is set without labels. Each score is multiplied by the sign of its
  Spearman correlation with the Zenodo REVEL score on target rows, so that higher means
  more pathogenic. REVEL and AlphaMissense keep their native orientation (+1).
- In the exploratory pairs, ESM1b means ProteinGym's ESM1b.
- The ranking analysis uses the variants scored by AlphaMissense and every ProteinGym
  predictor.

*EVE sources, orientation and the no-mixing decision (detail added 2026-12-01 after s04,
at the author's request; no decision changed).*

- **Source 1:** column `EVE` in ProteinGym v1.3 `zero_shot_clinical_substitutions_scores.zip`.
  Its Spearman correlation with the Zenodo REVEL is -0.758 (n = 46,361), so it is
  multiplied by -1: a higher raw value means more benign. s04 computed this sign at
  start-up, under the rule above and before any AUROC.
- **Source 2:** column `EVE_scores_ASM` in the ESM1b table
  (`ClinVar_gnomAD_benchmark_with_predictions.csv`). Its Spearman correlation with REVEL
  is +0.736 (n = 33,926), so it keeps +1: a higher raw value means more pathogenic.
- **Between the two sources** (21,511 shared target rows): Pearson +0.0099, Spearman
  -0.8627.
- **Decision (made in the window above):** the two sources are never combined.
  ProteinGym's EVE is the only EVE used in any comparison (exploratory MetaRNN vs EVE,
  ESM1b vs EVE, and the ranking). The table's `EVE_scores_ASM` enters no comparison.
