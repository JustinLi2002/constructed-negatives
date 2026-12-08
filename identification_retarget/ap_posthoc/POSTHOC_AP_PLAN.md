# Post hoc check: average precision for the measured model comparisons (paper 2)

Written 2026-12-01 (UTC time in `POSTHOC_AP_PLAN.sha256`). This check is post hoc: it was
designed after every AUROC result in the paper was known. It adds one supplementary table.
It changes no AUROC analysis, table or statement.

## Question

AUROC is linear in the negative mixture. The paper's identity
Δ_target = (1 − W)Δ_O + WΔ̄_U, the identification interval and c* therefore exist for AUROC
only; for average precision (AP) the same weighted calculation leaves residuals of 23%–90%
of the pooled value (Methods). Many genomics readers rank models by AP, so this check asks
a narrower question that needs no identity:

> When the same two models are scored by AP, with the positive share held at a stated
> value, does the difference measured on O alone have the same sign and a similar size as
> the difference on the overall target?

It covers the three domains in which the paper measures a model comparison:

- **PTM.** For the ESM2-augmented model against its baseline, in 8 tasks × 3
  protein-disjoint splits: does the AP difference on O negatives (proteins with depth ≥ 10)
  match the AP difference on all reconstruction negatives?
- **PPI.** Does D-SCRIPT's AP advantage over TUnA-R on O negatives at the original 1:1
  ratio remain when the negatives are weighted to the target's true mix (7.96% O, 92.04% U)?
- **VEP.** For each of the three confirmatory pairs under R1, R2 and R3: does the AP
  difference on the rule's O negatives match the AP difference on all jointly scored
  negatives?

GO is not included. The paper's GO result compares the later annotation of eligible and
excluded pairs and makes no claim about model performance; the GO models in
`paper2_biology_followup` are exploratory.

## What had already been seen

- Every AUROC result of the three domains, with its bootstrap intervals. The recorded files
  are hashed in `POSTHOC_AP_PLAN.sha256`.
- AP on these data before this plan:
  - **PTM.** `identification/metric_linearity.py` computed the AP of the baseline model
    only, with the three splits pooled, at the natural positive share, on all negatives and
    on each depth stratum, to measure the decomposition residual
    (`results_metric_linearity.txt`). It computed no AP for the augmented model, no AP
    difference and no AP at a fixed share.
  - **PPI.** AP of D-SCRIPT, TUnA-R and Topsy-Turvy on the models' own released test files,
    in the G1 pipeline gate (`real_model_ppi/DESIGN.md`, A5 and A14–A16). No study pair
    (positives, O or U) has been scored by AP.
  - **VEP.** None.
- No AP difference between two models has been computed in any domain.

## Estimand

### Weighted AP

For one model, item i has score s_i, label y_i and weight w_i ≥ 0. Distinct scores are
ordered from highest to lowest, and tied items form one threshold. Let pw_k be the positive
weight at threshold k, TP_k and FP_k the positive and negative weight at or above it, and P
the total positive weight. Then

AP = Σ_k (pw_k / P) · TP_k / (TP_k + FP_k).

This is scikit-learn's `average_precision_score` with `sample_weight` (no interpolation).
The implementation is checked against it.

### Fixed positive share

In every population, the same positives carry the same share π of the total weight:

- **O:** the positives and the O negatives;
- **U:** the positives and the U negatives;
- **target:** the positives and all negatives, in the domain's target mix (below).

The negative weights of a population are rescaled so that
Σ w_neg = Σ w_pos · (1 − π) / π. AP does not change when every weight is multiplied by the
same constant, so only this ratio matters. With π fixed, the prevalence effect is removed:
a difference between ΔAP_O and ΔAP_target comes from the composition of the negatives.

The stated values of π come from label counts that were already recorded. No score was
read to set them.

| Domain | Comparison | π |
|---|---|---|
| PPI | all three comparisons | 0.5 (10,000 positive pairs; the O sample has 10,000 pairs) |
| VEP | BayesDel addAF vs noAF | 25,387 / 46,472 = 0.546286 |
| VEP | AlphaMissense vs ESM1b | 32,521 / 63,661 = 0.510847 |
| VEP | AlphaMissense vs REVEL | 59,577 / 195,790 = 0.304290 |
| PTM | each task × split | n_pos / (n_pos + n_neg) of that split's reconstruction test set; 24 values at the end, range 0.157–0.234 |

- **VEP:** π is the positive share of the pair's jointly scored population. It is the same
  for R1, R2 and R3, because the joint support does not depend on the rule.
- **PTM:** π is the positive share of the split's reconstruction test set (all negatives).

### Target mix

- **PPI:** the O and U samples are weighted to 1 − W_T = 7.96% and W_T = 92.04% of the
  negative weight, with W_T = 0.9204226878984011 from `target_summary.json`. The AUROC
  analysis weights the two regions by the same W_T.
- **VEP:** all negatives of the pair's jointly scored set, each with its own weight. The rule
  then splits them into O and U, as in `s04_regional_auroc.py`.
- **PTM:** all negatives in the split's reconstruction test set. O = negatives in proteins
  with depth ≥ 10, U = the rest. Depth is counted as in `scope_reanalysis.load_annotations`:
  phosphorylation S/T with Y, and methylation K with R, are merged.

### Differences (same orientation as the AUROC analyses)

- **PTM:** ΔAP = AP(ESM2-augmented) − AP(baseline), on the ensemble score `y_pred`, as in
  Table 1(C).
- **PPI:** ΔAP = AP(second) − AP(first): D-SCRIPT − TUnA-R; Topsy-Turvy − TUnA-R;
  Topsy-Turvy − D-SCRIPT.
- **VEP:** ΔAP = AP(A) − AP(B), with each score oriented as in `s04_regional_auroc.py`.

Each comparison gives ΔAP_O, ΔAP_U, ΔAP_target and G_AP = ΔAP_target − ΔAP_O.

## Uncertainty: a paired bootstrap that mirrors each AUROC analysis

AP and AUROC are computed from the same replicate weights. Each domain keeps its AUROC
analysis's resampling unit, number of replicates, seed and sequence of random draws:

- **PPI** (`analyze.py`, `analyze_tt.py`):
  - each protein gets a Poisson(1) multiplicity;
  - a pair's weight is the product of its two endpoints' multiplicities;
  - 2,000 replicates, seed 20261118;
  - a replicate with zero weight in the positives, O or U is redrawn.
- **VEP** (`s04_regional_auroc.py`):
  - genes are drawn with replacement: G draws among all genes in `target.parquet`;
  - 1,000 replicates;
  - seed 20261201 + 100i + j, where i is the pair's index in s04's list (0, 1, 2) and j is
    the rule's index (R1 = 0, R2 = 1, R3 = 2).
- **PTM** (`bootstrap_effects.py`):
  - within each task × split, proteins are drawn by a multinomial, in chunks of 100;
  - 2,000 replicates;
  - one random stream with seed 20261004, in the task order of `scope_reanalysis.TASKS`,
    splits 0, 1, 2;
  - the three splits are bootstrapped independently and averaged replicate by replicate,
    which gives the interval of the split mean.

In every replicate, the negative weights of each population are rescaled to the stated π.
The PPI target keeps W_T fixed. The VEP and PTM targets use the replicate's own O/U mix,
as their AUROC analyses do. Intervals are the 2.5th and 97.5th percentiles. A PTM replicate
that draws no O protein has no ΔAP_O. It is left out of that percentile (`nanpercentile`),
as in `bootstrap_effects.py`, and the count is reported.

## Reproduction gate

Each script first recomputes the AUROC values from the same replicate weights. AP is
computed for a domain only after its AUROC values reproduce the recorded ones:

- **PPI:** for all three comparisons, the point values and 95% intervals of AUROC_A and
  AUROC_B in O and U, and of Δ_O, Δ_U and Δ_target, equal `analysis_tt_4613624.json`
  within 1e-10, with 0 redraws.
- **VEP:** for the 9 confirmatory rows, n_pos, n_O, n_U, W_S, D_O, D_U and D_target and their
  intervals equal `s04_results.tsv` within 1e-10.
- **PTM:**
  - per split, W_R, delta_O, delta_U and delta_R equal `results_scope_review_perrun.tsv`
    (d_min = 0, score y_pred) within 1e-10;
  - the split-mean intervals of delta_O, delta_U and delta_R equal
    `results_bootstrap_means.tsv` within a relative 1e-5 (the file keeps 6 significant
    digits).

If a gate fails, that domain stops and the discrepancy is reported. No AP number from it
is tabulated until the discrepancy is explained.

## Comparisons (fixed now; none is added after the results are seen)

- **PTM:** ESM2-augmented vs baseline in 8 tasks × 3 splits (24 rows), plus the 8 split
  means.
- **PPI:** D-SCRIPT vs TUnA-R (primary). Topsy-Turvy vs TUnA-R and Topsy-Turvy vs D-SCRIPT
  (secondary, as in Amendment 4).
- **VEP:** the three confirmatory pairs, each under R1, R2 and R3 (9 rows):
  - BayesDel addAF vs noAF;
  - AlphaMissense vs ESM1b;
  - AlphaMissense vs REVEL.

  The exploratory pairs are not included.

## What is reported

For each row:

- the AP of each model in O, U and the target;
- ΔAP_O, ΔAP_U, ΔAP_target and G_AP, each with its paired 95% interval;
- ΔAUROC_O and ΔAUROC_target from the gate, beside them;
- the direction checks, stated as they come out:
  - does ΔAP_O have the sign of ΔAUROC_O, and does ΔAP_target have the sign of
    ΔAUROC_target?
  - do ΔAP_O and ΔAP_target have the same sign, and does each interval exclude zero?
- for the PTM split means, also the number of splits (of 3) in which ΔAP_O and ΔAP_target
  have the same sign.

Not computed for AP: c*, the W > 1/2 criterion, and the outcome labels of the AUROC
analyses (reversal, shrinkage, amplification, stable). AP is not linear in the negative
mixture, so these are not defined for it. Disagreements between AP and AUROC are reported
as they are. No AP result changes an AUROC table or statement.

**Supplementary table.** One table with three panels, in the order PTM, PPI, VEP. Columns:

- comparison and π;
- ΔAP_O, ΔAP_target and G_AP, each with its 95% interval;
- ΔAUROC_O and ΔAUROC_target;
- the direction checks.

The full per-row files (with U and the per-split PTM rows) are the source data.

## What this check cannot say

- The AP values hold at the stated π only. No other positive share is computed.
- AP gives no W, c, c* or identification interval. The check measures differences on
  populations where scores exist. It identifies nothing about unmeasured negatives.
- The PPI target AP uses the 10,000 sampled O pairs and 10,000 sampled U pairs, reweighted
  to W_T. It inherits the sampling design of the AUROC analysis.
- The check is post hoc and will be labelled so in the manuscript.

## Files and order

- `scripts/ap_core.py`: tie-grouped weighted AP and AUROC from group sums, with
  self-tests against scikit-learn.
- `scripts/ap_ppi.py`, `scripts/ap_vep.py`, `scripts/ap_ptm.py`: one domain each, gate first.
- Outputs go to `results/`.

Run order: PPI, then VEP, then PTM. Each script's SHA-256 is added to
`POSTHOC_AP_PLAN.sha256` after its self-tests pass and before its first real-data run. Any
later change is recorded below as a dated amendment with its reason. Results under this
plan are reported either way.

## PTM positive shares (π per task × split)

From `results_scope_review_perrun.tsv` (d_min = 0, score y_pred): π = n_pos / (n_pos + n_neg).

| Task | Split 0 | Split 1 | Split 2 |
|---|---|---|---|
| phosphorylation_st | 18,886 / 109,067 = 0.173160 | 17,279 / 104,533 = 0.165297 | 18,590 / 108,636 = 0.171122 |
| phosphorylation_y | 1,150 / 7,010 = 0.164051 | 1,178 / 6,859 = 0.171745 | 1,145 / 7,095 = 0.161381 |
| ubiquitination_k | 10,636 / 45,935 = 0.231545 | 10,109 / 46,429 = 0.217730 | 10,739 / 45,828 = 0.234333 |
| sumoylation_k | 3,742 / 21,890 = 0.170946 | 4,235 / 26,404 = 0.160392 | 3,636 / 22,292 = 0.163108 |
| acetylation_k | 3,170 / 19,447 = 0.163007 | 3,283 / 19,570 = 0.167757 | 3,522 / 20,363 = 0.172961 |
| methylation_k | 1,644 / 9,669 = 0.170028 | 1,465 / 9,257 = 0.158259 | 1,562 / 9,639 = 0.162050 |
| methylation_r | 1,037 / 5,882 = 0.176301 | 893 / 5,687 = 0.157025 | 962 / 5,905 = 0.162913 |
| glycosylation_n | 809 / 4,897 = 0.165203 | 883 / 5,056 = 0.174644 | 707 / 4,247 = 0.166470 |

## Amendments

**Amendment 1 (2026-12-02; UTC time in `POSTHOC_AP_PLAN.sha256`).** `ap_ptm.py` was changed
after its first real-data run.

- **What happened.** The first run stopped with an error in pass 1. The per-split point
  gate had already passed: the largest difference was 4.84e-13, which comes from the 12
  significant digits kept in `results_scope_review_perrun.tsv`.
  - The error came from an additional per-split check that is not part of the gate. It read
    a column, `n_reps_without_O`, that `results_bootstrap_splits.tsv` does not have.
  - That file was written by an earlier version of `bootstrap_effects.py`. It records
    `n_proteins`, `reversal_fraction` and the per-split intervals.
  - The split-mean gate had not been reported and pass 2 had not started, so no AP value had
    been computed.
- **Change.** The additional check now compares `n_proteins`, `reversal_fraction` and the
  per-split intervals of W_R, delta_O, delta_U and delta_R with that file. The number of
  replicates without O is reported without a recorded counterpart. Nothing else in the
  script changed. The estimand, the gate and the comparisons of this plan are unchanged.
- **Frozen text.** The plan as frozen at 2026-12-02T03:39:48Z is kept byte for byte in
  `POSTHOC_AP_PLAN_frozen.md`. Its SHA-256 is the first line of `POSTHOC_AP_PLAN.sha256`.
