# Metric and label sensitivity extension | 13 December 2026

This is a dated post hoc record, not a prospective registration. Before this record the AUROC and AP comparisons, annotation follow-up, rated targets and archived Swiss-Prot results were known. An exploratory calculation on the three PPI contrasts already showed AP bounds, the three deletion thresholds for the target gap and for its change, and selected trimming ranges (including 5%). The leading contrast gave thresholds of 165 and 732 among 10,000 controls per region. No discovery claim or new confirmatory test is intended.

## Questions and estimands

Keep the scored positives and their weights fixed. Consider pooled differences A minus B. For the existing AP cohorts (interaction, variant and archived site comparisons), compute non-interpolated AP at the original common positive share, and raw partial AUROC up to false-positive rates 0.01 and 0.05 with linear interpolation within ties. Include 1 as a consistency check. Bracket unknown scores by placing all excluded negatives strictly above or below every positive independently for each model. Use the eligible distribution with its target weights. Report empirical extreme differences separately from measured differences. No claim about top-k or unknown positive labels. Do not recast the annotation-gain data as verified functional negatives.

For the three released interaction comparisons, use exactly the target counts and 10,000 scored negatives per region of the original analysis. With positive set and regional standardisation weights held fixed, remove up to k negatives per region, independently, without promoting them to positives. Optimise both target difference and regional change separately using paired per-negative contributions with half credit for ties. Scan k = 0, ..., 9999. Report first k permitting a zero or opposite sign, and extrema at 5%. Include all contrasts and label the two involving Topsy-Turvy secondary. These are deterministic sample perturbations, not estimates of contamination or population confidence limits. Also derive eligible-only bounds before scoring the excluded region. Do not fit an error model to later annotation rates.

For externally fixed W, project the eligible AUROC sampling interval through the unrestricted bounds. Keep projection separate from trimming and confidence intervals for the measured target. No finite-sample guarantee or interval for an estimated share.

## Checks

Compare point AUROCs and AP with archived values, verify each measured difference lies between endpoints, check both extreme crossings directly and independently for PPI, check optimisation against exhaustive small examples, ties, score swaps and limiting cases. Archive only aggregate outputs and code. Keep earlier code releases distinct. No retraining, external upload or cluster work.

