# Metric bounds and sensitivity to possible hidden positives

This directory reproduces Figure 6 and Tables S19 and S20. The scripts use [negscope v0.2.0](https://doi.org/10.5281/zenodo.25176417) (commit `2c213a9`). POSTHOC_PLAN.md records which results were known before the extension was documented. The interaction contrasts had already been explored. The original timestamp and input hashes are in snapshot.txt.

## Reproduce Figure 6 from the supplied aggregates

Run these commands from the root of this repository in an environment with Python, NumPy and Matplotlib. They use only the supplied aggregates. Choose a fresh output location to keep the archived figure unchanged.

```sh
D=identification_retarget/metric_sensitivity
python "$D/figure6.py" "$D/results" Figure_6_reproduced.pdf
```

## Rebuild the interaction analysis from scores

Extract the [negscope v0.2.0 source archive](https://doi.org/10.5281/zenodo.25176417). Set N to the directory containing its pyproject.toml and validation directory. The existing interaction inputs and reference AP tables are included in this repository. Earlier validation table numbers refer to the earlier analysis. Run with assertions enabled.

```sh
N=/path/to/extracted/negscope
D=identification_retarget/metric_sensitivity
AP=identification_retarget/ap_posthoc/results
export PYTHONPATH="$N/src"
python "$N/validation/validate_ppi.py" real_model_ppi/results "$AP/ap_ppi.tsv" work/ppi
python "$D/analyse.py" work "$AP" replay --ppi-only
python "$D/verify.py" work replay
python "$D/figure6.py" replay replay/Figure_6.pdf
```

The input builder also runs the original bootstrap checks. The first deletion cap that can erase or reverse the D-SCRIPT versus TUnA-R target lead is 165 controls per region. The corresponding cap for the signed change in that gap is 732. Each region has 10,000 sampled controls. Compare replay/metrics_ppi.tsv with the interaction rows in results/metrics.tsv, and the threshold and deletion tables with the files of the same names in results/. The independent checks use exact fractions at the crossings and scikit-learn for the metric checks.

## Rebuild all 36 comparisons or splits

Follow the variant data instructions and download manifest in this repository to regenerate identification_vep/work/target.parquet, s04_results.tsv and s04_stdout.txt in the work directory. Obtain the [modification-site data](https://doi.org/10.5281/zenodo.21670043) and, if needed, [audit code](https://doi.org/10.5281/zenodo.21993819). X should contain rebuilt and pdisjoint_runs_v2. After the commands above, run

```sh
X=/path/to/extracted/site/data
python "$N/validation/validate_vep.py" identification_vep "$AP/ap_vep.tsv" work/vep
python "$N/validation/validate_ptm.py" "$X" . "$AP" work/ptm
python "$D/analyse.py" work "$AP" all-results
python "$D/verify.py" work all-results
```

The analysis used Python 3.14.3, NumPy 2.5.1, Matplotlib 3.11.0 and scikit-learn 1.9.0. Preparing site and variant inputs also requires pandas and pyarrow. No retraining is needed. Third-party variant and site predictions are not redistributed here. The 36 rows per metric include correlated rules and splits. Compare values to numerical tolerance. Summing sorted contributions in different orders can give tiny endpoint differences, even at zero deletions where the two endpoints coincide mathematically.

## Read the outputs

- metrics.tsv contains 144 rows across three interaction contrasts, nine variant comparisons and 24 modification-site splits. Each has non-interpolated average precision, raw partial ROC area at 1% and 5% false-positive rate and the full ROC area. Positive prevalence for AP is 0.5 for interactions and the original scored row share for variants and modification sites. The share stays fixed when the negative composition changes.
- archive_checks.tsv contains the 360 point checks on counts, weights and archived AUROC and AP values. Recomputed bootstrap results are separate from these checks.
- deletion.tsv contains 10,000 caps for each of three interaction contrasts. For each region and each deletion set, both models lose the same controls. The positive set and target region weights stay fixed. The reported extrema for the target difference and for its signed change are optimised separately. The caps describe deterministic sample sensitivity. They do not estimate the prevalence of mislabelling.
- thresholds.tsv also gives the projection of the eligible AUROC interval at externally fixed W. This projection inherits uncertainty from that interval.
- results/inputs.sha256 documents original input bytes. Rebuilt gzip headers can differ. Compare numerical output when byte hashes differ. SHA256SUMS covers all other files in this directory.

No predictor training or live network access is required once the relevant data and dependencies are present.
