# How negative-sampling rules limit the scope of model rankings in biological benchmarks

Analysis code for the paper *How negative-sampling rules limit the scope of
model rankings in biological benchmarks*. The reconstructed
modification-site data and predictions come from the earlier audit (Li and
Yu, bioRxiv 2026,
[doi:10.64898/2026.12.06.770618](https://doi.org/10.64898/2026.12.06.770618);
code in [`ptm-audit`](https://github.com/JustinLi2002/ptm-audit)). License: **MIT**.

## Metric bounds and possible hidden interactions (v1.11.0)

[Figure 6 and Tables S19 and S20](identification_retarget/metric_sensitivity/README.md)
use [negscope 0.2.0](https://doi.org/10.5281/zenodo.25176417) to examine
how missing scores affect partial ROC area and average precision. For three
interaction-model pairs, the analysis also measures how many potential
hidden positives would have to be removed to change the target ranking or
the signed change in the AUROC gap. The figure can be regenerated from
aggregate tables without downloading any predictor scores.

## Predicting later Gene Ontology annotations with Swiss-Prot 2023_05

The [Swiss-Prot analysis](identification_go/swissprot_2023_05/README.md)
provides the GO prediction rows in Tables 1 and 3, Figure 2 and Tables S16–S18.
This post hoc rerun used the archived human sequences available before GOA
release 220. The original analysis of annotation gain in Figure 1 continues
to cover all 20,595 baseline proteins. We matched 20,334 of those proteins
by primary accession for prediction. Both sequence sources were evaluated
on 18,979 shared proteins for Table S18.

Use `official_only.py` for the Swiss-Prot results without AlphaMissense.
Use `reproduce.py` for the complete sensitivity analysis including the
two matched runs. The README above describes external inputs and checks.
The same analysis files are supplied as Additional file 6.

## Earlier GO model comparison (v1.9.0)

The [time-split analysis](identification_go/temporal_models/README.md) includes
instructions, study plans, model scoring, results, and independent checks.
It evaluates the acquisition of a recorded experimental annotation. A control
lacked this event at the end of follow-up. Its biological function can still
be unknown.

- Figure 1 covers later labels and Figure 4 covers biological profiles. Both
  use `paper2_retarget_figures/make_new_figures.py`.
- The original analysis used reconstructed sequences. Its archived scores
  and scripts are retained for reproducing the sequence-source checks.
  Figure 2 now uses `identification_go/swissprot_2023_05/figure.py` with
  `GO_RUN=full_sp`. The pooled Swiss-Prot estimates are in
  `identification_go/swissprot_2023_05/full_sp/out/pooled.tsv`.
- The interaction figure uses `identification_retarget/gb_figures/make_figures_gb.py`
  (Figure 3). The matched-protein and shared-term checks in Figure 5 use the
  separate reproducibility bundle in Additional file 5.

Archived scripts keep their original output names. The older map below
documents earlier analyses, including experiments outside the current paper.

## What is measured

`W` is the excluded candidate-negative mass in a specified target. The
half-mass condition only permits a sufficiently large observed gap to satisfy
a worst-case bound; it does not certify an actual ranking. The positive
distribution and compared scoring functions stay fixed within a decomposition.
Reference-proteome coverage and reconstruction effects are separate outputs.
The latter compare actual ESM2 augmentation against baseline within each
split, with the reconstruction's own weights. They establish neither
DeepMVP–MusiteDeep rankings nor full-proteome performance.

## Installation

Python 3.10+ and `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install numpy pandas scipy scikit-learn matplotlib
```

On Windows activate with `.venv\Scripts\Activate.ps1`. Existing cluster
environments can be used directly. No GPU or retraining is needed for the
archived-prediction analyses. Reanalysis used Python 3.12.2, NumPy 1.26.4,
pandas 2.2.2, SciPy 1.13.1, scikit-learn 1.5.1 and Matplotlib 3.9.2.

## Quick start and expected output

```sh
python prediction_files.py --self-test
python scope_reanalysis.py --self-test
python bootstrap_effects.py --self-test
python calibrate_cstar.py --self-test
python support_unit_audit.py --self-test
python verify_scope_review.py
python support_unit_audit.py
python make_figures.py
```

Expected: condition-isolation checks, four scope tests and the support-unit
counterexample pass; verification checks 792 run/depth rows, 48 input hashes
and all 16 rows of Additional file 1: Table S1. Six PNGs are written to
`figures/`: Additional file 1: Figs. S1–S3 and earlier layouts of Figs. 1–3
(see the map below). These saved-result checks/redraws take seconds on a
workstation, without external prediction files.

## External data

PTM data: [Zenodo 21670043](https://doi.org/10.5281/zenodo.21670043).
Earlier audit v1.2: [Zenodo 22102323](https://doi.org/10.5281/zenodo.22102323).
An archive DOI does not establish that every trained score file is included.
Before a rerun, check the 48 filenames and hashes in
`results_scope_review_manifest.json` against retrieved predictions. Missing
files must be obtained from the matching audit release; do not substitute
shuffled controls or silently regenerate unmatched models.

Required base layout:

```text
HRP/
  rebuilt/{task}_all.tsv
  pdisjoint_runs_v2/{task}__replica__baseline__split{0,1,2}__on_rebuilt.pred.tsv
  pdisjoint_runs_v2/{task}__replica__ppi__split{0,1,2}__esm__on_rebuilt.pred.tsv
  deepmvp/DeepMVP/data/swiss_prot_human_20190214.fasta
```

The within-O shift diagnostic also requires corresponding `__on_replica`
files. Scores must contain `protein`, `pos`, `y`, `y_pred`, `init_0`, `init_1`.
Missing or unmatched sites cause an error. A different snapshot is a new
analysis, not a reproduction of the archived numbers.

PPI inputs are STRING physical v12.0, BioGRID 4.4.246 and HIPPIE's 2026-08-28
snapshot. Fetch commands are in `hpc/fetch_networks.sh`; raw downloads are not
bundled. Saved `clusterC/results_uniform/*_per_protein.tsv` files suffice for
the node-versus-pair audit and plotted summaries. UPNA-PPI's negative set is
in [its source repository](https://github.com/alxndgb/UPNA-PPI); its proprietary
positive graph is not supplied here.

## Historical script-to-result map

Numbers refer to the current manuscript: Figs. 1–5 and Tables 1–3 are in the
main text; Tables S1–S14, Figs. S1–S3 and Notes S1–S2 are in its Additional
file 1. Numbers used up to v1.7.0 are given as "earlier". Table 3 is
assembled from Tables S1(B), S4–S8 and S13.

| Script | Output / manuscript role | Inputs and compute |
|---|---|---|
| `scope_reanalysis.py` | Tables S1 and S12, modification-site rows of Table 1, values in Figs. 1b and 2a–c; per-run, per-depth, coverage, summary, hash manifest (earlier: Table 1, Fig. 1b/2b/2c) | FASTA, rebuilt sites, 48 prediction files; CPU/I/O, no training |
| `prediction_files.py` | Condition-aware indexing; duplicate rejection and shuffled-control isolation | Filenames; seconds |
| `measured_c.py` | Compact per-split regional effects | Rebuilt sites and predictions; CPU/I/O |
| `deployment_scope.py` | Reference screen (Table S1(A)) and conditional scenario (Table S12), no measured C; called by `scope_reanalysis.py` | FASTA and annotations; CPU/I/O |
| `ptm_guarantee.py`, `ranking_identification.py` | Published-gap scenarios and the 42 channel comparisons (Results), Fig. 2a | Earlier audit checkout; not reconstruction certificates |
| `metric_linearity.py` | AUROC/average-precision arithmetic diagnostic, Fig. S1b (earlier: ED Fig. 2b) | Rebuilt sites and baseline predictions; CPU/I/O |
| `shift_check_ptm.py` | Per-split within-O shift | Replica/rebuilt evaluations; CPU/I/O |
| `shift_check.py` | Controlled PPI decomposition, Fig. 1c | STRING graph and controlled features; model fitting |
| `identification_bound.py` | Synthetic threshold/shape experiments, Fig. S3 (earlier: ED Fig. 1) | Self-contained; full twenty-seed grid includes fitting |
| `cl3_exclusion.py` | Eligible partners by degree, Fig. 3; counts used for Tables 2 and S2 (earlier: Fig. 3 / ED Table 1) | Edge list; graph size determines time/memory |
| `support_unit_audit.py` | `results_support_unit.tsv`, pair coverage and inclusive cutoff, Table S2 | Saved per-protein counts; seconds |
| `ddb_sampling.py` | Degree-composition evidence for the random-pairing and degree-balanced rows of Table 2 | Edge list; graph-dependent |
| `ppi_consequence.py` | Controlled PPI effects, Fig. S1a (earlier: ED Fig. 2a); optional per-seed output | Edge list; full grid includes model fitting |
| `threshold_tradeoff.py` | Contamination sensitivity, Fig. S1c (earlier: ED Fig. 2c) | Rebuilt sites and external `fn_sensitivity.py` |
| `reversal_bound.py` | Identity (M2) and reversal threshold on STRING ≥700, three seeds (`results_reversal_bound.txt`); helpers imported by `shift_check.py` (earlier: identity (2)) | Edge list; includes model fitting |
| `bootstrap_effects.py` | Protein bootstrap intervals for Tables S1(B) and S13 and Fig. 2b (`results_bootstrap_means.tsv`, `results_bootstrap_splits.tsv`) (earlier: Table 1(C), ED Table 2) | Rebuilt sites and 48 prediction files; CPU, a few minutes |
| `calibrate_cstar.py` | Within-O depth-tier scale *h* (and an RMS alternative) for the break-even difference, with a protein bootstrap paired to `bootstrap_effects.py`; Fig. 2c, Table S8 (earlier: ED Table 3) (`results_calibration_summary.tsv`, `_runs.tsv`, `_tiers.tsv`, `_bootstrap.tsv`; two to four tiers) | Rebuilt sites and 48 prediction files; CPU, several minutes |
| `recsys_kcore_scope.py` | Five-core recommendation benchmarks: recomputes each Amazon Reviews 2023 five-core from the unfiltered release, checks it against the published one, and reports *W*, *d_min* and retained shares (`results_recsys_kcore.tsv`; earlier ED Table 4, not part of the current manuscript) | Public 0-core and 5-core rating-only files (download separately); CPU, minutes |
| `make_figures.py` | Six PNGs: Figs. S1–S3 (`fig5_consequence.png`, `fig6_depth_profile.png`, `fig3_restrictions.png`; the depth profile is recovered from the archived depth scan) and earlier layouts of Figs. 1–3 (`fig1_mechanism.png`, `fig2_identified.png`, `fig4_taxonomy.png`) (earlier: all six PNGs; depth profile ED Fig. 3) | Saved tables; seconds |
| `identification_retarget/gb_figures/make_figures_gb.py` | Figs. 1–3 as PDF (`Figure_1.pdf` to `Figure_3.pdf`): `figure1()`, `figure2()` and `figure4()` of `make_figures.py` with larger labels for a 170 mm page width | Saved tables; seconds |
| `verify_scope_review.py` | Numeric/provenance/Table S1 checks (earlier: Table 1) | Saved outputs; seconds |
| `real_model_ppi/scripts/analyze.py`, `analyze_tt.py` | Released-predictor test, Table S4 (`real_model_ppi/results/analysis_4610895.json`, `analysis_tt_4613624.json`) (earlier: ED Table 5) | Saved per-pair scores; seconds |
| `identification_vep/scripts/s01_clinvar_missense.py` to `s05_vus_target.py` | Variant target, regional comparisons and VUS-matched weighting: Tables S5 and S6, variant rows of Table 1 | See the section on these analyses below |
| `identification_vep/scripts/s06_baseline_cohort.py` to `s08_newly_benign.py` | Variant time split: Tables S9 and S14, Note S1 | See below |
| `identification_go/scripts/` | Gene Ontology time split: Additional file 3, Gene Ontology row of Table 1 | See below |
| `paper2_biology_followup/vep_ranks.py` | Ranking of 31 variant predictors, Note S2 | See below |
| `paper2_biology_followup/final_profiles/complete_profiles.py` | Coverage profiles, Table S10 and Additional file 4 | See below |
| `paper2_retarget_figures/make_new_figures.py` | Figs. 4 and 5 (`fig_later_labels.pdf`, `fig_rule_profiles.pdf`) | Result files of the folders above; seconds |
| `identification_retarget/ap_posthoc/` | Post hoc average-precision check, Table S7 | See below |
| `identification_retarget/scripts/build_supp_table6.py` | Table S11 and the values in Additional file 2 | `results_scope_review_perrun.tsv`; seconds |

Table S3 is read from `results_upna_released.txt`: UPNA-PPI's released
negatives, with protein degrees from BioGRID physical human.

Run both figure scripts from the repository root. `make_figures_gb.py` writes
its PDFs next to itself unless `FIGURE_OUT` is set, for example
`FIGURE_OUT=figures python identification_retarget/gb_figures/make_figures_gb.py 1 2 3`.
With matplotlib 3.11.0, both scripts reproduce the manuscript's figure files
byte for byte (the PDFs apart from their creation date); other matplotlib
versions lay out text slightly differently.

Full external-data runtimes have not been benchmarked consistently. A
synthetic-sweep runtime should not be interpreted as a graph-processing time.

## Recompute the recommendation analysis

Download the rating-only benchmark files into `<dir>/0core/` and `<dir>/5core/` from
`https://mcauleylab.ucsd.edu/public_datasets/data/amazon_2023/benchmark/{0core,5core}/rating_only/<Category>.csv.gz`, then

```sh
python recsys_kcore_scope.py <dir> results_recsys_kcore.tsv Magazine_Subscriptions Gift_Cards All_Beauty Musical_Instruments CDs_and_Vinyl Software Video_Games Industrial_and_Scientific Baby_Products
```

## Recompute PTM analyses

```sh
python scope_reanalysis.py --base /path/to/HRP --out results_scope_review
python measured_c.py --root /path/to/HRP/pdisjoint_runs_v2 --data /path/to/HRP/rebuilt
PTM_AUDIT_BASE=/path/to/HRP python deployment_scope.py
python shift_check_ptm.py --root /path/to/HRP/pdisjoint_runs_v2 --data /path/to/HRP/rebuilt --out results_shift_review.tsv
python metric_linearity.py --root /path/to/HRP/pdisjoint_runs_v2 --data /path/to/HRP/rebuilt > results_metric_review.txt
python bootstrap_effects.py --base /path/to/HRP --out results_bootstrap
python calibrate_cstar.py --base /path/to/HRP --out results_calibration
```

Table S1(B) averages three separately evaluated split-specific ensemble statistics.
Seven tasks reverse sign in all three splits; phosphorylation Y retains its
sign. Among six initialization-specific comparisons, ubiquitination has one
exception. These are empirical observations, not confidence guarantees.
No prediction file supplies depth-zero negatives for a full-proteome claim.

`threshold_tradeoff.py` imports `fn_sensitivity.py` from the first audit,
archived at [Zenodo 21993819](https://doi.org/10.5281/zenodo.21993819). Retrieve
that component before running the threshold analysis.

## Released-predictor test

`real_model_ppi/` holds the test with three released interaction predictors
(TUnA-R, D-SCRIPT and Topsy-Turvy) on STRING ≥700: the dated design and its
amendments, the target and samples, the cluster scripts, gate records, per-pair
scores and the analyses behind Additional file 1: Table S4. `real_model_ppi/README.md`
describes the layout and how to rerun each step. In that folder, personal paths,
host names and account names were replaced by placeholders.

## Variant, Gene Ontology and profile analyses (added in v1.7.0)

These folders keep the layout in which they were run. Their scripts locate
inputs relative to a parent directory that holds this repository as
`identification/` with each folder beside it. To rerun them, clone the
repository as `identification/` and copy the folders into its parent
directory. The scripts in `identification_vep/scripts/`,
`identification_go/scripts/` and `identification_retarget/ap_posthoc/scripts/`
take the directories they read as arguments. These analyses also need
`pyarrow` for Parquet files.

- `identification_vep/`: ClinVar missense variants and released variant-effect
  predictors. `s01_clinvar_missense.py` to `s05_vus_target.py` build the
  target, the regional comparisons and the VUS-matched weighting;
  `s06_baseline_cohort.py`, `s07_link_followup.py`,
  `s07_conflict_terms_correction.py` and `s08_newly_benign.py` follow variants
  of uncertain significance from the ClinVar release of 3 December 2023 to
  that of 29 November 2026.
- `identification_go/`: the Gene Ontology time split between GOA human
  releases 220 and 248 (`g01_parse.py`, `g02_counts.py` and the post hoc
  `g03_posthoc_filter_t1.py`).
- `paper2_biology_followup/`: the exploratory follow-up planned in
  `DESIGN.md`. `vep_ranks.py` adds gene-bootstrap intervals to the ranking of
  31 variant predictors on their common support.
  `final_profiles/complete_profiles.py` gives coverage profiles by protein
  length, linked literature (`count_literature.py`) and Pharos target
  development level; `final_profiles/analysis_notes.md` records the decisions
  made before these were computed. `coverage.py`, `followup_cases.py` and
  `go_models.py` are the earlier exploratory scripts described in `DESIGN.md`.
- `paper2_retarget_figures/make_new_figures.py`: two figures, later labels by
  baseline region and coverage profiles by sampling rule, drawn from the
  result files in the folders above; `plotted_values.tsv` lists every plotted
  value.
- `identification_retarget/ap_posthoc/`: the post hoc average-precision check
  of the measured model comparisons, with its plan, scripts and results.
- `identification_retarget/scripts/build_supp_table6.py`: whether the eligible
  region identifies the modification-site ordering after the reconstruction's
  negatives are restricted by annotation depth, from
  `results_scope_review_perrun.tsv`.

Each `prereg/` folder holds dated plans. Its `.sha256` files record, with UTC
times and notes, the SHA-256 of the plans and of scripts at fixed points of
the analysis. `identification_retarget/ap_posthoc/POSTHOC_AP_PLAN.sha256` does
the same for the average-precision check, with paths relative to the parent
directory; it also lists the inputs it read and the manuscript files of that
time. The plans, scripts and results in these folders match the last hash
recorded for them. Many outputs and one script were written with Windows line
endings and are stored byte for byte, so check hashes on a checkout without
line-ending conversion (`git clone -c core.autocrlf=false`).

`DOWNLOADS.tsv` lists each external file with its source, size and checksum;
the `download_*.sh` scripts fetch the files and `verify_downloads.py` checks
them. `final_profiles/literature_source.json` gives the source, size and
checksum of the NCBI gene2pubmed snapshot of 1 December 2026. Raw downloads are not included, nor
are the per-variant, per-pair and per-protein intermediate tables that the
scripts regenerate from them; some of these contain third-party predictor
scores. `complete_profiles.py` also reads the Pharos400 target table
(`pharos400_tdls_canonicals.csv`), the STRING physical network and the PTM
reconstruction (see External data) and the sequence files fetched for
`real_model_ppi/`. `work/` keeps the summaries and result tables. In
`identification_vep/work/s06_summary.txt` and `s07_summary.txt`, `<PARENT>`
replaces the local path of the parent directory; nothing else was changed.
`identification_go/scripts/g02_counts.py` prints its endpoint label in Chinese
(the share of protein–term pairs unannotated at baseline that gained an
experimental positive annotation during follow-up); the script is hashed in
`prereg/` and is unchanged.

## Current versus historical results

Active PTM outputs: `results_scope_review_*`, `results_shift_review.tsv` and
`results_metric_review.txt`. The 792-row table covers eight tasks, three splits,
three score versions and eleven minimum depths. Identities are checked within
each split; products of mean W and mean c are not used as mean effects.

**Superseded:** `results_measured_c.txt`, `results_deployment_scope.txt`,
`results_shift_check_ptm.txt`, `results_metric_linearity.txt` remain historical
records only. Old indexing conflated shuffled and actual augmentation; the
former could overwrite the latter. Old scope calculations also reused a fixed
c across changing targets. The corrected scripts prevent both errors. Old
measured-C percentages do not support the revised manuscript.

`sweep_T_20seed.tsv` stores individual synthetic replicates. The saved PPI
network sweep contains per-cell aggregates and reversal counts over twenty
seeds, not original individual score records. `ppi_consequence.py --sweep`
can regenerate per-seed records, but a fresh run must be labelled as such.
The synthetic implementation reconstructs an earlier unarchived feasibility
experiment; current saved outputs are the manuscript's numerical inputs.
