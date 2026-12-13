# Swiss-Prot 2023_05 sensitivity analysis for the GO time split

This is a local post hoc reanalysis of the GO prediction extension in [constructed-negatives v1.9.0](https://doi.org/10.5281/zenodo.25148381). The published archive still describes the original reconstruction. This supplement is separate. The new outcome remains the appearance of an experimental annotation at follow-up. Pairs without a recorded gain serve as controls for that observation. They may have an unrecorded biological function.

## Three runs

- **full_sp** uses every baseline protein with an exact primary accession in the archived human Swiss-Prot FASTA and at least 95% standard residues. The threshold removed no matched sequence. The original letters are retained, including selenocysteine.
- **paired_sp** uses the archived sequence for each shared accession.
- **paired_am** uses the v1.9.0 reconstructed sequence for each shared accession.

The paired analyses restrict both the donor and query sets to the same 18,979 accessions and use identical labels, rule membership and resampling indices. They rerun alignment, neighbour selection and annotation-history fitting. Fixed embeddings come from the corresponding full run after checking sequence identity. The contrast measures a change of sequence source on a fixed population. It cannot identify the effect of replacing the first residue alone. The original and new full cohorts have different protein and case counts. All original analyses stay in their own directories.

## Reproduce Figure 2 and Tables S16 and S17 with Swiss-Prot alone

Extract this directory under `identification_go` next to `temporal_models` in a fresh, unmodified checkout of constructed-negatives v1.9.0 or the subsequent Swiss-Prot release. Use Windows, CUDA, Python and package versions as recorded in `full_sp/out/versions.json`. Check the supplied SHA256SUMS before rerunning. Some analysis scripts and manifests use Windows line endings. Preserve them on checkout with `core.autocrlf=false`.

For the Swiss-Prot analysis only, obtain the four GO files in `../DOWNLOADS.tsv` and check their dated versions and SHA-256 digests. In the preparation instructions in `../temporal_models/README.md`, run the negscope checkout, the two GO commands (`g01_parse.py` and `g02_counts.py`) and `fetch.py` for DIAMOND and ESM2. Skip AlphaMissense, reconstruction and legacy scoring. From this directory run:

```powershell
python -B official_only.py --prepare-only
python -B official_only.py
```

The first command retrieves the official archive if needed, verifies both formats and checks the input FASTA byte for byte. The second command checks the input and runs the frozen full_sp scoring, evaluation and verification stages. The expected outputs include 20,334 proteins, 15,348 cases, 288,963,427 controls, 14,233 terms and 305 terms for the secondary analysis. See `full_sp/out/verification.txt`, `full_sp/out/pooled.tsv`, `full_sp/out/term_macro.tsv` and `full_sp/out/go_model_comparison.pdf`. Driver or library differences can affect near-tied neighbours. Use the unrounded values in the supplied TSVs to check the reported numbers.

## Reproduce all three runs and Table S18

Use a separate working tree with constructed-negatives v1.9.0 and negscope v0.1.0. Follow the temporal_models README to obtain the four original GO inputs, generate the phase-0 intermediates and reproduce the old temporal_models experiment with its reference table, query.fa, esm.npy and resources. That experiment is needed for the paired analysis. Place this folder at identification_go/swissprot_2023_05 beside identification_go/temporal_models. The input manifest and version file under each arm are evidence from this run. Binary metadata and local paths may vary. Do not mix resumption files from separate versions. Use a fresh working directory to refit.

The reference environment is Windows with CUDA. See full_sp/out/versions.json for exact versions. The inherited code expects diamond.exe in the temporal_models resources directory. Install negscope or place its source at identification_retarget/negscope/src under the same parent as identification_go. The per-accession table sequence_matching.tsv contains identifiers, lengths and agreement counts. It has no sequences or model scores.

Run **python -B reproduce.py** from this folder once the v1.9.0 dependencies above are in place. The wrapper runs the following steps in order and preserves the archived manifest.

1. The downloader retrieves the archived Swiss-Prot package linked in sources.json. It is approximately 1.61 GB. The range downloader reassembles the package and reads the inner FASTA. The wrapper verifies the full archive and FASTA SHA-256 against the distributed sources.json and restores the original manifest timestamp. The archive and derived per-protein sequences are external inputs.
2. Run python -B prepare.py and python -B audit_archive.py. The latter compares all human primary FASTA records with the archived flat-file records. It also checks that every input sequence matches its accession in the official release. The raw input files and large work products are deliberately excluded from the results bundle.
3. Use python -B resume.py for sequential execution, including a fresh run. This uses the same steps and frozen scripts as run.py but avoids concurrent CPU and GPU memory peaks. For this run the original parallel launch stopped at a CUDA allocation error. A saved ESM2 checkpoint was resumed with the same model, precision, seed, batching and segment lengths. The completed inference covered every residue. No estimates or thresholds were changed. The optional parallel runner is retained as a record.
4. Run python -B compare.py once all three verification files are present. It checks every target across rules, all paired case and control masks, donor eligibility, history and tiers, and the paired term resamples. The report and tables in comparison/ give the outcomes and comparisons. Row zero of each paired_bootstrap.tsv.gz holds the point estimates. The remaining 1,000 rows per contrast and rule are whole-protein resamples.

The parent study's PLAN.md and POSTHOC.md describe the inherited models and diagnostic checks. The new PLAN.md records this sensitivity analysis, including the fixed original 298-term check. Its local time record is separate from the later implementation hash file and does not constitute public preregistration. The copied POSTHOC files retain the original analysis dates. The inherited paired protein intervals for the secondary analysis and namespace omissions remain post hoc. FROZEN.sha256 records code and inputs before this run. The independent archive comparison, serial recovery, reporting and packaging utilities have separate final checksums.

The wrapper also calls report.py to regenerate comparison/GO_reanalysis.md. SHA256SUMS covers the distributed files as originally produced. Validate those files before rerunning in a separate copy.

## Interpretation

SB denotes the same-branch rule. SIB denotes sibling eligibility. ESM2-DIAMOND is the difference between two neighbour-vote models. History-ESM2 is the improvement on adding cross-namespace baseline annotation history to the ESM2 vote. ESM2-DIAMOND_available varies the denominator of DIAMOND votes. The prior-only model scores each term equally for every protein.

D_O and D_U are regional AUROC differences, D_target is the difference with all target controls, and G is D_target minus D_O. Each model pair has the same target under both rules. The paired source table reports official minus reconstructed values on the matched proteins. Its intervals are percentile intervals conditional on the scored models and the listed proteins or terms. They are descriptive and do not establish equivalence. Equal-term comparisons are averages of within-term differences. The term set is selected by the amount of observed follow-up information. Do not apply a pooled formula to a mean excluded share.

The code inherits the repository's MIT license. UniProt records and pretrained models remain subject to their respective terms. Third-party raw files, sequence tables, embeddings, executables, model parameters and per-protein scores are not redistributed here.
