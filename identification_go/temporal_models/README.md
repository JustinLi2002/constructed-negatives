# GO time-split analysis for Paper 2

This directory contains the exploratory GO extension of the biological benchmarking analysis. The two-panel study figure is in [out/go_model_comparison.pdf](out/go_model_comparison.pdf). The primary estimates are in [out/pooled.tsv](out/pooled.tsv) and the secondary equal-term estimates in [out/term_macro.tsv](out/term_macro.tsv). PLAN.md predates new scoring and POSTHOC.md follows inspection of the primary and secondary estimates. Their SHA-256 files are local time records, not a public registration. All added checks are exploratory. Files in out are derived from a retrospective human GOA analysis, not a prospective CAFA run.

## Reproduction

Use the repository layout. The upstream parser, counting script and GO download manifest are in the parent directory. Check out the released negscope v0.1.0 (commit 7457d3ee8a82b301d12abb23546d750318129eed) at the path shown below. It is a separate project. The raw inputs are external. Use the versions recorded in out/versions.json and the NVIDIA setup recorded in out/inference.json. Recreate work and out in an isolated copy for a fresh run. Do not mix cached embeddings between configurations. Run the following from identification_go/temporal_models under PowerShell, with the recorded packages already installed.

1. Obtain the four files in ../DOWNLOADS.tsv. The current GOA human URL is mutable. For G1 use the archived release 248 when needed, retaining the requested local filename and checking the recorded SHA-256. Do not substitute a newer release. The version and date of the ontology are fixed. Obtain [AlphaMissense_hg38.tsv.gz](https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz) from the official AlphaMissense data distribution and put it under ../../identification_vep/data/alphamissense/. The script checks the original file's SHA-256. Reference residues only are used. Third-party conditions apply. The file header specifies CC BY-NC-SA 4.0.
2. Skip the two phase-0 commands if those intermediates already exist and match. The source reconstruction script checks any existing reference table instead of replacing it. The public Windows DIAMOND executable and Hugging Face ESM2 safetensors checkpoint are downloaded only by fetch.py. Versions, URLs and SHA-256 are recorded. The archive and model weight digests are checked before use. No local package installation is performed.

```powershell
git clone --depth 1 --branch v0.1.0 https://github.com/JustinLi2002/negscope.git ../../identification_retarget/negscope
New-Item -ItemType Directory -Force -Path work,out,../work | Out-Null
python -B ../scripts/g01_parse.py ../data/go_obo_20231115/go-basic.obo ../work --gaf t0=../data/goa_220/goa_human.gaf.220.gz --gaf t1=../data/goa_248_current/goa_human.gaf.gz --gpi ../data/goa_gpi_220/goa_human.gpi.220.gz
python -B ../scripts/g02_counts.py ../work gpi g02_gpi
python -B sequence_source.py
python -B fetch.py
python -B seq.py prepare
python -B seq.py diamond
python -B seq.py embed
python -B targets.py
python -B vote.py
python -B compress.py
python -B pooled.py
python -B within.py
python -B posthoc.py
python -B verify.py
python -B figure.py
```

3. Check out/verification.txt, out/negscope_verification.tsv and the reported sample sizes. The specific reference environment produced 19,039 sequences, 14,999 cases, 270,540,894 controls, 14,233 terms in the pooled analysis, and 298 terms for the secondary equal-term comparison. The pooled target gaps are +0.06467746 and +0.10973690. Driver, precision and library changes can alter near-tied cosine-neighbour assignments. Hashes for regenerated gzip and Parquet files may differ with metadata.

## File guide

- out/pooled.tsv reports both primary contrasts and the available-neighbour sensitivity. Each row is defined by a denominator, comparison and rule. The all subset is primary. common uses exactly the secondary 298 terms. direct restricts incident cases while retaining the original controls. BP, MF and CC are separate strata. G = D_target − D_O. D_tier0/1/2 use 0, 1–9, ≥10 existing direct experimental terms. The id columns are identification limits. The lo and hi columns are sampling intervals. Adjusted limits are meaningful for the four primary changes only.
- out/model_aurocs.tsv gives separate model estimates. E and D indicate ESM2 and DIAMOND votes, F uses the DIAMOND vote fraction, H adds baseline history to E, and Naive is the term prior. Retrieval counts and history slopes are in out/retrieval.tsv. The control definition uses the absence of an observed event at follow-up.
- out/term_support.tsv retains the support check for every term. In out/term_aurocs.tsv and out/term_comparisons.tsv the unit is the term crossed with rule and model or comparison. out/term_macro.tsv and out/term_macro_auroc.tsv aggregate across terms. The macro interval describes term composition, conditional on proteins. Do not apply pooled formulas using a mean W.
- out/paired_bootstrap.tsv.gz stores all pooled draws with row zero denoting the point estimate. Identical resampling indices are used for both contrasts and both rules. F is a sensitivity check. All original scores are held fixed. Exact compression groups controls and cases by protein, regional membership, tier and scores, avoiding sampling of controls. The initial AUROCs and one shared bootstrap draw were compared against negscope. Additional checks used uncompressed observations on all 298 secondary terms.
- out/posthoc_protein.tsv gives the separate paired protein bootstrap on the secondary subset for both aggregation methods. out/pooling_parts.tsv, out/leave_one_out.tsv and the two tie tables are diagnostic only. within_pair_weight uses case count times control count per term. within_case_weight uses the case count alone. within_fraction is the share of pooled case–control comparisons matching on term. Cross-term concordance is derived by subtraction. Tied contributions are net changes in concordance, including half credit for ties, divided by the total number of comparisons within each term.
- The local run also creates out/sequence_coverage.tsv with coverage flags and counts. out/input_hashes.json records the exact upstream intermediates and local binaries. This directory excludes raw data, model weights, executables, sequence files, embeddings and protein-level vote caches. The full local run retains those in resources and work. Exact predictions are reconstructible from the two per-namespace sparse vote matrices and the adjustment in each scores file.


## Interpretation

This endpoint is the appearance of an experimental GO annotation between snapshots. The controls had no such observed gain. Treating them as experimentally verified negatives would change the estimand. Neither pooled comparison reversed. The secondary reversal for annotation history uses equal weights across the 298 terms satisfying both support thresholds. The direction on eligible controls changes when biological process terms are omitted. The numbers of eligible and excluded controls in the model analysis differ from the full GO coverage analysis because model evaluation requires sequence coverage and removes incident cases from controls.

Scripts are MIT-licensed under the repository licence. Data and pretrained weights remain subject to their original terms. See the parent GO manifest, the [AlphaMissense record](https://doi.org/10.5281/zenodo.10813168), [ESM2 checkpoint](https://huggingface.co/facebook/esm2_t12_35M_UR50D), and [DIAMOND release](https://github.com/bbuchfink/diamond/releases/tag/v2.2.9). The example runner fetches the Windows build of DIAMOND. The pinned CUDA calculation used bfloat16.

## Archive verification

The input hash manifest here describes a clean rebuild using the public negscope tag, the four GO inputs and the reference-residue source, without unrelated exploratory intermediates. All archived numerical outputs, including the full compressed bootstrap table, matched that rebuild byte for byte. Only the PDF creation time differed in the figure. Intermediate hashes can depend on checkout line endings, the set of files in the work directory, and binary writer metadata.
