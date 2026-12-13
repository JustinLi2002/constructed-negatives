# GO annotation prediction with Swiss-Prot 2023_05

This post hoc rerun used the [UniProtKB 2023_05 Swiss-Prot archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2023_05/knowledgebase/) dated 8 November 2023, before the 4 December 2023 GOA baseline. The previous [v1.9.0 analysis](https://doi.org/10.5281/zenodo.25148381) used reconstructed reference residues. The event is a subsequent experimental annotation as of 30 November 2026. Controls may have unrecorded functions.

## Coverage and sequence audit

All 20,428 human canonical FASTA sequences agreed with the accompanying Swiss-Prot flat file. Exact primary accession matching recovered 20,334 of the 20,595 proteins in GOA release 220. The 261 unmatched proteins comprised 259 unreviewed entries and two reviewed entries without exact primary accession matches. All matched sequences passed the existing quality criterion. We retained the original 36 selenocysteine residues. No first residue was imputed.

The original sequences all started with X. Of 18,979 shared accessions, 18,624 had equal lengths and 18,481 agreed at every non-X position. Among equal-length sequences, 261 of 10,721,125 jointly standard positions differed. The runs differ in the full sequences and exact-sequence filtering, so the paired difference cannot be attributed to a single residue.

The official sequence set covers all 15,348 cases in the original time split. The 288,963,427 remaining baseline-unannotated pairs on these proteins serve as controls. The same-branch rule excluded 12.15% and the sibling rule 95.47% of these controls. The original label-only coverage estimates, on all 20,595 proteins before identifying cases, are unchanged.

## Pooled AUROC on all 14,233 terms

Each difference compares two models on the same cases. G is the target difference minus the eligible difference. Intervals are based on 1,000 paired protein resamples. E denotes ESM2 neighbour transfer, D denotes DIAMOND and H adds annotation history to E. SB denotes same-branch eligibility and SIB denotes the sibling rule.

| Rule | Models | W | Eligible | Excluded | All controls | G [95% interval] | h | c |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| SB | E − D | 0.12146 | +0.06534 | +0.06327 | +0.06509 | −0.00025 [−0.00027, −0.00023] | 0.00049 | 0.00207 |
| SB | H − E | 0.12146 | +0.09215 | +0.30084 | +0.11750 | +0.02535 [+0.02402, +0.02668] | 0.39045 | 0.20869 |
| SIB | E − D | 0.95474 | +0.05815 | +0.06541 | +0.06509 | +0.00693 [+0.00674, +0.00713] | 0.00159 | 0.00726 |
| SIB | H − E | 0.95474 | +0.02865 | +0.12171 | +0.11750 | +0.08885 [+0.08545, +0.09229] | 0.32569 | 0.09306 |

Under the sibling rule, adding excluded controls increased the two pooled advantages by +0.00693 and +0.08885 AUROC, a 12.8-fold difference in point estimates. Both pooled comparisons retained their sign. Variation across eligible tiers underestimated the regional shift for E versus D and overestimated it for H versus E. The 98.75% intervals for the four changes are in pooled_summary.tsv.

## Same accessions, different sequences

Both source-specific runs restrict donors and queries to the same 18,979 proteins. The official-minus-reconstructed differences below concern G. Each comparison uses the same paired draws conditional on scores. These intervals do not establish equivalence.

| Rule | Model pair | Original G on matched proteins | Swiss-Prot G on matched proteins | Difference [95% interval] |
|---|---|---:|---:|---:|
| SB | ESM2-DIAMOND | −0.000213 | −0.000218 | −0.000005 [−0.000011, −0.00000019] |
| SB | History-ESM2 | +0.020252 | +0.020232 | −0.000020 [−0.000070, +0.000025] |
| SIB | ESM2-DIAMOND | +0.007015 | +0.007006 | −0.000009 [−0.000041, +0.000022] |
| SIB | History-ESM2 | +0.080886 | +0.080799 | −0.000087 [−0.000266, +0.000069] |

## Secondary analysis of annotation history

The original minimum counts retained 305 terms with 5,066 cases and 6,157,874 controls. Comparing exactly these terms under the sibling rule, the pooled gap changed from +0.05671 to +0.12650. Giving terms equal weight and comparing proteins within each function gave −0.01642 [−0.02779, −0.00594] on eligible controls and +0.13191 [+0.12040, +0.14324] on all controls. These 95% intervals resample terms. The additional protein-resampling check in the figure is post hoc. Three invalid protein draws were replaced to obtain 1,000 valid draws.

On the original 298 terms the equal-term gap changed from −0.01586 to +0.13427 with the official sequences. Omitting biological process from the new set left 92 terms and changed the eligible gap to +0.01652. Weighting each term by its number of case–control comparisons gave +0.02321. The negative eligible mean thus depends on term composition and weighting. All secondary estimates condition on follow-up counts.

## Reproduction and verification

All three runs passed the independent eligibility, numerical and model checks. The two matched runs had identical accession order, labels, eligibility masks, annotation history, tiers and control denominators. For the primary and paired checks see the TSV files in this directory and verification.txt in each run. The original v4 analysis and published code remain unchanged. The inference run resumed after a GPU allocation failure. The serial restart retained the original model, batching, precision and seeds.
