"""Create a concise analysis note from the completed and checked estimates."""
from compare import *
def f(x,n=5):
    if x and abs(x)<0.5*10**(-n):
        n=8
    return f'{x:+.{n}f}'.replace('-','−')
def bounds(g,k):
    return f"{f(g[k])} [{f(g[k+'_lo'])}, {f(g[k+'_hi'])}]"
def report():
    read=lambda key:pd.read_table(Z/(key+'.tsv'))
    paired=read('paired_differences')
    primary=read('pooled_summary')
    sel=primary.query("rule=='SIB'")
    main=sel[sel.arm=='full_sp'].set_index('contrast')
    h=main.loc['History-ESM2']
    e=main.loc['ESM2-DIAMOND']
    secondary=read('secondary_equal_term').query("contrast=='History-ESM2' and rule=='SIB'").set_index('arm')
    a=secondary.loc['full_sp']
    fixed=read('fixed_298').query("arm=='full_sp' and rule=='SIB'").iloc[0]
    z=read('secondary_pooled').query("arm=='full_sp'").iloc[0]
    without=read('secondary_omit_namespace').query("arm=='full_sp' and omit=='BP'").iloc[0]
    wt=read('secondary_weighting').query("arm=='full_sp' and region=='O'").iloc[0]
    lines=["# GO annotation prediction with Swiss-Prot 2023_05", "",
      "This post hoc rerun used the [UniProtKB 2023_05 Swiss-Prot archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2023_05/knowledgebase/) dated 8 November 2023, before the 4 December 2023 GOA baseline. The previous [v1.9.0 analysis](https://doi.org/10.5281/zenodo.25148381) used reconstructed reference residues. The event is a subsequent experimental annotation as of 30 November 2026. Controls may have unrecorded functions.", "",
      "## Coverage and sequence audit", "",
      "All 20,428 human canonical FASTA sequences agreed with the accompanying Swiss-Prot flat file. Exact primary accession matching recovered 20,334 of the 20,595 proteins in GOA release 220. The 261 unmatched proteins comprised 259 unreviewed entries and two reviewed entries without exact primary accession matches. All matched sequences passed the existing quality criterion. We retained the original 36 selenocysteine residues. No first residue was imputed.", "",
      "The original sequences all started with X. Of 18,979 shared accessions, 18,624 had equal lengths and 18,481 agreed at every non-X position. Among equal-length sequences, 261 of 10,721,125 jointly standard positions differed. The runs differ in the full sequences and exact-sequence filtering, so the paired difference cannot be attributed to a single residue.", "",
      "The official sequence set covers all 15,348 cases in the original time split. The 288,963,427 remaining baseline-unannotated pairs on these proteins serve as controls. The same-branch rule excluded 12.15% and the sibling rule 95.47% of these controls. The original label-only coverage estimates, on all 20,595 proteins before identifying cases, are unchanged.", "",
      "## Pooled AUROC on all 14,233 terms", "",
      "Each difference compares two models on the same cases. G is the target difference minus the eligible difference. Intervals are based on 1,000 paired protein resamples. E denotes ESM2 neighbour transfer, D denotes DIAMOND and H adds annotation history to E. SB denotes same-branch eligibility and SIB denotes the sibling rule.", "",
      "| Rule | Models | W | Eligible | Excluded | All controls | G [95% interval] | h | c |", "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for _,r in primary[primary.arm=='full_sp'].iterrows():
        lines.append(f"| {r.rule} | {'E − D' if r.contrast.startswith('ESM2') else 'H − E'} | {r.W:.5f} | {f(r.D_O)} | {f(r.D_U)} | {f(r.D_target)} | {bounds(r,'G')} | {r.h:.5f} | {r.c:.5f} |")
    lines+=['',f'Under the sibling rule, adding excluded controls increased the two pooled advantages by {f(e.G)} and {f(h.G)} AUROC, a {h.G/e.G:.1f}-fold difference in point estimates. Both pooled comparisons retained their sign. Variation across eligible tiers underestimated the regional shift for E versus D and overestimated it for H versus E. The 98.75% intervals for the four changes are in pooled_summary.tsv.', '',
      '## Same accessions, different sequences','',
      'Both source-specific runs restrict donors and queries to the same 18,979 proteins. The official-minus-reconstructed differences below concern G. Each comparison uses the same paired draws conditional on scores. These intervals do not establish equivalence.','',
      '| Rule | Model pair | Original G on matched proteins | Swiss-Prot G on matched proteins | Difference [95% interval] |','|---|---|---:|---:|---:|']
    for r in paired.query("aggregation=='pooled_protein_resampling' and metric=='G'").itertuples():
        lines.append(f'| {r.rule} | {r.contrast} | {f(r.reconstructed,6)} | {f(r.official,6)} | {f(r.difference,6)} [{f(r.lo,6)}, {f(r.hi,6)}] |')
    lines+=['','## Secondary analysis of annotation history','',
      f'The original minimum counts retained {int(a.terms)} terms with 5,066 cases and 6,157,874 controls. Comparing exactly these terms under the sibling rule, the pooled gap changed from {f(z.D_O)} to {f(z.D_target)}. Giving terms equal weight and comparing proteins within each function gave {bounds(a,"D_O")} on eligible controls and {bounds(a,"D_target")} on all controls. These 95% intervals resample terms. The additional protein-resampling check in the figure is post hoc. Three invalid protein draws were replaced to obtain 1,000 valid draws.','',
      f'On the original 298 terms the equal-term gap changed from {f(fixed.D_O)} to {f(fixed.D_target)} with the official sequences. Omitting biological process from the new set left {int(without.terms)} terms and changed the eligible gap to {f(without.D_O)}. Weighting each term by its number of case–control comparisons gave {f(wt.within_pair_weight)}. The negative eligible mean thus depends on term composition and weighting. All secondary estimates condition on follow-up counts.','',
      '## Reproduction and verification','',
      'All three runs passed the independent eligibility, numerical and model checks. The two matched runs had identical accession order, labels, eligibility masks, annotation history, tiers and control denominators. For the primary and paired checks see the TSV files in this directory and verification.txt in each run. The original v4 analysis and published code remain unchanged. The inference run resumed after a GPU allocation failure. The serial restart retained the original model, batching, precision and seeds.']
    (Z/'GO_reanalysis.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
if __name__=='__main__':report()
