"""Assemble the prespecified robustness summaries for the Swiss-Prot extension."""
from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
D=Path(__file__).resolve().parent
orig=D.parent/'temporal_models'
A={'original_v4':orig,'full_sp':D/'full_sp','paired_am':D/'paired_am','paired_sp':D/'paired_sp'}
Z=D/'comparison';Z.mkdir(exist_ok=True)
def out(arm,name):
    return pd.read_table(A[arm]/'out'/(name+'.tsv'+('.gz' if name=='paired_bootstrap' else '')))
def save(x,name):
    pd.DataFrame(x).to_csv(Z/(name+'.tsv'),index=False,sep='\t')
def combined(name):
    return pd.concat([out(key,name).assign(arm=key) for key in A],ignore_index=True)
def run():
    for row in (D/'FROZEN.sha256').read_text().splitlines():
        _,h,n=row.split()
        assert hashlib.sha256((D/n).read_bytes()).hexdigest()==h
    for arm in A:
        assert (A[arm]/'out/verification.txt').exists()
    m=json.loads((D/'coverage.json').read_text())
    c=combined('pooled')
    primary=c[(c.subset=='all')&~c.contrast.str.contains('available')].copy()
    uid=['arm','rule','contrast']
    assert len(primary)==16 and not primary.duplicated(uid).any()
    for _,r in primary.iterrows():
        assert abs((1-r.W)*r.D_O+r.W*r.D_U-r.D_target)<1e-12
        assert abs(abs(r.D_O)/r.W-r.c_star)<1e-12
        assert abs(r.G-r.W*(r.D_U-r.D_O))<1e-12
    save(primary[['arm','rule','contrast','cases','O','U','W','D_O','D_O_lo','D_O_hi','D_U','D_U_lo','D_U_hi','D_target','D_target_lo','D_target_hi','G','G_lo','G_hi','G_lo_adjusted','G_hi_adjusted','h','c','c_star','id_lo','id_hi']],'pooled_summary')
    y=combined('term_macro').query("subset=='common'")
    y=y[~y.contrast.str.contains('available')]
    save(y,'secondary_equal_term')
    p=combined('posthoc_protein')
    save(p[(p.contrast=='History-ESM2')&(p.rule=='SIB')],'secondary_history_protein')
    w=combined('pooling_parts')
    save(w[(w.contrast=='History-ESM2')&(w.rule=='SIB')],'secondary_weighting')
    leave=combined('leave_one_out')
    save(leave[(leave.contrast=='History-ESM2')&(leave.rule=='SIB')],'secondary_omit_namespace')
    save(c[(c.subset=='common')&(c.rule=='SIB')&(c.contrast=='History-ESM2')],'secondary_pooled')
    # Same case/negative masks, tiers and protein order in the paired populations.
    assert (A['paired_am']/'work/query.fa').read_text().splitlines()[::2]==(A['paired_sp']/'work/query.fa').read_text().splitlines()[::2]
    from scipy.sparse import load_npz
    for ns in ['BP','MF','CC']:
        for tag in ('known','sibling','gained','recent','baseline','neg'):
            f,g=[load_npz(A[arm]/'work'/f'{ns}_{tag}.npz') for arm in ('paired_am','paired_sp')]
            assert (f!=g).nnz==0
        e1,e2=[np.load(A[arm]/'work'/f'{ns}_meta.npz') for arm in ('paired_am','paired_sp')]
        for key in e1.files:assert np.array_equal(e1[key],e2[key]),key
    pd.testing.assert_frame_equal(out('paired_am','term_support'),out('paired_sp','term_support'))
    rows=[]
    def add(contrast,rule,kind,key,am,sp):
        x=np.array(sp)-np.array(am)
        assert len(x)==1001 and np.isfinite(x).all()
        lo,hi=np.quantile(x[1:],[.025,.975])
        rows.append(dict(contrast=contrast,rule=rule,aggregation=kind,metric=key,reconstructed=am[0],official=sp[0],difference=x[0],lo=lo,hi=hi))
    ids=['rule','contrast','replicate']
    q1,q2=[out(arm,'paired_bootstrap').set_index(ids).sort_index() for arm in ('paired_am','paired_sp')]
    assert q1.index.equals(q2.index) and np.array_equal(q1.W,q2.W)
    ts1,ts2=[out(arm,'term_comparisons') for arm in ('paired_am','paired_sp')]
    pd.testing.assert_frame_equal(ts1[['ns','term','contrast','rule','cases','O','U']],ts2[['ns','term','contrast','rule','cases','O','U']])
    for rule in ('SB','SIB'):
        for contrast in ('ESM2-DIAMOND','History-ESM2'):
            for key in ('D_O','D_U','D_target','G'):
                a,b=[x.loc[(rule,contrast),key].to_numpy() for x in (q1,q2)]
                add(contrast,rule,'pooled_protein_resampling',key,a,b)
                a,b=[x.loc[(x.rule==rule)&(x.contrast==contrast),key].to_numpy() for x in (ts1,ts2)]
                ix=np.random.default_rng(20261214).integers(0,len(a),(1000,len(a)))
                for arm,v in zip(('paired_am','paired_sp'),(a,b)):
                    ref=y[(y.arm==arm)&(y.rule==rule)&(y.contrast==contrast)].iloc[0]
                    assert np.allclose(np.quantile(v[ix].mean(1),[.025,.975]),[ref[key+'_lo'],ref[key+'_hi']],atol=1e-12,rtol=0)
                add(contrast,rule,'equal_term_resampling',key,np.r_[a.mean(),a[ix].mean(1)],np.r_[b.mean(),b[ix].mean(1)])
    save(rows,'paired_differences')
    orig_terms=set(out('original_v4','term_support').query('common').term)
    assert len(orig_terms)==298
    fixed=[];stats=[]
    for key in A:
        v=out(key,'term_support')
        mask=v.term.isin(orig_terms)
        assert mask.sum()==298 and v[mask].common.all()
        t=out(key,'term_comparisons')
        for rule in ('SB','SIB'):
            z=t[t.term.isin(orig_terms)&(t.rule==rule)&(t.contrast=='History-ESM2')]
            assert len(z)==298 and set(z.term)==orig_terms
            fixed.append(dict(arm=key,rule=rule,n=len(z),cases=z.cases.sum(),controls=(z.O+z.U).sum(),**{k:z[k].mean() for k in ['D_O','D_U','D_target','G']},without_BP=z[z.ns!='BP'].D_O.mean()))
        stats.append(dict(arm=key,n_proteins=m['am'] if key=='original_v4' else m[key]['n'],n_terms=len(v),n_cases=v.cases.sum(),n_controls=v.controls.sum(),explicit_NOT=(v.SB_not_O+v.SB_not_U).sum(),direct=v.direct.sum(),n_secondary=v.common.sum(),secondary_cases=v[v.common].cases.sum(),secondary_controls=v[v.common].controls.sum(),added_terms=len(set(v[v.common].term)-orig_terms)))
    save(fixed,'fixed_298');save(stats,'populations')
    print('Checks passed. All matched region, label, donor eligibility, threshold and history arrays agree exactly. Paired resampling indices and term intervals verified.')
    print(pd.DataFrame(stats).to_string(index=False))
    print(primary[['arm','contrast','rule','W','D_O','D_U','D_target','G','G_lo','G_hi','h','c']].round(6).to_string(index=False))
    print(pd.DataFrame(fixed).round(6).to_string(index=False))
if __name__=='__main__':run()
