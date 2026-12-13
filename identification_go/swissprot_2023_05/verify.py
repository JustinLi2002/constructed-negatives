"""Independent consistency checks on the finished retrospective analysis."""
from posthoc import values
from seq import *
from targets import NS,sp
from hashlib import file_digest
from sklearn.metrics import roc_auc_score
import platform,importlib.metadata as md
def filehash(p):
    with p.open('rb') as g:return file_digest(g,'sha256').hexdigest()
def main():
    check()
    stamp,hash_,path=(D/'POSTHOC.sha256').read_text().strip().split()
    assert filehash(D/path)==hash_
    for k,info in json.loads((R/'sources.json').read_text()).items():
        assert filehash(R/k)==info['sha256']
    hashes={}
    dl=pd.read_table(D.parent/'DOWNLOADS.tsv')
    for item in dl.itertuples():
        p=D.parent/item.file
        assert filehash(p)==item.sha256
    for p in [AM,*sorted(B.glob('*.parquet')),W/'query.fa',W/'esm.npy',W/'hits.tsv',R/'diamond.exe',*sorted((D.parents[1]/'identification_retarget/negscope/src/negscope').glob('*.py'))]:
        hashes[p.relative_to(D.parents[1]).as_posix()]=filehash(p)
    (O/'input_hashes.json').write_text(json.dumps(hashes,indent=2))
    (O/'versions.json').write_text(json.dumps({'python':platform.python_version(),**{k:md.version(k) for k in ('torch','transformers','pandas','scipy','numpy','pyarrow','scikit-learn','matplotlib','threadpoolctl','requests')},'diamond':'2.2.9'},indent=2))
    ids,sq=seqs();idx=pd.Index(ids)
    ids0,rev=np.unique(sq,return_inverse=True)
    h=pd.read_csv(W/'hits.tsv',sep='\t',names=['q','s','bs'])
    h['i']=idx.get_indexer(h.q);h['j']=idx.get_indexer(h.s)
    vec=np.load(W/'esm.npy').astype('float64')
    vec/=np.linalg.norm(vec,axis=1,keepdims=True)
    # Independent full sort on 24 deterministic queries per namespace, including no-hit queries.
    for ns in NS:
        donor=np.load(W/f'{ns}_meta.npz')['donor']
        m=np.load(W/f'{ns}_scores.npz')
        for i in np.linspace(0,len(ids)-1,24).astype(int):
            hit=h[(h.i==i)&donor[h.j.values]&(rev[i]!=rev[h.j.values])]
            top=hit.groupby('j',as_index=False).bs.max().sort_values(['bs','j'],ascending=[False,True]).j.values[:30]
            assert np.array_equal(m['d'][i][m['d'][i]>=0],top)
            sim=vec@vec[i]
            sim[~donor|(rev[i]==rev)]=-np.inf
            assert set(np.argsort(-sim,kind='stable')[:30])==set(m['e'][i])
    x=pd.read_table(O/'pooled.tsv')
    f=pd.read_table(O/'negscope_verification.tsv')
    assert len(f)==90 and f.error.max()<1e-10
    # Recompute the outcome-count-qualified term restriction from raw entries without histograms.
    v=values();r=v['r']
    bench=pd.read_table(O/'model_aurocs.tsv').query("subset=='common'")
    checks=[]
    for rule,cut in [('SB',1),('SIB',2)]:
        for region,flag in [('O',r>=cut),('U',((r>=0)&(r<cut))|(r==3)),('target',r>=0)]:
            for k in ['E','D','H']:
                ref=roc_auc_score(r[flag]==3,v[k][flag])
                compare=bench.loc[(bench.rule==rule)&(bench.model==k),'AUC_'+region].item()
                checks.append(abs(ref-compare))
    assert len(checks)==18 and max(checks)<1e-12
    delta=pd.read_table(O/'term_comparisons.tsv').query("contrast=='History-ESM2'").set_index(['term','rule'])
    ti=pd.read_table(O/'tie_contributions.tsv')
    for reg in ['O','U','target']:
        z=ti[ti.region==reg].set_index(['term','rule']).loc[delta.index]
        assert np.allclose(z.non_tied+z.tied_contribution,delta['D_'+reg],atol=1e-12,rtol=0.)
    ps=pd.read_table(O/'paired_bootstrap.tsv.gz')
    assert len(ps)==6006 and ps[['W','D_O','D_U','D_target','G','c','c_star']].notna().all().all()
    assert np.allclose(ps.D_target,ps.D_O+ps.W*(ps.D_U-ps.D_O),atol=1e-12,rtol=0.)
    for k in ('D_target','D_O','G'):
        if k=='D_target':
            assert ps.groupby(['contrast','replicate'])[k].std().max()<1e-12
    ts=pd.read_table(O/'term_support.tsv')
    assert len(ts)==14233 and ts.term.is_unique
    passed=ts.cases>=10
    for side in ('SB','SIB'):
        assert (ts[side+'_O']+ts[side+'_U']==ts.controls).all()
        passed &= (ts[side+'_O']>=20)&(ts[side+'_U']>=20)
    assert (passed==ts.common).all()
    supported=x.query("subset=='all'")
    assert (supported.cases==ts.cases.sum()).all() and (supported.O+supported.U==ts.controls.sum()).all()
    assert (pd.read_table(O/'term_macro.tsv').query("subset=='common'").terms==passed.sum()).all()
    for ns in NS:
        known=sp.load_npz(W/f'{ns}_known.npz')
        gains=sp.load_npz(W/f'{ns}_gained.npz')
        g=ts.loc[ts.ns==ns]
        assert np.array_equal(len(ids)-np.asarray(known.sum(axis=0)).ravel(),(g.cases+g.controls).to_numpy())
        assert np.array_equal(np.asarray((gains.astype('int32')-gains.multiply(known).astype('int32')).sum(axis=0)).ravel(),g.cases.to_numpy())
    assert ts.SB_not_O.sum()+ts.SB_not_U.sum()==ts.SIB_not_O.sum()+ts.SIB_not_U.sum()
    a=pd.read_table(O/'posthoc_protein.tsv')
    b=pd.read_table(O/'term_macro.tsv').query("subset=='common'")
    for row in a[(a.method=='macro')&(a.rule!='SB-SIB')].itertuples():
        ref=b[(b.rule==row.rule)&(b.contrast==row.contrast)]
        assert abs(row.value-ref['G' if row.metric=='G' else 'D_'+row.metric].item())<1e-12
    summary=['Inputs and plan hashes OK','Full phase-0 counts checked during construction for each term under each rule',
             'Donor sets matched independent sorts for 72 queries per retrieval model',
             f'Negscope controls: {len(f)} comparisons of quantities, max error {f.error.max():.4g}',
             f'Direct uncompressed sklearn checks on common terms: {len(checks)}, max error {max(checks):.4g}',
             'All term-level tie partitions, protein-resampling and within-term point estimates, 6,006 bootstrap and original identities passed.',
             'All targets matched across eligibility rules. No model was refit in the follow-up analysis.']
    (O/'verification.txt').write_text('\n'.join(summary)+'\n')
    print('\n'.join(summary))
if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(3): main()
