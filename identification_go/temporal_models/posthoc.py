"""Secondary diagnostics dated separately in POSTHOC.md."""
from within import *
from pooled import hist_boot
def values():
    pool=[]
    for ns in NS:
        ix=np.load(W/f'{ns}_common.npy')
        m=matrices(ns,ix)
        cand=~m['known']
        r=np.where(m['sibling'],2,m['branch'][:,None].astype('int8'))
        r[m['gained']]=3
        r[~cand]=-1
        pool.append(dict(terms=m['terms'][ix],ns=np.repeat(ns,ix.sum()),E=m['ev'],D=m['dv'],H=m['offset'][m['ev']]+m['adjust'][:,None],r=r))
    return {k:np.concatenate([p[k] for p in pool],axis=-1) for k in pool[0]}
def resamples(r):
    rng=np.random.default_rng(20261213)
    n=r.shape[0]
    pre=sp.csr_matrix(np.concatenate([r==3,r==2,r==0],axis=1).T.astype('float32'))
    result=[np.ones((1,n),np.int16)]
    got=0
    rejected=0
    while got<1000:
        rr=np.array([np.bincount(rng.integers(n,size=n),minlength=n) for _ in range(min(100,1000-got))],dtype='int16')
        keep=((pre@np.ascontiguousarray(rr.T,dtype='float32'))>0).all(0)
        got+=int(keep.sum());rejected+=int((~keep).sum())
        result.append(rr[keep])
    log('redraws',rejected)
    (O/'protein_redraws.txt').write_text('Valid 1000, rejected '+str(rejected)+'\n')
    return np.concatenate(result)
def macro_boot(s,r,reps):
    # Within each term, exact rank categories relative to case scores.
    # Non-case scores tied in a category earn the same credit against every possible case.
    n,k=r.shape
    left=[];right=[];starts=[];labels=[];width=0
    for t in range(k):
        levels=np.unique(s[r[:,t]==3,t])
        good=r[:,t]>=0
        score=s[good,t]
        ix=np.searchsorted(levels,score,side='left')+np.searchsorted(levels,score,side='right')
        starts.append(width)
        size=2*len(levels)+1
        labels.extend([t]*size)
        left.append((ix+width)*4+r[good,t])
        right.append(np.flatnonzero(good))
        width+=size
    labels=np.array(labels)
    ii,jj=np.concatenate(left),np.concatenate(right)
    M=sp.csr_matrix((np.ones(len(ii),dtype='float64'),(ii,jj)),shape=(width*4,n))
    assert M.nnz==len(ii)
    del left,right,ii,jj
    ans={rule:dict(O=[],U=[],target=[]) for rule in RULES}
    def split_sum(q): return np.add.reduceat(q,starts,axis=0)
    for i in range(0,len(reps),48):
        a=(M@np.ascontiguousarray(reps[i:i+48].T,dtype=float)).reshape(width,4,-1)
        p=a[:,3,:];P=split_sum(p)
        cp=p.cumsum(axis=0)
        before=cp[starts]-p[starts]
        wins=1.-(cp-before[labels]-.5*p)/P[labels]
        assert np.isfinite(wins).all()
        count=split_sum(a[:,:3,:])
        sumwin=split_sum(a[:,:3,:]*wins[:,None,:])
        for rule,z in RULES.items():
            for reg,q in [('O',slice(z,3)),('U',slice(0,z)),('target',slice(0,3))]:
                ans[rule][reg].extend((sumwin[:,q,:].sum(1)/count[:,q,:].sum(1)).mean(0))
    return {k:{v:np.array(x) for v,x in y.items()} for k,y in ans.items()}
def tie_analysis(v):
    rows=[]
    for j,t in enumerate(v['terms']):
        r=v['r'][:,j]
        y=r==3
        e,h=v['E'][:,j],v['H'][:,j]
        change=win(h,y)-win(e,y)
        same=np.zeros(len(e))
        tied=np.zeros(len(e))
        for b in np.unique(e[y]):
            repeat=y&(e==b)
            p=repeat.sum()/y.sum()
            mask=e==b
            same[mask]=(win(h,repeat)[mask]-.5)*p
            tied[mask]=p
        for rule,cut in RULES.items():
            for name,z in [('O',(r>=cut)&(r<3)),('U',(r>=0)&(r<cut)),('target',(r>=0)&(r<3))]:
                rows.append(dict(term=t,ns=v['ns'][j],rule=rule,region=name,tie_fraction=tied[z].mean(),
                     tied_contribution=same[z].mean(),non_tied=(change[z]-same[z]).mean(),D=change[z].mean()))
    df=pd.DataFrame(rows)
    df.to_csv(O/'tie_contributions.tsv',sep='\t',index=False)
    df.groupby(['rule','region'])[['tie_fraction','tied_contribution','non_tied','D']].mean().to_csv(O/'tie_means.tsv',sep='\t')
def main():
    check()
    v=values();reps=resamples(v['r'])
    indiv=pd.read_table(O/'term_comparisons.tsv')
    allf=pd.concat([pd.read_parquet(W/f'{ns}_pooled.parquet').query('common==1') for ns in NS],ignore_index=True)
    mac={};pooled={}
    for k in ['E','D','H']:
        mac[k]=macro_boot(v[k],v['r'],reps)
        pooled[k]=hist_boot(allf,k,reps)
        log('finished',k)
    table=[];parts=[];loo=[]
    base=pd.read_table(O/'pooled.tsv').query("subset=='common'")
    def save(name,rule,method,metric,value):
        assert len(value)==1001 and np.isfinite(value).all()
        lo,hi=np.percentile(value[1:],[2.5,97.5])
        table.append(dict(contrast=name,rule=rule,method=method,metric=metric,value=value[0],lo=lo,hi=hi))
    for a,b,name in CONTR[:2]:
        for rule in RULES:
            g=indiv[(indiv.contrast==name)&(indiv.rule==rule)]
            for ns in NS:
                leave=g[g.ns!=ns]
                loo.append(dict(contrast=name,rule=rule,omit=ns,terms=len(leave),D_O=leave.D_O.mean(),D_target=leave.D_target.mean()))
            for kind,box in [('macro',mac),('pooled',pooled)]:
                delta={k:box[a][rule][k]-box[b][rule][k] for k in ['O','U','target']}
                delta['G']=delta['target']-delta['O']
                for key,y in delta.items():
                    save(name,rule,kind,key,y)
                    if key=='G':continue
                    col='D_'+key
                    ref=base.loc[(base.contrast==name)&(base.rule==rule),col].item()
                    assert abs(y[0]-(g[col].mean() if kind=='macro' else ref))<1e-11
                    if kind=='pooled':
                        gap=y-(mac[a][rule][key]-mac[b][rule][key])
                        save(name,rule,'pooled_minus_macro',key,gap)
                        n=g.O+g.U if key=='target' else g[key]
                        wt=n.to_numpy().astype(float)*g.cases.to_numpy()
                        p=wt.sum()/(n.sum()*float(g.cases.sum()))
                        within=np.average(g[col],weights=wt)
                        parts.append(dict(contrast=name,rule=rule,region=key,pooled=ref,
                                within_fraction=p,within_pair_weight=within,within_case_weight=np.average(g[col],weights=g.cases),
                                within_equal=g[col].mean(),cross=(ref-p*within)/(1-p)))
        for kind,box in [('macro',mac),('pooled',pooled)]:
            diffs={r:box[a][r]['O']-box[b][r]['O'] for r in RULES}
            save(name,'SB-SIB',kind,'O',diffs['SB']-diffs['SIB'])
    df=pd.DataFrame(table)
    df.to_csv(O/'posthoc_protein.tsv',sep='\t',index=False)
    pd.DataFrame(parts).to_csv(O/'pooling_parts.tsv',sep='\t',index=False)
    pd.DataFrame(loo).to_csv(O/'leave_one_out.tsv',sep='\t',index=False)
    tie_analysis(v)
    print(df[(df.contrast=='History-ESM2')&(df.rule=='SIB')].round(5).to_string(index=False))
    print(pd.read_table(O/'tie_means.tsv').round(5).to_string(index=False))
if __name__=='__main__':
    with threadpool_limits(2):main()
