"""Baseline-only inference. This stage does not read any follow-up annotations."""
from seq import *
from scipy import sparse as sp
from scipy.special import expit
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
from targets import NS
K=30
offset=np.log((np.arange(K+1)+.5)/(K+.5-np.arange(K+1)))
def fit_slope(V,Y,hist):
    # Exact grouped likelihood, including zero votes and proteins with no history.
    x=np.log1p(hist)
    x=x-x.mean()
    vals,group=np.unique(x,return_inverse=True)
    def joint(A):
        c=A.tocoo()
        return np.bincount(group[c.row]*(K+1)+c.data,minlength=len(vals)*(K+1)).reshape(-1,K+1)
    full=joint(V)
    full[:,0]=np.bincount(group)*V.shape[1]-full.sum(1)
    pos=joint(V.multiply(Y))
    pos[:,0]=np.bincount(group,weights=Y.sum(1).A1).astype(int)-pos.sum(1)
    assert (pos>=0).all() and (full>=pos).all() and pos.sum()==Y.nnz
    def f(b):
        z=offset+b[0]+b[1]*vals[:,None]
        res=expit(z)*full-pos
        return (np.logaddexp(z,0.)*full-z*pos).sum()/pos.sum(),np.array([res.sum(),vals@res.sum(1)])/pos.sum()
    opt=minimize(f,[-2.,0.],jac=True,method='BFGS',tol=1e-8)
    assert abs(opt.jac).max()<1e-6,opt
    return opt.x,x
def neighbours(ix,grp,z,hit,donor):
    n=len(ix)
    sel=donor[hit[:,1]]
    a,b=hit[sel].T
    order=pd.Series(a).groupby(a,sort=False).cumcount().to_numpy()
    d=np.full((n,K),-1,int)
    valid=order<K
    d[a[valid],order[valid]]=b[valid]
    e=np.empty((n,K),int)
    choices=np.where(donor)[0]
    zd=np.ascontiguousarray(z[choices].T)
    for i in range(0,n,192):
        block=slice(i,i+192)
        v=z[block] @ zd
        v[grp[block,None]==grp[choices]]= -np.inf
        kth=np.argpartition(-v,K-1,axis=1)[:,:K]
        last=np.min(np.take_along_axis(v,kth,axis=1),axis=1)
        assert np.isfinite(last).all()
        # Resolve possible boundary ties deterministically, with smaller accession first.
        for j in range(len(v)):
            above=np.flatnonzero(v[j]>last[j])
            tie=np.flatnonzero(v[j]==last[j])
            e[i+j]=choices[np.r_[above,tie[:K-len(above)]]]
    return e,d
def vote(x,Y,grp,donor):
    row,col=np.where(x>=0)
    assert (grp[row]!=grp[x[row,col]]).all() and donor[x[row,col]].all()
    mat=sp.csr_matrix((np.ones(len(row),np.int16),(row,x[row,col])),shape=(len(grp),)*2)
    assert mat.max()==1
    res=(mat@Y.astype(np.int16)).tocsr()
    res.eliminate_zeros()
    assert res.max()<=K
    return res.astype(np.uint8)
def main():
    check()
    ids,seq=seqs()
    _,grp=np.unique(seq,return_inverse=True)
    z=np.load(W/'esm.npy').astype(float)
    z/=np.linalg.norm(z,axis=1,keepdims=True)
    t=pd.read_csv(W/'hits.tsv',sep='\t',names=['q','s','bits'],dtype={'q':str,'s':str})
    for c in ('q','s'):t[c]=pd.Index(ids).get_indexer(t[c])
    assert t[['q','s']].min().min()>=0
    t=t[grp[t.q]!=grp[t.s]].sort_values(['q','bits','s'],ascending=[True,False,True])
    hit=t.drop_duplicates(['q','s'])[['q','s']].to_numpy()
    info=[]
    for ns in NS:
        m=np.load(W/f'{ns}_meta.npz')
        Y=sp.load_npz(W/f'{ns}_baseline.npz')
        donor=m['donor']
        assert (Y[~donor].nnz==0)
        e,d=neighbours(ids,grp,z,hit,donor)
        a=vote(e,Y,grp,donor)
        b=vote(d,Y,grp,donor)
        sp.save_npz(W/f'{ns}_ev.npz',a)
        sp.save_npz(W/f'{ns}_dv.npz',b)
        (intercept,beta),x=fit_slope(a,Y,m['history'])
        avail=(d>=0).sum(1)
        np.savez(W/f'{ns}_scores.npz',adjust=x*beta,donors=avail,
                 naive=Y.sum(0).A1/donor.sum(),offset=offset,e=e,d=d)
        info.append(dict(ns=ns,donor_count=int(donor.sum()),no_diamond_hits=int((avail==0).sum()),
            median_hits=float(np.median(avail)),all30=int((avail==K).sum()),intercept=intercept,beta=beta,
            baseline_records=Y.nnz,terms=Y.shape[1]))
        log(info[-1])
    pd.DataFrame(info).to_csv(O/'retrieval.tsv',sep='\t',index=False)
if __name__=='__main__':
    with threadpool_limits(5):main()
