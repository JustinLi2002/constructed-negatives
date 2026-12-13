"""Exact sufficient counts for the pooled AUROC, keeping protein identities."""
from targets import *
def matrices(ns,cols=None):
    m=dict(np.load(W/f'{ns}_meta.npz'))
    m.update({k:v for k,v in np.load(W/f'{ns}_scores.npz').items() if k in ('adjust','offset','donors','naive')})
    m['mask']=np.load(W/f'{ns}_common.npy')
    for name in ['ev','dv','known','gained','recent','sibling']:
        x=sp.load_npz(W/f'{ns}_{name}.npz')
        m[name]=x if cols is None else x[:,cols].toarray()
    return m
def cells(m,sl):
    known,hit,recent,parent,e,d=[m[k][sl].toarray() for k in ['known','gained','recent','sibling','ev','dv']]
    sb=m['branch'][sl]
    status=np.where(parent,2,sb[:,None].astype('int8'))
    assert not (parent & ~sb[:,None] & ~known).any()
    status[hit]=3
    status[hit&recent]=4
    status[known]=-1
    return status,e,d
def group(status,e,d,start,ns,common):
    # Masked baseline pairs occupy an extra bucket, discarded below.
    a=np.arange(len(status),dtype='int32')[:,None]*6
    code=((a+status+1)*31+e)*31+d
    freq=np.bincount(code.ravel())
    ix=np.flatnonzero(freq)
    ix=ix[(ix//961)%6!=0]
    return pd.DataFrame(dict(i=start+ix//5766,region=(ix//961)%6-1,E=ix//31%31,D=ix%31,n=freq[ix],ns=ns,common=int(common)))
def main():
    check()
    s=pd.read_csv(O/'term_support.tsv',sep='\t')
    prior=[]
    for ns in NS:
        m=matrices(ns)
        allframes=[]
        for start in range(0,len(m['branch']),192):
            sl=slice(start,start+192)
            status,e,d=cells(m,sl)
            for common in (True,False):
                ix=np.where(m['mask']==common)[0]
                allframes.append(group(status[:,ix],e[:,ix],d[:,ix],start,ns,common))
        df=pd.concat(allframes,ignore_index=True)
        idx=df.i.to_numpy()
        df['H']=m['offset'][df.E.to_numpy()]+m['adjust'][idx]
        df['F']=df.D.to_numpy()/np.maximum(m['donors'][idx],1)
        df['tier']=m['tier'][idx]
        df.to_parquet(W/f'{ns}_pooled.parquet',index=False)
        for common in (0,1):
            x=s[(s.ns==ns)&(s.common==common)]
            f=df[df.common==common].groupby('region').n.sum().reindex(range(5),fill_value=0)
            assert list(f)==[x.SB_U.sum(),(x.SB_O-x.SIB_O).sum(),x.SIB_O.sum(),(x.cases-x.direct).sum(),x.direct.sum()],(f,x.sum(numeric_only=True))
        for k,r in enumerate(s[s.ns==ns].itertuples()):
            assert r.term==m['terms'][k]
            for region,count in enumerate([r.SB_U,r.SB_O-r.SIB_O,r.SIB_O,r.cases-r.direct,r.direct]):
                prior.append(dict(ns=ns,region=region,n=count,naive=m['naive'][k],common=int(r.common)))
        log(ns,'compressed',len(df),'from',int(df.n.sum()))
        del df,allframes,m
    pd.DataFrame(prior).to_parquet(W/'prior.parquet',index=False)
if __name__=='__main__':main()
