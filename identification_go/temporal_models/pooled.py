"""Exact point estimates and shared whole-protein bootstrap via score histograms."""
from seq import *
from targets import NS
from scipy import sparse as sp
from threadpoolctl import threadpool_limits
sys.path.insert(0,str(D.parents[1]/'identification_retarget/negscope/src'))
from negscope.core import Comparison,identification_interval
from negscope.metrics import auroc
CONTR=[('E','D','ESM2-DIAMOND'),('H','E','History-ESM2'),('E','F','ESM2-DIAMOND_available')]
RULES={'SB':1,'SIB':2}
MODELS=['E','D','H','F']
def derive(y):
    w=y['W']
    diff=y['D_U']-y['D_O']
    y['G']=y['D_target']-y['D_O']
    y['c']=abs(diff)
    y['c_star']=abs(y['D_O'])/w
    assert np.allclose(y['G'],w*diff,atol=1e-12,rtol=0.)
    return y
def indexes(names):
    return [('all',np.ones(len(names),bool)),('common',names.common.values==1),('direct',names.region.values!=3)]+[(ns,names.ns.values==ns) for ns in NS]
def one(scores,pos,r,n,tiers=None):
    _,rev=np.unique(scores,return_inverse=True)
    k=rev.max()+1
    def hist(mask):
        return np.bincount(rev[mask],weights=n[mask],minlength=k)[::-1]
    pw=hist(pos)
    result={}
    for rule,cut in RULES.items():
        o=(r>=cut)&~pos
        result[rule]={}
        for reg,mask in [('O',o),('U',r<cut),('target',~pos)]+([] if tiers is None else [('tier'+str(t),o&(tiers==t)) for t in range(3)]):
            result[rule][reg]=auroc(pw,hist(mask))
    return result
def hist_boot(frame,model,reps):
    x=frame[model].to_numpy()
    r=frame.region.to_numpy();p=frame.i.to_numpy()
    idx=r>=3
    values=np.unique(x[idx])
    bins=np.searchsorted(values,x,'left')+np.searchsorted(values,x,'right')
    nr=2*len(values)+1
    bins=bins+nr*np.minimum(r,3)
    mat=sp.csr_matrix((frame.n.to_numpy(dtype=float),(bins,p)),shape=(nr*4,reps.shape[1]))
    out={rule:{k:[] for k in ['O','U','target','W','P','No','Nu']} for rule in RULES}
    for start in range(0,len(reps),48):
        h=(mat @ np.ascontiguousarray(reps[start:start+48].T,dtype=float)).reshape(4,nr,-1)
        pw=h[3]
        order=(np.cumsum(pw[::-1],axis=0)[::-1]-.5*pw)
        P=pw.sum(0)
        def auc(nw):
            return (order*nw).sum(0)/P/nw.sum(0)
        target=auc(h[:3].sum(0))
        for rule,cut in RULES.items():
            o=h[cut:3].sum(0);u=h[:cut].sum(0)
            for k,arr in dict(O=auc(o),U=auc(u),target=target,W=u.sum(0)/(u.sum(0)+o.sum(0)),P=P,No=o.sum(0),Nu=u.sum(0)).items():
                out[rule][k].extend(arr)
    return {rule:{k:np.array(v) for k,v in row.items()} for rule,row in out.items()}
def check_negscope(f,count,rule,A,B):
    good=count>0
    q=f[good]
    cmp=Comparison((q.region>=3).to_numpy(dtype=int),q[A].to_numpy(),q[B].to_numpy(),(q.region>=RULES[rule]).to_numpy(dtype=int),weight=count[good],tier=q.tier.to_numpy())
    return cmp.point()
def main():
    check()
    data=pd.concat([pd.read_parquet(W/f'{ns}_pooled.parquet') for ns in NS],ignore_index=True)
    priors=pd.read_parquet(W/'prior.parquet')
    support=pd.read_csv(O/'term_support.tsv',sep='\t')
    T=len(seqs()[0]);assert data.i.max()+1==T
    rng=np.random.default_rng(20261213)
    reps=np.ones((1001,T),dtype=np.int16)
    for j in range(1,1001):reps[j]=np.bincount(rng.integers(T,size=T),minlength=T)
    boot={}
    for model in MODELS:
        boot[model]=hist_boot(data,model,reps)
        log('protein bootstrap',model)
    pts=[];individual=[];raw=[];checks=[]
    for (subset,idx),(s2,jdx) in zip(indexes(data),indexes(priors)):
        assert subset==s2
        frame=data if subset=='all' else data.loc[idx].reset_index(drop=True)
        n,r,tier=[frame[k].to_numpy() for k in ['n','region','tier']]
        positive=r>=3
        obs={x:one(frame[x].to_numpy(),positive,r,n,tier) for x in MODELS}
        pr=priors.loc[jdx]
        obs['Naive']=one(pr.naive.values,pr.region.values>=3,pr.region.values,pr.n.values)
        for rule,cut in RULES.items():
            Np=n[positive].sum();No=n[(r>=cut)&~positive].sum();Nu=n[r<cut].sum()
            w=Nu/(No+Nu)
            for model in obs:
                z=dict(subset=subset,rule=rule,model=model,cases=Np,O=No,U=Nu,W=w)
                for reg in ['O','U','target']:
                    z['AUC_'+reg]=obs[model][rule][reg]
                    if subset=='all' and model in boot:
                        vec=boot[model][rule][reg]
                        assert abs(vec[0]-z['AUC_'+reg])<1e-12
                        z[reg+'_lo'],z[reg+'_hi']=np.percentile(vec[1:],[2.5,97.5])
                individual.append(z)
            for A,B,name in CONTR:
                ans=derive(dict(W=w,**{'D_'+key:obs[A][rule][key]-obs[B][rule][key] for key in ['O','U','target','tier0','tier1','tier2']}))
                row=dict(subset=subset,contrast=name,rule=rule,cases=Np,O=No,U=Nu,**ans)
                row['id_lo'],row['id_hi']=identification_interval(ans['D_O'],w,counts=(No,Nu))
                row['h']=np.nanmax([abs(ans['D_tier'+str(k)]-ans['D_O']) for k in range(3)])
                for k in range(3):
                    row['tier'+str(k)+'_n']=n[(r>=cut)&~positive&(tier==k)].sum()
                if subset=='all':
                    ba,bb=boot[A][rule],boot[B][rule]
                    out=derive(dict(W=ba['W'],**{'D_'+k:ba[k]-bb[k] for k in ['O','U','target']}))
                    raw.append(pd.DataFrame({'rule':rule,'contrast':name,'replicate':np.arange(1001),**out}))
                    for key,vec in out.items():
                        assert abs(vec[0]-row[key])<1e-11 and np.isfinite(vec).all()
                        row[key+'_lo'],row[key+'_hi']=np.percentile(vec[1:],[2.5,97.5])
                    row['G_lo_adjusted'],row['G_hi_adjusted']=np.percentile(out['G'][1:],[.625,99.375])
                    for j in [0,1]:
                        nc=check_negscope(frame,n*reps[j,frame.i.to_numpy()],rule,A,B)
                        for k in ['W','D_O','D_U','D_target','c','c_star']+([] if j else ['id_lo','id_hi','h']):
                            want=out[k][j] if k in out else row[k]
                            checks.append(dict(rule=rule,contrast=name,rep=j,metric=k,ref=nc[k],actual=want,error=abs(nc[k]-want)))
                            assert abs(nc[k]-want)<1e-10,(k,nc[k],want)
                pts.append(row)
        log('point checks',subset)
    df=pd.DataFrame(pts)
    assert (df.groupby(['subset','contrast']).D_target.std()<1e-12).all()
    df.to_csv(O/'pooled.tsv',index=False,sep='\t')
    pd.DataFrame(individual).to_csv(O/'model_aurocs.tsv',index=False,sep='\t')
    pd.DataFrame(checks).to_csv(O/'negscope_verification.tsv',index=False,sep='\t')
    pd.concat(raw,ignore_index=True).to_csv(O/'paired_bootstrap.tsv.gz',index=False,sep='\t',compression={'method':'gzip','mtime':0})
    print(df.head(6)[['contrast','rule','D_O','D_U','D_target','G','G_lo','G_hi','c','h']].round(5).to_string(index=False))
if __name__=='__main__':
    with threadpool_limits(2):main()
