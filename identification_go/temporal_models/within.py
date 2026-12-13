"""Secondary term-specific AUROC and equal-term paired resampling."""
from compress import *
from pooled import RULES,CONTR,derive
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits
def win(scores,y):
    p=np.sort(scores[y])
    return 1.-(np.searchsorted(p,scores,side='left')+np.searchsorted(p,scores,side='right'))/(2.*len(p))
def main():
    check()
    indiv=[];tab=[];tests=[]
    support=pd.read_csv(O/'term_support.tsv',sep='\t').set_index('term')
    for ns in NS:
        ix=np.load(W/f'{ns}_common.npy')
        m=matrices(ns,ix)
        for j,t in enumerate(m['terms'][ix]):
            known=m['known'][:,j]
            control=~known&~m['gained'][:,j]
            y=~known&m['gained'][:,j]
            assert y.sum()==support.loc[t,'cases']>=10
            assert control.sum()==support.loc[t,'controls']
            e=m['ev'][:,j];d=m['dv'][:,j]
            scores={'E':e,'D':d,'F':d/np.maximum(m['donors'],1),
                    'H':m['offset'][e]+m['adjust'],'Naive':np.full(len(y),m['naive'][ix][j])}
            wins={k:win(x,y) for k,x in scores.items()}
            for rule,r in [('SB',m['branch']),('SIB',m['sibling'][:,j])]:
                o=control&r;u=control&~r
                assert o.sum()==support.loc[t,rule+'_O']>=20
                assert u.sum()==support.loc[t,rule+'_U']>=20
                flags={'O':o,'U':u,'target':control}
                flags.update({'t'+str(k):o&(m['tier']==k) for k in range(3)})
                vals={s:{q:x[z].mean() if z.any() else np.nan for q,z in flags.items()} for s,x in wins.items()}
                info=dict(ns=ns,term=t,rule=rule,cases=y.sum(),O=o.sum(),U=u.sum(),W=u.sum()/control.sum())
                for s,reg in vals.items():
                    indiv.append(dict(**info,model=s,**{'AUC_'+k:v for k,v in reg.items()}))
                    if j in [0,1,2]:
                        for q in ('O','U','target'):
                            subset=y|flags[q]
                            ref=roc_auc_score(y[subset],scores[s][subset])
                            tests.append(abs(ref-reg[q]))
                    assert s!='Naive' or all(reg[k]==.5 for k in ['O','U','target'])
                for a,b,name in CONTR:
                    row=derive(dict(**info,contrast=name,**{'D_'+k:vals[a][k]-vals[b][k] for k in flags}))
                    for k in range(3):row['n_t'+str(k)]=flags['t'+str(k)].sum()
                    row['h']=np.nanmax([abs(row['D_t'+str(k)]-row['D_O']) for k in range(3)])
                    row['tiers']=sum(row['n_t'+str(k)]>0 for k in range(3))
                    if row['tiers']<2:row['h']=np.nan
                    row['id_lo']=(1-row['W'])*row['D_O']-row['W']
                    row['id_hi']=(1-row['W'])*row['D_O']+row['W']
                    tab.append(row)
    assert max(tests)<1e-12
    log('sklearn checks',len(tests),'max error',max(tests))
    details=pd.DataFrame(tab)
    single=pd.DataFrame(indiv)
    details.to_csv(O/'term_comparisons.tsv',index=False,sep='\t')
    single.to_csv(O/'term_aurocs.tsv',index=False,sep='\t')
    rows=[];mean_auc=[]
    for tag in ('common',)+NS:
        a=details if tag=='common' else details[details.ns==tag]
        b=single if tag=='common' else single[single.ns==tag]
        for (rule,model),g in b.groupby(['rule','model']):
            mean_auc.append(dict(subset=tag,rule=rule,model=model,terms=len(g),**{k:g['AUC_'+k].mean() for k in ('O','U','target')}))
        n=a.term.nunique()
        ix=np.random.default_rng(20261214).integers(0,n,(1000,n))
        for (rule,name),g in a.groupby(['rule','contrast']):
            assert len(g)==n
            ok=g.h.notna()
            row=dict(subset=tag,rule=rule,contrast=name,terms=n,cases=g.cases.sum(),mean_W=g.W.mean(),
                     h_evaluable=ok.sum(),c_above_h=(g.c>g.h).sum(),point_opposite=((g.D_O*g.D_target)<0).sum(),
                     point_ties=((g.D_O*g.D_target)==0).sum())
            for k in ['D_O','D_U','D_target','G']:
                val=g[k].to_numpy()
                row[k]=val.mean()
                row[k+'_lo'],row[k+'_hi']=np.percentile(val[ix].mean(1),[2.5,97.5])
            assert abs(row['G']-(g.W*(g.D_U-g.D_O)).mean())<1e-12
            rows.append(row)
    df=pd.DataFrame(rows)
    df.to_csv(O/'term_macro.tsv',sep='\t',index=False)
    pd.DataFrame(mean_auc).to_csv(O/'term_macro_auroc.tsv',sep='\t',index=False)
    print(df.head(6)[['rule','contrast','terms','cases','mean_W','D_O','D_U','D_target','G','G_lo','G_hi','h_evaluable','c_above_h']].round(5).to_string(index=False))
if __name__=='__main__':
    with threadpool_limits(2):main()
