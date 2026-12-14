"""Independent integer cross-check of the interaction extrema and AP/pAUC endpoints.
Usage: python verify.py VALIDATION_WORK RESULTS
"""
from pathlib import Path
from bisect import bisect_left,bisect_right
from fractions import Fraction as F
import sys,csv
import numpy as np
from sklearn.metrics import average_precision_score,roc_auc_score

work,out=map(Path,sys.argv[1:])
def records(f):
    with f.open(encoding='utf8') as fh:return list(csv.DictReader(fh,delimiter='\t'))
d=records(work/'ppi/ppi_input.tsv')
bounds=records(out/'thresholds.tsv')
metrics=records(out/'metrics.tsv' if (out/'metrics.tsv').is_file() else out/'metrics_ppi.tsv')
o,u,n=2733253,31613886,10000
w=F(u,u+o)
pos=[r for r in d if r['y']=='1']
O=[r for r in d if r['eligible']=='1']
U=[r for r in d if r['eligible']=='0']
assert len(pos)==len(O)==len(U)==n
def makez(m):
    p=sorted(float(r[m]) for r in pos)
    return lambda r: 2*n-bisect_right(p,float(r[m]))-bisect_left(p,float(r[m]))
zs={m:makez(m) for m in ['tuna','dscript','tt']}
def avs(rows,a,b):
    return sorted((zs[a](r)-zs[b](r),j) for j,r in enumerate(rows))
def extremes(s,k):
    return [F(sum(t[0] for t in subset),2*n*len(subset)) for subset in [s[:n-k],s[k:]]]
def check(rows,a,b):
    def auc(m):
        neg=sorted(float(x[m]) for x in rows)
        return F(sum(bisect_left(neg,float(r[m]))+bisect_right(neg,float(r[m])) for r in pos),2*n*len(rows))
    return auc(a)-auc(b)
def metric(m,where,key):
    p=np.array([float(t[m]) for t in pos+O+U])
    if where: p[2*n:]=np.max(p)+1 if where==1 else np.min(p)-1
    y=np.repeat([1,0,0],n)
    wt=np.repeat([1.,1-float(w),float(w)],n)
    if key=='AP':
        return average_precision_score(y,p,sample_weight=wt)
    alpha=float(key.split('@')[1])
    score=roc_auc_score(y,p,sample_weight=wt,max_fpr=alpha)
    return .5*alpha**2+(2*score-1)*(alpha-.5*alpha**2)
for h,(a,b) in zip(bounds,[('dscript','tuna'),('tt','tuna'),('tt','dscript')]):
    x,y=avs(O,a,b),avs(U,a,b)
    k,lead=int(h['k_change']),int(h['k_target'])
    for j in sorted({0,lead-1,lead,500,k-1,k}):
        l,r=extremes(x,j)
        p,q=extremes(y,j)
        g=(w*(p-r),w*(q-l))
        t=((1-w)*l+w*p,(1-w)*r+w*q)
        assert (t[0]<=0)==(j>=lead)
        assert (g[0]<=0<=g[1])==(j>=k)
        for rows,idx,mean in [(O,x[:n-j],l),(O,x[j:],r),(U,y[:n-j],p),(U,y[j:],q)]:
            assert check([rows[i] for s,i in idx],a,b)==mean
        if j==500:
            np.testing.assert_allclose([*map(float,t),*map(float,g)],
                      [float(h[key]) for key in ('target_min5','target_max5','change_min5','change_max5')],atol=1e-13,rtol=0)
    rows=[r for r in metrics if r['case']==h['case']]
    assert len(rows)==4
    for r in rows:
        for placement,field in ((1,'lower'),(-1,'upper'),(0,'target')):
            obs=metric(a,placement,r['metric'])-metric(b,-placement,r['metric'])
            assert abs(obs-float(r[field]))<1e-10,(h['case'],field,obs)
    print(h['case'], 'verified with exact fractions at both transitions and independent ROC/AP evaluation')

