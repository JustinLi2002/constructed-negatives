"""Gene-bootstrap uncertainty on the common-support s04 ranking experiment."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata

OUT = Path(__file__).resolve().parent
WORK = OUT.parent / "identification_vep/work"
t = pd.read_parquet(WORK / "target.parquet")
cols = ["am"] + [c for c in t if c.startswith("pg_") and c != "pg_label"]
directions = [1.]
for c in cols[1:]:
    sub = t[[c, "revel"]].dropna()
    directions.append(np.sign(sub[c].rank().corr(sub.revel.rank())))
d = t.dropna(subset=cols)
y = d.y.to_numpy() == 1
genes, gi = np.unique(d.gene, return_inverse=True)
outside = [d.k <= 3, d.stars == 1, (d.k == 5) | ~d.mendelian]
controls = [~y] + [~y & ~m.to_numpy() for m in outside]
tie_groups = [np.unique(v*d[c].to_numpy(), return_inverse=True)[1] for c,v in zip(cols,directions)]
idx = [np.flatnonzero(m) for m in controls]
prep = [(s[y], [s[i] for i in idx], int(s.max()+1)) for s in tie_groups]

def aucs(w):
    out = np.empty((4,len(cols)))
    pos = w[y]
    neg = [w[i] for i in idx]
    denom = np.array([n.sum()*pos.sum() for n in neg])
    for j,(p,groups,n) in enumerate(prep):
        pw = np.bincount(p,weights=pos,minlength=n)
        above = np.cumsum(pw[::-1])[::-1] - .5*pw
        for k,g in enumerate(groups):
            out[k,j] = (neg[k] @ above[g])/denom[k] if denom[k] else np.nan
    return out

ref = pd.read_csv(WORK / "s04_ranking.tsv",sep="\t")
observed = aucs(np.ones(len(d)))
for r in range(1,4):
    old = ref[ref.rule == f"R{r}"].set_index("predictor").loc[cols]
    np.testing.assert_allclose(observed[[0,r]],old[["auroc_target","auroc_O"]].to_numpy().T,atol=1e-12,rtol=0)
rng = np.random.default_rng(20261204)
B = 1000
boot = np.array([aucs(np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[gi])
                 for _ in range(B)])
i,j = np.triu_indices(len(cols),1)
gaps = observed[:,i]-observed[:,j]
bootgaps = boot[:,:,i]-boot[:,:,j]
summary, pairs, positions = [],[],[]
for r in range(1,4):
    mask=np.isfinite(boot[:,[0,r]]).all(axis=(1,2))
    bg=bootgaps[mask][:,[0,r]]
    g=gaps[[0,r]]
    sd=bg.std(axis=0,ddof=1)
    dev=np.abs(bg-g)
    z=np.divide(dev,sd,out=np.zeros_like(dev),where=sd>0)
    critical=np.quantile(z.max(axis=(1,2)),.95)
    lo,hi=g-critical*sd,g+critical*sd
    supported=((lo[0]>0)&(hi[1]<0)) | ((hi[0]<0)&(lo[1]>0))
    switched=(g[0]*g[1])<0
    flips=((bg[:,0]*bg[:,1])<0).sum(axis=1)
    tau=np.array([kendalltau(x[0],x[r]).statistic for x in boot[mask]])
    summary.append(dict(rule=f"R{r}",n=len(d),genes=len(genes),eligible=int(controls[r].sum()),
                        tau=kendalltau(observed[0],observed[r]).statistic,tau_lo=np.quantile(tau,.025),
                        tau_hi=np.quantile(tau,.975),switches=switched.sum(),
                        switches_lo=np.quantile(flips,.025),switches_hi=np.quantile(flips,.975),
                        simultaneous_switches=supported.sum(),replicates=mask.sum()))
    dl,dh=np.quantile(bg[:,0]-bg[:,1],[.025,.975],axis=0)
    gl,gh=np.quantile(bg,[.025,.975],axis=0)
    for k,(u,v) in enumerate(zip(i,j)):
        pairs.append(dict(rule=f"R{r}",A=cols[u],B=cols[v],O_gap=g[1,k],target_gap=g[0,k],
                          O_lo=gl[1,k],O_hi=gh[1,k],target_lo=gl[0,k],target_hi=gh[0,k],
                          change_lo=dl[k],change_hi=dh[k],sim_O_lo=lo[1,k],sim_O_hi=hi[1,k],
                          sim_target_lo=lo[0,k],sim_target_hi=hi[0,k],
                          switched=switched[k],supported=supported[k]))
    for k,reg in [(r,"O"),(0,"target")]:
        ranks=rankdata(-boot[mask,k,:],axis=1)
        for c,rank,l,h in zip(cols,rankdata(-observed[k]),*np.quantile(ranks,[.025,.975],axis=0)):
            positions.append(dict(rule=f"R{r}",region=reg,predictor=c,rank=rank,lo=l,hi=h))
for name,rows in [("vep_rank_summary",summary),("vep_rank_pairs",pairs),("vep_rank_positions",positions)]:
    pd.DataFrame(rows).to_csv(OUT/(name+".tsv"),sep="\t",index=False)
print(pd.DataFrame(summary).to_string(index=False))
