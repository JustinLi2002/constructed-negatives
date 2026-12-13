"""Set up a release-matched validation without reading any new scores."""
from pathlib import Path
import hashlib, json, gzip, re
from collections import Counter
import pandas as pd
D=Path(__file__).resolve().parent
T=D.parent/'temporal_models'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readfa(p,compressed=False):
    with (gzip.open(p,'rt',encoding='ascii') if compressed else p.open('r')) as f:
        k=None
        for l in f:
            if l.startswith('>'):
                if k:yield k,''.join(buf)
                k=l[1:].split()[0]
                if compressed:
                    if ' OX=9606 ' not in l:k=None
                    else:
                        assert k.startswith('sp|')
                        k=k.split('|')[1]
                buf=[]
            elif k:buf.append(l.strip())
        if k:yield k,''.join(buf)
def main():
    assert sha(D/'PLAN.md')==(D/'PLAN.sha256').read_text().split()[1]
    f=D/'sources'/'uniprot_sprot.fasta.gz'
    assert sha(f)=='d07fcd2d511aa7af1f6b4086c2e08e237f4eeba835fef8f573565a0808147715'
    records=list(readfa(f,True))
    ref=dict(records)
    assert len(records)==len(ref)
    legacy=json.loads((T/'out/input_hashes.json').read_text())
    for key in ('query.fa','esm.npy'):assert sha(T/'work'/key)==legacy['identification_go/temporal_models/work/'+key]
    old=dict(readfa(T/'work/query.fa'))
    gpi=pd.read_parquet(T.parent/'work/gpi.parquet').query('canonical').set_index('protein').sort_index()
    assert set(old)<=set(gpi.index) and len(gpi)==20595 and len(old)==19039
    standard=set('ACDEFGHIKLMNPQRSTVWY')
    sp={k:s for k,s in ref.items() if k in gpi.index and s and sum(x not in standard for x in s)<=.05*len(s)}
    common=sorted(old.keys()&sp.keys())
    allowed=set((T/'resources/vocab.txt').read_text().splitlines())
    rare=Counter(x for v in sp.values() for x in v if x not in standard)
    assert set(rare)<=allowed,rare
    data=[]
    for k,r in gpi.iterrows():
        a=old.get(k,'');b=sp.get(k,'')
        matched=bool(a and b)
        same=matched and len(a)==len(b)
        observed=sum(x!='X' and y in standard for x,y in zip(a,b)) if same else None
        mismatch=sum(x!='X' and y in standard and x!=y for x,y in zip(a,b)) if same else None
        data.append(dict(id=k,source=r.db_subset,sp=int(k in sp),am=int(k in old),shared=int(matched),
          sp_length=len(b),am_length=len(a),X_am=a.count('X'),same_length=int(same),
          exact=int(same and a==b),same_rest=int(same and a[1:]==b[1:]),
          all_observed_match=int(same and all(x=='X' or x==y for x,y in zip(a,b))),
          am_first_X_sp_M=int(matched and a[0]=='X' and b[0]=='M'),observed=observed,mismatch=mismatch))
    df=pd.DataFrame(data)
    df.to_csv(D/'sequence_matching.tsv',sep='\t',index=False)
    summary={'human_canonical':len(records),'gpi':len(gpi),'non_standard_residues':dict(rare),'failed_95pct':len(set(ref)&set(gpi.index))-len(sp),
       **{k:int(x) for k,x in df.sum(numeric_only=True).to_dict().items()}}
    print(summary)
    print(pd.crosstab(df.source,[df.sp,df.am]))
    for case,seqs in [('full_sp',sp),('paired_sp',{k:sp[k] for k in common}),('paired_am',{k:old[k] for k in common})]:
        for sub in ('work','out','logs'):(D/case/sub).mkdir(exist_ok=True,parents=True)
        target=D/case/'work/query.fa'
        s=''.join('>'+k+'\n'+seqs[k]+'\n' for k in sorted(seqs))
        if target.exists():assert target.read_text()==s
        else:target.write_bytes(s.encode())
        summary[case]=dict(n=len(seqs),sha256=sha(target))
    (D/'coverage.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
