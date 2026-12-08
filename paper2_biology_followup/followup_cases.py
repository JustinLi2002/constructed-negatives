"""All qualifying temporal cases, with no selection on model performance."""
from pathlib import Path
import numpy as np
import pandas as pd
from go_models import prepare,EXP

OUT=Path(__file__).resolve().parent
WORK=OUT.parent/"identification_go/work"
proteins,tid,primary,selected,pos,exp,M,E0,E1,N1=prepare()
terms=pd.read_parquet(WORK/"obo_terms.parquet").set_index("go_id").name
gpi=pd.read_parquet(WORK/"gpi.parquet").query("canonical").set_index("protein")
g1=pd.read_parquet(WORK/"gaf_t1.parquet")
exp1=g1[(~g1.is_not)&g1.evid.isin(EXP)]
direct=set(zip(exp1.protein,exp1.go_id))
in_branch={ns:set(pos.protein[pos.ns==ns]) for ns in ["BP","MF","CC"]}
rows=[]
for term,q in primary.iterrows():
    j=tid.get_loc(term)
    new=np.setdiff1d(E1.indices[E1.indptr[j]:E1.indptr[j+1]],
                     M.indices[M.indptr[j]:M.indptr[j+1]],assume_unique=True)
    names=proteins[new]
    eligible=np.fromiter((p in in_branch[q.ns] for p in names),dtype=bool,count=len(names))
    assert eligible.sum()==q.num_O and (~eligible).sum()==q.num_U
    rows.extend((p,gpi.loc[p,"symbol"],term,terms[term],q.ns,"O" if e else "U",(p,term) in direct)
                for p,e in zip(names,eligible))
cases=pd.DataFrame(rows,columns=["protein","symbol","go_id","term","branch","same_branch_region","direct_at_followup"])
assert len(cases)==15348 and (cases.same_branch_region=="U").sum()==567
assert not cases.duplicated(["protein","go_id"]).any()
cases.sort_values(["go_id","protein"]).to_csv(OUT/"go_all_followup_pairs.tsv.gz",sep="\t",index=False)

cv=pd.read_csv(OUT.parent/"identification_vep/work/s07_cohort_followup.tsv.gz",
               usecols=["vid","chrom","pos","ref","alt","gene","clnsig","stars","af_max","region",
                        "fu_clnsig","fu_stars","fu_af_max","cat_primary"],sep="\t",dtype=str,
               keep_default_na=False)
benign=cv[(cv.stars.astype(int)>=1)&(cv.cat_primary=="BLB_1plus")].copy()
assert len(benign)==4294 and (benign.region=="U").sum()==4293 and benign.vid.is_unique
benign.sort_values("vid").to_csv(OUT/"vep_all_later_benign.tsv.gz",sep="\t",index=False)
print("GO pairs:",len(cases),"direct at follow-up:",cases.direct_at_followup.sum(),"proteins:",cases.protein.nunique())
print("VEP variants:",len(benign))
