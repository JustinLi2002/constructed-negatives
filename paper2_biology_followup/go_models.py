"""Sequence and annotation-history models for a frozen GO annotation follow-up."""
from functools import cache
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

OUT = Path(__file__).resolve().parent
WORK = OUT.parent / "identification_go/work"
EXP = set("EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP".split())
AA = "ACDEFGHIKLMNPQRSTVWY"
lookup = np.full(256,-1,dtype=int)
for i,ch in enumerate(AA):
    lookup[ord(ch)] = i


def composition(seq):
    a = lookup[np.frombuffer(seq.encode("ascii"),dtype=np.uint8)]
    n = (a >= 0).sum()
    singles = np.bincount(a[a>=0],minlength=20)/max(1,n)
    valid = (a[:-1]>=0)&(a[1:]>=0)
    pairs = 20*a[:-1][valid]+a[1:][valid]
    doubles = np.bincount(pairs,minlength=400)/max(1,len(pairs))
    return n/len(a),np.r_[singles,doubles,np.log1p(len(a))]


def prepare():
    gpi = pd.read_parquet(WORK/"gpi.parquet").query("canonical")
    proteins = pd.Index(sorted(set(gpi.protein)))
    terms = pd.read_parquet(WORK/"obo_terms.parquet").query("not obsolete").set_index("go_id")
    tid = terms.index
    ed = pd.read_parquet(WORK/"obo_edges.parquet").query("not cross_ns")
    parents = ed[ed.child.isin(tid)&ed.parent.isin(tid)].groupby("child").parent.agg(set).to_dict()
    @cache
    def ancestors(term):
        terms_here={term}
        for parent in parents.get(term,()):
            terms_here.update(ancestors(parent))
        return terms_here
    lookup_term = dict(zip(tid,range(len(tid))))
    line, column = [],[]
    for i,t in enumerate(tid):
        anc=ancestors(t)
        line.extend([i]*len(anc))
        column.extend(lookup_term[a] for a in anc)
    A=sparse.csr_matrix((np.ones(len(line),bool),(line,column)),shape=(len(tid),len(tid)))
    def matrix(frame,propagate=True):
        p=proteins.get_indexer(frame.protein)
        t=tid.get_indexer(frame.go_id)
        keep=(p>=0)&(t>=0)
        D=sparse.csr_matrix((np.ones(sum(keep),bool),(p[keep],t[keep])),shape=(len(proteins),len(tid)))
        return ((D @ A) if propagate else D).tocsc()
    g0=pd.read_parquet(WORK/"gaf_t0.parquet")
    g1=pd.read_parquet(WORK/"gaf_t1.parquet")
    pos=g0[~g0.is_not & g0.go_id.notna()]
    exp=pos[pos.evid.isin(EXP)]
    M,E0=matrix(pos),matrix(exp)
    primary=pd.read_parquet(WORK/"g02_gpi_per_term.parquet").query(
        "base=='primary' and rule=='SB' and primary_3_300").set_index("go_id")
    ix=tid.get_indexer(primary.index)
    np.testing.assert_array_equal(np.diff(M.indptr)[ix],primary.n_any0)
    primary["baseline_exp"]=np.diff(E0.indptr)[ix]
    selected=primary.reset_index().sort_values(["ns","baseline_exp","go_id"],ascending=[True,False,True]
                    ).groupby("ns",sort=False).head(12).copy()
    selected["name"]=terms.loc[selected.go_id,"name"].to_numpy()
    selected[["go_id","name","ns","n_any0","baseline_exp"]].to_csv(OUT/"go_selected_terms.tsv",sep="\t",index=False)
    e1=g1[g1.evid.isin(EXP)]
    return proteins,tid,primary,selected,pos,exp,M,E0,matrix(e1[~e1.is_not]),matrix(e1[e1.is_not],False)


def main():
    proteins,tid,primary,selected,pos,exp,M,E0,E1,N1=prepare()
    seqs=pd.read_csv(OUT.parent/"identification_vep/work/am_sequences.tsv.gz",sep="\t",usecols=["uniprot","sequence"])
    assert seqs.uniprot.is_unique
    seqs=seqs.set_index("uniprot").sequence.reindex(proteins)
    keep,X,fold=[],[],[]
    for i,s in enumerate(seqs):
        if pd.isna(s) or not s:
            continue
        fraction,features=composition(s)
        if fraction>=.95:
            keep.append(i)
            X.append(features)
            fold.append(int.from_bytes(sha256(s.encode()).digest()[:8],"big")%3)
    keep=np.array(keep)
    X,fold=np.array(X),np.array(fold)
    ids=proteins[keep]
    summary=[dict(universe=len(proteins),has_sequence=seqs.notna().sum(),kept=len(ids),distinct_terms=len(selected))]
    pd.DataFrame(summary).to_csv(OUT/"go_sequence_coverage.tsv",sep="\t",index=False)
    def col(mat,j):
        return mat[:,[j]].toarray().ravel()
    ph=pd.read_csv(OUT/"pharos400_tdls_canonicals.csv",usecols=["uniprot_id","tdl"]).set_index("uniprot_id")
    assert ph.index.is_unique
    tdl=ph.tdl.reindex(proteins).fillna("unmapped")
    prof=[]
    for ns,g in primary.groupby("ns"):
        cols=tid.get_indexer(g.index)
        known=np.asarray(M[:,cols].sum(axis=1)).ravel()
        eligible=proteins.isin(pos.loc[pos.ns==ns,"protein"])
        for cat in sorted(tdl.unique()):
            mass=len(cols)-known
            group=(tdl==cat).to_numpy()
            prof.append(dict(branch=ns,tdl=cat,O=mass[group&eligible].sum(),U=mass[group&~eligible].sum()))
        assert prof and sum(r["U"] for r in prof if r["branch"]==ns)==g.den_U.sum()
        assert sum(r["O"] for r in prof if r["branch"]==ns)==g.den_O.sum()
    profile=pd.DataFrame(prof)
    profile["W"]=profile.U/(profile.U+profile.O)
    profile.to_csv(OUT/"go_profiles.tsv",sep="\t",index=False)
    rows=[]
    for term in selected.itertuples():
        j=tid.get_loc(term.go_id)
        elig_all=proteins.isin(pos.loc[pos.ns==term.ns,"protein"])
        ann,exp0,exp1,neg1=(col(mat,j) for mat in (M,E0,E1,N1))
        gains=(~ann)&exp1
        assert gains[elig_all].sum()==term.num_O and gains[~elig_all].sum()==term.num_U
        elig=elig_all[keep]
        newpos=gains[keep]
        exp0=exp0[keep]
        candidate=~ann[keep]
        unresolved=candidate & ~exp1[keep]
        direct_not=unresolved & neg1[keep]
        history=exp[exp.ns!=term.ns].groupby("protein").go_id.nunique().reindex(ids,fill_value=0).to_numpy()
        augmented=np.column_stack([X,np.log1p(history)])
        for seed in range(20261204,20261207):
            rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
            scores=np.full((len(ids),2),np.nan)
            for f in range(3):
                train_pos=np.flatnonzero((fold!=f)&exp0)
                pool=np.flatnonzero((fold!=f)&candidate&elig)
                neg=rng.choice(pool,min(len(pool),4*len(train_pos)),replace=False)
                train=np.r_[train_pos,neg]
                labels=np.r_[np.ones(len(train_pos)),np.zeros(len(neg))]
                for model,features in enumerate([X,augmented]):
                    scaler=StandardScaler().fit(features[train])
                    lr=LogisticRegression(C=1.,solver="liblinear",max_iter=400,random_state=seed)
                    lr.fit(scaler.transform(features[train]),labels)
                    assert lr.n_iter_.max()<lr.max_iter
                    scores[fold==f,model]=lr.decision_function(scaler.transform(features[fold==f]))
            assert np.isfinite(scores).all()
            for endpoint,control in [("experimental_NOT",direct_not),("annotation_acquisition",unresolved)]:
                row=dict(go_id=term.go_id,ns=term.ns,endpoint=endpoint,seed=seed,
                         positives=int(newpos.sum()),O=int((control&elig).sum()),U=int((control&~elig).sum()))
                row["passes"]=row["positives"]>=10 and min(row["O"],row["U"])>=20
                if row["passes"]:
                    for reg,n in [("O",control&elig),("U",control&~elig),("all",control)]:
                        use=n|newpos
                        a,b=(roc_auc_score(newpos[use],scores[use,k]) for k in range(2))
                        row["seq_"+reg]=a
                        row["aug_"+reg]=b
                        row["delta_"+reg]=b-a
                    W=row["U"]/(row["O"]+row["U"])
                    expected=row["delta_O"]*(1-W)+row["delta_U"]*W
                    assert np.isclose(expected,row["delta_all"],atol=1e-9)
                rows.append(row)
    result=pd.DataFrame(rows)
    result.to_csv(OUT/"go_model_terms.tsv",sep="\t",index=False)
    print(summary)
    print(result.groupby("endpoint").passes.sum()/3)
    if result.passes.any():
        print(result[result.passes].groupby(["endpoint","seed"])[["delta_O","delta_U","delta_all"]].mean())

if __name__=="__main__":
    main()
