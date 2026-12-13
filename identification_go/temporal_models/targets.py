"""Freeze case/control and eligibility masks independently of model scores."""
from seq import *
from functools import cache
from scipy import sparse as sp
EXP=set("EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP".split())
NS=('BP','MF','CC')
def main():
    check()
    terms=pd.read_parquet(B/'obo_terms.parquet').query('not obsolete')
    ti=pd.Index(terms.go_id)
    pi=pd.Index(sorted(pd.read_parquet(B/'gpi.parquet').query('canonical').protein))
    ids,_=seqs()
    take=pi.get_indexer(ids)
    assert (take>=0).all()
    edges=pd.read_parquet(B/'obo_edges.parquet')
    edges=edges.loc[~edges.cross_ns & edges.child.isin(ti) & edges.parent.isin(ti)]
    parents=edges.groupby('child').parent.agg(frozenset).to_dict()
    @cache
    def ancestors(t):
        group={t}
        for p in parents.get(t,()): group.update(ancestors(p))
        return group
    def mat(p,t,shape):
        return sp.csr_matrix((np.ones(len(p),bool),(p,t)),shape=shape)
    def direct(tab):
        p,t=pi.get_indexer(tab.protein),ti.get_indexer(tab.go_id)
        good=(p>=0)&(t>=0)
        return mat(p[good],t[good],(len(pi),len(ti)))
    p=[];q=[]
    for j,t in enumerate(ti):
        a=ancestors(t)
        p.extend([j]*len(a));q.extend(ti.get_loc(y) for y in a)
    closure=mat(p,q,(len(ti),)*2)
    child=mat(ti.get_indexer(edges.parent),ti.get_indexer(edges.child),closure.shape)
    base=pd.read_parquet(B/'gaf_t0.parquet').query('not is_not and go_id.notna()')
    exp=base[base.evid.isin(EXP)]
    known=direct(base)@closure
    train=direct(exp)@closure
    sibling=(direct(base.loc[base.evid!='IEA'])@closure)@child
    fut=pd.read_parquet(B/'gaf_t1.parquet')
    evidence=fut[fut.evid.isin(EXP)]
    positive=evidence[~evidence.is_not]
    new=direct(positive)@closure
    neg=direct(evidence[evidence.is_not])
    recent=direct(positive[(positive.date>20231204)&~((positive.evid=='EXP')&(positive.assigned_by=='UniProt'))])
    old=pd.read_parquet(B/'g02_gpi_per_term.parquet').query("primary_3_300 and base=='primary'")
    def count(tab):return tab.groupby('protein').go_id.nunique().reindex(ids,fill_value=0).to_numpy()
    tables=[]
    for ns in NS:
        sb=old[(old.ns==ns)&(old.rule=='SB')].set_index('go_id').sort_index()
        sib=old[(old.ns==ns)&(old.rule=='SIB')].set_index('go_id').loc[sb.index]
        t=ti.get_indexer(sb.index)
        branch=pi.isin(base[base.ns==ns].protein)
        n=count(exp[exp.ns==ns]);history=count(exp[exp.ns!=ns])
        tier=np.select([n==0,n<=9],[0,1],default=2)
        donor=n>0
        assert not ((~branch[take]) & donor).any()
        np.savez(W/f'{ns}_meta.npz',branch=branch[take],depth=n,tier=tier,history=history,donor=donor,terms=sb.index.to_numpy(dtype='U'))
        matrices={'known':known,'baseline':train,'sibling':sibling,'gained':new,'recent':recent,'neg':neg}
        for label,M in matrices.items():
            sp.save_npz(W/f'{ns}_{label}.npz',M[take,:][:,t].tocsr())
        counts=[]
        for offset in range(0,len(t),256):
            sl=slice(offset,offset+256)
            k=t[sl]
            open_=~known[:,k].toarray()
            gains=new[:,k].toarray() & open_
            in_parent=sibling[:,k].toarray() & open_
            assert not (in_parent & ~branch[:,None]).any()
            for tab,eligible in [(sb,branch[:,None]),(sib,in_parent)]:
                for r,el in [('O',eligible),('U',~eligible)]:
                    assert np.array_equal((open_&el).sum(0),tab['den_'+r].values[sl])
                    assert np.array_equal((gains&el).sum(0),tab['num_'+r].values[sl])
            controls=open_[take]&~gains[take]
            explicit=neg[:,k].toarray()[take]&controls
            g=gains[take]
            row=dict(ns=ns,term=sb.index[sl],cases=g.sum(0),controls=controls.sum(0),
                     direct=(g&recent[:,k].toarray()[take]).sum(0),train=train[:,k][take].sum(0).A1)
            passed=g.sum(0)>=10
            for prefix,el in [('SB',branch[take,None]),('SIB',in_parent[take])]:
                for r,mask in [('O',el),('U',~el)]:
                    row[prefix+'_'+r]=(controls&mask).sum(0)
                    row[prefix+'_not_'+r]=(explicit&mask).sum(0)
                    passed &= row[prefix+'_'+r]>=20
            row['common']=passed
            counts.append(pd.DataFrame(row))
        frame=pd.concat(counts,ignore_index=True)
        np.save(W/f'{ns}_common.npy',frame.common.to_numpy())
        tables.append(frame)
        log(ns,'donors',donor.sum(),'terms',len(frame),'gains',frame.cases.sum(),'common terms',frame.common.sum())
    data=pd.concat(tables,ignore_index=True)
    assert len(data)==14233 and data.term.is_unique
    data.to_csv(O/'term_support.tsv',sep='\t',index=False)
    print(data.sum(numeric_only=True))
if __name__=='__main__':main()
