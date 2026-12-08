"""Candidate-unit profiles using release-specific targets and Pharos400."""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
IDENT=BASE/"identification"
sys.path.insert(0,str(IDENT))
from cl3_exclusion import load_edges,config_threshold
from scope_reanalysis import load_annotations, geometry, TASKS


def fasta(path):
    seq={}
    key=None
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as f:
        for line in f:
            if line.startswith(">"):
                key=line[1:].split()[0]
                assert key not in seq
                seq[key]=[]
            else:
                seq[key].append(line.strip())
    return {k:"".join(v) for k,v in seq.items()}


def length_band(n):
    return "<300" if n<300 else "300-699" if n<700 else ">=700"


def collapse(p,col,split):
    matches=defaultdict(set)
    for value,accession in zip(p[col].fillna(""),p.uniprot_id):
        for key in split(value):
            if key:
                matches[key].add(accession)
    return {k:tdl[next(iter(v))] for k,v in matches.items() if len(v)==1}


def write_profile(rows,name):
    d=pd.DataFrame(rows)
    d["W"]=d.U/(d.U+d.O)
    d.to_csv(OUT/(name+".tsv"),sep="\t",index=False)
    return d


ph_path=OUT/"pharos400_tdls_canonicals.csv"
assert ph_path.stat().st_size==44614999
assert hashlib.sha256(ph_path.read_bytes()).hexdigest()=="ee8fdc79893235a451ab7a8a4b6099da390ae9ccd341179297d8f8730f801459"
ph=pd.read_csv(ph_path,usecols=["uniprot_id","symbol","ensembl_id","tdl"])
assert ph.uniprot_id.is_unique and ph.tdl.notna().all()
tdl=ph.set_index("uniprot_id").tdl.to_dict()
symbol=collapse(ph,"symbol",lambda x:[x])
ensp=collapse(ph,"ensembl_id",lambda x:re.findall(r"ENSP\d+",x))

# Fixed reconstructed protein universe; counts are all candidate residues on these proteins.
root=BASE/"ptm-audit/extannot_20261102/data/zenodo_x"
seq=fasta(root/"pdisjoint/proteins.fasta")
_,positive,depth=load_annotations(root)
rows=[]
for task in TASKS:
    frame,allrows=geometry(seq,positive[task],depth[task],task,10)
    frame["tdl"]=frame.protein.map(tdl).fillna("unmapped")
    frame["length"]=frame.protein.map(lambda s:length_band(len(seq[s])))
    for feature in ["tdl","length"]:
        for val,g in frame.groupby(feature):
            excluded=g.depth<10
            rows.append(dict(task=task,feature=feature,group=val,proteins=len(g),
                             O=int(g.negative_candidates[~excluded].sum()),U=int(g.negative_candidates[excluded].sum())))
        sub=[r for r in rows if r["task"]==task and r["feature"]==feature]
        assert sum(r["U"]+r["O"] for r in sub)==allrows[0]["negative_mass"]
        assert np.isclose(sum(r["U"] for r in sub)/allrows[0]["negative_mass"],allrows[0]["W"])
write_profile(rows,"ptm_profiles")

# Enumerate unordered STRING nonedges. Region uses the degree product on the original graph.
A,names=load_edges(str(IDENT/"data/string_phys_700.tsv"))
deg=np.asarray(A.sum(axis=1)).ravel().astype(np.int64)
tau=config_threshold(deg,.064)
sequences=fasta(IDENT/"real_model_ppi/downloads/string_seqs/9606.protein.sequences.v12.0.fa.gz")
rows=[]
for feature,groups in [
        ("degree_above_tau",["high" if d>tau else "low" for d in deg]),
        ("length",[length_band(len(sequences[p])) for p in names]),
        ("tdl",[ensp.get(p.removeprefix("9606."),"unmapped") for p in names])]:
    values,idx=np.unique(groups,return_inverse=True)
    k=len(values)
    bins=np.zeros((2,k*k),np.int64)
    for i in range(len(names)-1):
        partners=np.arange(i+1,len(names))
        edges=A.indices[A.indptr[i]:A.indptr[i+1]]
        valid=np.ones(len(partners),bool)
        valid[edges[edges>i]-i-1]=False
        partners=partners[valid]
        code=np.minimum(idx[i],idx[partners])*k+np.maximum(idx[i],idx[partners])
        eligible=deg[i]*deg[partners]<=tau
        for label,mask in enumerate([eligible,~eligible]):
            bins[label]+=np.bincount(code[mask],minlength=k*k)
    assert bins[0].sum()==4334373 and bins[1].sum()==53311993
    for a,b in zip(*np.triu_indices(k)):
        O,U=bins[:,a*k+b]
        if O+U:
            rows.append(dict(feature=feature,endpoint_a=values[a],endpoint_b=values[b],O=O,U=U))
write_profile(rows,"ppi_pair_profiles")

# The released UPNA dataset supports a different, marginal protein-level question.
upna=json.loads((IDENT/"upna_sets.json").read_text())
uni=pd.DataFrame({"symbol":upna["uni"]})
assert uni.symbol.is_unique and len(uni)==17975
uni["tdl"]=uni.symbol.map(symbol).fillna("unmapped")
uni["seen"]=uni.symbol.isin(upna["neg"])
assert uni.seen.sum()==4859
tab=uni.groupby("tdl").seen.agg(proteins="size",appearing="sum")
tab["absent"]=tab.proteins-tab.appearing
tab["fraction_absent"]=tab.absent/tab.proteins
tab.to_csv(OUT/"ppi_released_proteins.tsv",sep="\t")

# VEP target is the original phase-0 benign controls, with no score-based restrictions.
v=pd.read_parquet(BASE/"identification_vep/work/target.parquet").query("y==0").copy()
v["tdl"]=v.gene.where(v.n_genes==1).map(symbol).fillna("unmapped")
rows=[]
for rule,mask in [("R1",v.k<=3),("R2",v.stars==1),("R3",(v.k==5)|~v.mendelian)]:
    for cat,g in v.groupby("tdl"):
        u=int(mask.loc[g.index].sum())
        rows.append(dict(rule=rule,tdl=cat,O=len(g)-u,U=u))
    assert sum(r["U"]+r["O"] for r in rows if r["rule"]==rule)==len(v)
write_profile(rows,"vep_profiles")
print("Reconstruction proteins:",len(seq),"STRING nodes:",len(names),"tau:",tau,
      "Pharos-mapped:",sum(p.removeprefix("9606.") in ensp for p in names),"VEP controls:",len(v))
