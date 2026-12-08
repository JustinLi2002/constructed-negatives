"""Recover coverage counts within protein-length and linked-literature strata."""
from collections import defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy import sparse

OUT = Path(__file__).resolve().parent
FOLLOW = OUT.parent
BASE = FOLLOW.parent
IDENT = BASE / "identification"
sys.path.insert(0, str(IDENT))
from cl3_exclusion import config_threshold, load_edges
from scope_reanalysis import geometry, load_annotations, TASKS

NA = "unmapped"
EXP = set("EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP".split())


def read_fasta(path):
    records = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                key = line[1:].split()[0]
                assert key not in records
                records[key] = []
            else:
                records[key].append(line.strip())
    return {k: "".join(v) for k,v in records.items()}


def unique_keys(rows):
    hits = defaultdict(set)
    for key, acc in rows:
        if key and acc:
            hits[key].add(acc)
    return {k: next(iter(v)) for k,v in hits.items() if len(v) == 1}


def length_band(n):
    if n is None:
        return NA
    if n < 300:
        return "<300"
    return "300-699" if n < 700 else ">=700"


def paper_band(gene_id, counts):
    if not gene_id:
        return NA
    n = counts.get(gene_id, 0)
    if n == 0:
        return "0"
    if n < 10:
        return "1-9"
    if n < 50:
        return "10-49"
    return "50-199" if n < 200 else ">=200"


def summarise(feature, labels, eligible, excluded):
    frame = pd.DataFrame({"group_a": np.asarray(labels), "O": np.asarray(eligible,dtype=np.int64),
                          "U": np.asarray(excluded,dtype=np.int64)})
    assert frame.group_a.notna().all()
    grouped = frame.groupby("group_a")[["O","U"]].sum().reset_index()
    return grouped.assign(feature=feature, group_b="")


def get_variant_genes(ids):
    # Read the GeneID itself; the phase-0 target stored the symbol of the first gene.
    path = BASE / "identification_vep/data/clinvar/clinvar.vcf.gz"
    out = {}
    pattern = re.compile(rb"(?:^|;)GENEINFO=([^;\s]+)")
    with gzip.open(path, "rb") as f:
        for line in f:
            if line.startswith(b"#"):
                continue
            parts = line.split(b"\t",7)
            vid = parts[2]
            if vid not in ids:
                continue
            assert vid not in out
            match = pattern.search(parts[7])
            genes = set()
            if match:
                genes = {item.rsplit(b":",1)[-1].decode() for item in match[1].split(b"|")}
            out[vid] = next(iter(genes)) if len(genes)==1 and all(g.isdigit() for g in genes) else ""
    assert set(out)==ids
    return out


def pair_counts(graph, degrees, tau, groups, feature):
    values, ix = np.unique(groups, return_inverse=True)
    k = len(values)
    edges = sparse.triu(graph, k=1, format="coo")
    left,right = edges.row,edges.col
    code = np.minimum(ix[left],ix[right])*k + np.maximum(ix[left],ix[right])
    edge_counts = np.bincount(code,minlength=k*k).reshape(k,k)
    edge_ok = degrees[left]*degrees[right] <= tau
    eligible_edges = np.bincount(code[edge_ok],minlength=k*k).reshape(k,k)
    size = np.bincount(ix,minlength=k)
    # Count ordered endpoint pairs first; remove self-pairs and halve only same-group cells.
    low = {int(d): np.bincount(ix[degrees==d],minlength=k) for d in np.unique(degrees) if d<=tau}
    ordered = np.zeros((k,k),dtype=np.int64)
    for d,n in low.items():
        for other,m in low.items():
            if d*other<=tau:
                ordered += np.outer(n,m)
    for d,n in low.items():
        if d*d<=tau:
            ordered[np.diag_indices(k)] -= n
    rows = []
    for i,j in zip(*np.triu_indices(k)):
        total = (size[i]*(size[i]-1)//2 if i==j else size[i]*size[j]) - edge_counts[i,j]
        eligible = (ordered[i,j]//2 if i==j else ordered[i,j]) - eligible_edges[i,j]
        assert 0<=eligible<=total
        if total:
            rows.append(dict(feature=feature,group_a=values[i],group_b=values[j],O=eligible,U=total-eligible))
    return pd.DataFrame(rows)


def go_counts(proteins, labels):
    work = BASE / "identification_go/work"
    terms = pd.read_parquet(work/"obo_terms.parquet").query("not obsolete").set_index("go_id")
    ids = terms.index
    edges = pd.read_parquet(work/"obo_edges.parquet")
    edges = edges[(~edges.cross_ns)&edges.child.isin(ids)&edges.parent.isin(ids)]
    parents = edges.groupby("child").parent.agg(frozenset).to_dict()
    @cache
    def ancestors(t):
        a = {t}
        for p in parents.get(t,()):
            a.update(ancestors(p))
        return a
    term_index = dict(zip(ids,range(len(ids))))
    rows,cols = [],[]
    for i,t in enumerate(ids):
        aa = ancestors(t)
        rows.extend([i]*len(aa))
        cols.extend(term_index[v] for v in aa)
    A = sparse.csr_matrix((np.ones(len(rows),bool),(rows,cols)),shape=(len(ids),len(ids)))
    def inherited(df):
        p,t = proteins.get_indexer(df.protein), ids.get_indexer(df.go_id)
        use = (p>=0)&(t>=0)
        direct = sparse.csr_matrix((np.ones(use.sum(),bool),(p[use],t[use])),
                                   shape=(len(proteins),len(ids)))
        return (direct @ A).tocsc()
    parent_to_child = sparse.csc_matrix((np.ones(len(edges),bool),
        (ids.get_indexer(edges.parent),ids.get_indexer(edges.child))),shape=(len(ids),len(ids)))
    gaf = pd.read_parquet(work/"gaf_t0.parquet")
    pos = gaf[(~gaf.is_not)&gaf.go_id.notna()]
    any0 = inherited(pos)
    non_iea = inherited(pos[pos.evid!="IEA"])
    expected = pd.read_parquet(work/"g02_gpi_per_term.parquet").query("primary_3_300 and base=='primary'")
    result = []
    for ns in ["BP","MF","CC"]:
        target = expected[(expected.ns==ns)&(expected.rule=="SB")]
        j = ids.get_indexer(target.go_id)
        assert min(j)>=0 and len(np.unique(j))==len(j)
        known = any0[:,j]
        np.testing.assert_array_equal(known.getnnz(axis=0),target.n_any0.values)
        available = len(j)-known.getnnz(axis=1)
        here = pos[pos.ns==ns]
        exp = here[here.evid.isin(EXP)]
        depth = exp.groupby("protein").go_id.nunique().reindex(proteins,fill_value=0).to_numpy()
        sib = non_iea @ parent_to_child[:,j]
        sib_mass = sib.getnnz(axis=1)-sib.multiply(known).getnnz(axis=1)
        masses = {"SB":available*proteins.isin(here.protein),"SB-exp":available*(depth>=1),
                  "D3":available*(depth>=3),"D10":available*(depth>=10),"SIB":sib_mass}
        for rule,o in masses.items():
            u = available-o
            old = expected[(expected.ns==ns)&(expected.rule==rule)]
            assert (o.sum(),u.sum())==(old.den_O.sum(),old.den_U.sum())
            assert (o>=0).all() and (u>=0).all()
            for feature,bins in labels.items():
                result.append(summarise(feature,bins,o,u).assign(task="GO",rule=rule,
                                                              scope=ns,unit="protein-term pair"))
    d = pd.concat(result)
    all_ns = d.groupby(["task","rule","unit","feature","group_a","group_b"],as_index=False)[["O","U"]].sum()
    return pd.concat([d,all_ns.assign(scope="all")],ignore_index=True)


def main():
    sources = FOLLOW/"pharos400_tdls_canonicals.csv"
    ph = pd.read_csv(sources,usecols=["uniprot_id","ncbi_id","symbol","ensembl_id","tdl"],dtype=str,
                     keep_default_na=False)
    assert ph.uniprot_id.is_unique
    genes = {a:g for a,g in zip(ph.uniprot_id,ph.ncbi_id) if g.isdigit()}
    symbols = unique_keys(zip(ph.symbol,ph.uniprot_id))
    from_gene = unique_keys((g,a) for a,g in genes.items())
    from_ensp = unique_keys((e,a) for field,a in zip(ph.ensembl_id,ph.uniprot_id)
                             for e in re.findall(r"ENSP\d+",field))
    tdl = ph.set_index("uniprot_id").tdl.to_dict()
    papers = pd.read_csv(OUT/"human_gene_pubmed_counts.tsv",sep="\t",dtype={"gene_id":str}
                         ).set_index("gene_id").linked_pmids.to_dict()
    lengths = {k:len(s) for k,s in read_fasta(IDENT/
        "real_model_ppi/downloads/bernett_tuna/human_swissprot_oneliner.fasta").items()}
    def publications(acc):
        return paper_band(genes.get(acc),papers)
    tables = []
    # The earlier eight residue-weighted PTM denominators use this exact reconstruction.
    ptm_base = BASE/"ptm-audit/extannot_20261102/data/zenodo_x"
    seq = read_fasta(ptm_base/"pdisjoint/proteins.fasta")
    _,positive,depth = load_annotations(ptm_base)
    for task in TASKS:
        frame,old = geometry(seq,positive[task],depth[task],task,10)
        mass = frame.negative_candidates.to_numpy()
        elig = frame.depth.to_numpy()>=10
        bins = {"literature":frame.protein.map(publications),"length":frame.protein.map(lambda a:length_band(len(seq[a]))),
                "tdl":frame.protein.map(tdl).fillna(NA)}
        for feature,groups in bins.items():
            profile = summarise(feature,groups,mass*elig,mass*~elig)
            assert profile[["O","U"]].to_numpy().sum()==old[0]["negative_mass"]
            tables.append(profile.assign(task="PTM",rule=task,scope="reconstruction",unit="candidate site"))
    # All graph nonedges, without sequence-length filtering.
    graph,names = load_edges(str(IDENT/"data/string_phys_700.tsv"))
    degree = np.asarray(graph.sum(axis=1)).ravel().astype(np.int64)
    tau = config_threshold(degree,.064)
    acc = [from_ensp.get(s.removeprefix("9606.")) for s in names]
    string_seq = read_fasta(IDENT/"real_model_ppi/downloads/string_seqs/9606.protein.sequences.v12.0.fa.gz")
    for feature,groups in {"literature":[publications(a) for a in acc],
                           "tdl":[tdl.get(a,NA) for a in acc],
                           "length":[length_band(len(string_seq[k])) for k in names]}.items():
        profile = pair_counts(graph,degree,tau,groups,feature)
        assert (profile.O.sum(),profile.U.sum())==(4334373,53311993)
        tables.append(profile.assign(task="PPI",rule="degree_product",scope="STRING700",unit="unordered nonedge"))
    # Marginal presence in released UPNA negatives; not a pair-level W.
    upna=json.loads((IDENT/"upna_sets.json").read_text())
    eligible = np.array([s in upna["neg"] for s in upna["uni"]])
    acc = [symbols.get(s) for s in upna["uni"]]
    for feature,groups in {"literature":[publications(a) for a in acc],"length":[length_band(lengths.get(a)) for a in acc],
                           "tdl":[tdl.get(a,NA) for a in acc]}.items():
        tables.append(summarise(feature,groups,eligible,~eligible).assign(
            task="PPI",rule="released_negative_presence",scope="UPNA",unit="protein"))
    # VEP publications map by the primary source's GeneID, independently of protein score availability.
    v = pd.read_parquet(BASE/"identification_vep/work/target.parquet").query("y==0").reset_index(drop=True)
    vids = v.vid.astype(str).str.encode("ascii")
    assert vids.is_unique
    vg = get_variant_genes(set(vids))
    clinical_gene = vids.map(vg)
    va = clinical_gene.map(from_gene)
    bins = {"length":[length_band(lengths.get(a)) for a in va],
            "literature":[paper_band(g,papers) for g in clinical_gene],
            "tdl":v.gene.where(v.n_genes==1).map(symbols).map(tdl).fillna(NA)}
    for rule,mask in {"R1":v.k<=3,"R2":v.stars==1,"R3":(v.k==5)|~v.mendelian}.items():
        for feature,groups in bins.items():
            tables.append(summarise(feature,groups,~mask,mask).assign(
                task="VEP",rule=rule,scope="benign_controls",unit="missense SNV"))
    gpi = pd.read_parquet(BASE/"identification_go/work/gpi.parquet").query("canonical")
    proteins = pd.Index(sorted(set(gpi.protein)))
    tables.append(go_counts(proteins,{"literature":[publications(a) for a in proteins],
                                     "length":[length_band(lengths.get(a)) for a in proteins],
                                     "tdl":[tdl.get(a,NA) for a in proteins]}))
    out = pd.concat(tables,ignore_index=True)
    out["total"]=out.O+out.U
    out["excluded_fraction"]=out.U/out.total
    cols=["task","rule","scope","unit","feature","group_a","group_b","O","U","total","excluded_fraction"]
    out=out[cols].sort_values(cols[:7])
    assert not out.duplicated(cols[:7]).any()
    pooled=out.groupby(cols[:5],as_index=False)[["O","U"]].sum()
    assert pooled.groupby(cols[:4])[["O","U"]].nunique().eq(1).all().all()
    out.to_csv(OUT/"coverage_profiles.tsv",sep="\t",index=False)
    pooled.to_csv(OUT/"denominator_checks.tsv",sep="\t",index=False)
    print(f"Saved {len(out)} stratum rows; reconciled {len(pooled)} partitions.")


if __name__=="__main__":
    main()
