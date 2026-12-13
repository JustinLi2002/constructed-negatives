"""Build three isolated runs from the original temporal_models scripts. Equations unchanged."""
from pathlib import Path
import datetime,hashlib,shutil
D=Path(__file__).resolve().parent
T=D.parent/'temporal_models'
def save(p,s):
    path=D/p
    if path.exists():assert path.read_text(encoding='utf8')==s
    else:path.write_text(s,encoding='utf8')
def src(p):return (T/p).read_text(encoding='utf8')
def main():
    f=src('seq.py')
    f=f[:f.index("W=D/'work'")]+"""import os
CASE=os.environ['GO_RUN']
assert CASE in ('full_sp','paired_sp','paired_am')
W=D/CASE/'work'
O=D/CASE/'out'
T=D.parent/'temporal_models'
R=T/'resources'
B=D.parent/'work'
AM=D/'sources/uniprot_sprot.fasta.gz'
"""+f[f.index('def check()'):f.index('def prepare()')]+f[f.index('def seqs()'):]
    f=f.replace("==19039 and sorted", "==json.loads((D/'coverage.json').read_text())[CASE]['n'] and sorted").replace("    return ids,lines[1::2]","    assert sha256((W/'query.fa').read_bytes()).hexdigest()==json.loads((D/'coverage.json').read_text())[CASE]['sha256']\n    return ids,lines[1::2]")
    f=f.replace("'prepare':prepare,",'')
    save('seq.py',f)
    for name in ('posthoc.py','vote.py','targets.py','compress.py','within.py','pooled.py','POSTHOC.md','POSTHOC.sha256'):
        if not (D/name).exists():shutil.copyfile(T/name,D/name)
        assert (D/name).read_bytes()==(T/name).read_bytes()
    f=src('verify.py').replace('298-term','outcome-count-qualified term')
    f=f.replace("    assert (len(ts),ts.cases.sum(),ts.controls.sum(),ts.common.sum())==(14233,14999,270540894,298)", """    assert len(ts)==14233 and ts.term.is_unique
    passed=ts.cases>=10
    for side in ('SB','SIB'):
        assert (ts[side+'_O']+ts[side+'_U']==ts.controls).all()
        passed &= (ts[side+'_O']>=20)&(ts[side+'_U']>=20)
    assert (passed==ts.common).all()
    supported=x.query("subset=='all'")
    assert (supported.cases==ts.cases.sum()).all() and (supported.O+supported.U==ts.controls.sum()).all()
    assert (pd.read_table(O/'term_macro.tsv').query("subset=='common'").terms==passed.sum()).all()
    assert sum(sp.load_npz(W/f'{ns}_gained.npz').multiply(sp.load_npz(W/f'{ns}_known.npz')).nnz for ns in NS)>=0
    for ns in NS:
        known=sp.load_npz(W/f'{ns}_known.npz')
        gains=sp.load_npz(W/f'{ns}_gained.npz')
        g=ts.loc[ts.ns==ns]
        assert np.array_equal(len(ids)-np.asarray(known.sum(axis=0)).ravel(),(g.cases+g.controls).to_numpy())
        assert np.array_equal(np.asarray((gains.astype('int32')-gains.multiply(known).astype('int32')).sum(axis=0)).ravel(),g.cases.to_numpy())""")
    f='\n'.join(x for x in f.splitlines() if 'assert sum(sp.load_npz' not in x).rstrip()+'\n'
    save('verify.py',f)
    f=src('figure.py').replace('from seq import O,pd,np','from seq import O,pd,np,seqs').replace('    A=[];B=[]',"""    t=pd.read_table(O/'term_support.tsv')
    c=t.loc[t.common]
    A=[];B=[]""").replace("'14,999 cases and 270,540,894 controls on 19,039 proteins'", "f'{t.cases.sum():,} cases and {t.controls.sum():,} controls on {len(seqs()[0]):,} proteins'").replace("'b    Same 298 terms, same scores, different comparison units'","f'b    Same {len(c)} terms, same scores, different comparison units'").replace("'Adding history to ESM2 on 4,946 cases and 5,631,392 controls'","f'Adding history to ESM2 on {c.cases.sum():,} cases and {c.controls.sum():,} controls'")
    save('figure.py',f)
    for p in D.glob('*.py'):compile(p.read_text(encoding='utf8'),p.name,'exec')
    if not (D/'FROZEN.sha256').exists():
        stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
        files=sorted(D.glob('*.py'))+[D/k for k in ['PLAN.md','coverage.json','sources.json','POSTHOC.md']]
        (D/'FROZEN.sha256').write_text(''.join(f'{stamp} {hashlib.sha256(p.read_bytes()).hexdigest()} {p.name}\n' for p in files))
if __name__=='__main__':main()
