"""Cross-check both official representations and audit baseline coverage."""
from pathlib import Path
import tarfile, gzip, re, io, hashlib, json
from prepare import readfa
import pandas as pd
D=Path(__file__).resolve().parent
meta=json.loads((D/'sources.json').read_text())
ref=dict(readfa(D/'sources/uniprot_sprot.fasta.gz',True))
baseline=pd.read_parquet(D.parent/'work/gpi.parquet').query('canonical').set_index('protein')
miss=set(baseline.query("db_subset=='Swiss-Prot'").index)-set(ref)
extra=set(ref)-set(baseline.index)
matched=set()
secondary={};dat_n=0
with tarfile.open(D/'sources'/meta['url'].split('/')[-1],mode='r|gz') as tar:
    member=tar.next()
    assert member.name=='uniprot_sprot.dat.gz'
    fh=tar.extractfile(member)
    with gzip.GzipFile(fileobj=fh) as f:
        remain=b''
        while True:
            chunk=f.read(4*1024**2)
            if not chunk:break
            batch=(remain+chunk).split(b'\n//\n')
            remain=batch.pop()
            dat_n+=len(batch)
            for x in batch:
                if not re.search(rb'\nOX   NCBI_TaxID=9606(?:;| )',x):continue
                ac=[v.strip().decode() for row in re.findall(rb'\nAC   (.*)',x) for v in row.split(b';') if v.strip()]
                assert ac and ac[0] not in matched,ac
                matched.add(ac[0])
                for v in ac[1:]:
                    if v in miss:secondary[v]=ac[0]
                seq=b''.join(x.split(b'\nSQ   ',1)[1].split(b'\n')[1:]).replace(b' ',b'').decode()
                assert ref[ac[0]]==seq,ac[0]
        assert not remain.strip()
print('DAT, FASTA',dat_n,len(matched),len(ref),sorted(matched^set(ref))[:10])
assert matched==set(ref) and dat_n==570420
g=dict(readfa(D/'full_sp/work/query.fa'))
assert set(g)==set(baseline.index)&set(ref)
assert all(ref[k]==v for k,v in g.items())
q={'n_all':dat_n,'human_dat_fasta_identical':len(matched),'identical_query_sequences':len(g),'absent_primary_reviewed':sorted(miss),'secondary_not_used':secondary,'other_human_entries':len(extra)}
print(q)
(D/'dat_audit.json').write_text(json.dumps(q,indent=2))
