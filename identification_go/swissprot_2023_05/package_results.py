from pathlib import Path
import json,csv,hashlib,zipfile,shutil
import pandas as pd
from compare import A,D,Z,out
def package():
    zname=D/'GO_SwissProt_2023_05.zip'
    files=[p for p in D.iterdir() if p.is_file() and p.suffix in ['.py','.json','.md','.sha256'] and p.name!='bundle.sha256']
    files.extend(p for p in Z.iterdir() if p.suffix in ['.tsv','.md'])
    for arm in ['full_sp','paired_sp','paired_am']:
        files.extend(p for p in (D/arm/'out').iterdir() if p.is_file() and p.suffix in ['.pdf','.tsv','.txt','.gz','.json'])
    files=[p for p in files if p.name not in ['input_hashes.json'] or 'original_v4' not in p.parts]
    m={f.relative_to(D).as_posix():f.read_bytes() for f in files}
    license_path=D/'LICENSE'
    if not license_path.exists():license_path=D.parents[1]/'identification_retarget/release_go_20261213/LICENSE'
    m['LICENSE']=license_path.read_bytes()
    m['sequence_matching.tsv']=(D/'sequence_matching.tsv').read_bytes()
    for row in m['FROZEN.sha256'].decode().splitlines():
        stamp,digest,name=row.split()
        assert hashlib.sha256(m[name]).hexdigest()==digest, name
    assert not any('work/' in k or 'sources/' in k or 'resources/' in k or 'logs/' in k or b'C:\\Users\\' in v for k,v in m.items())
    m['SHA256SUMS']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in sorted(m.items())).encode()
    with zipfile.ZipFile(zname,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for k,v in sorted(m.items()):z.writestr('swissprot_2023_05/'+k,v)
    with zipfile.ZipFile(zname) as z:
        assert z.testzip() is None
        for k,v in m.items():assert z.read('swissprot_2023_05/'+k)==v
    sha=hashlib.sha256(zname.read_bytes()).hexdigest()
    (D/'bundle.sha256').write_text(sha+'  '+zname.name+'\n')
    print(zname.name,len(m),zname.stat().st_size,sha)
if __name__=='__main__':package()
