"""Reproducible archive retrieval, with validated and resumable HTTPS byte ranges."""
from pathlib import Path
import requests, time, hashlib, concurrent.futures, os, gzip, tarfile, io, json, datetime
D=Path(__file__).resolve().parent
a='uniprot_sprot-only2023_05.tar.gz'
u='https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2023_05/knowledgebase/'+a
size=1609024157
chunk=16*1024*1024
d=D/'sources';d.mkdir(exist_ok=True)
def part(i):
    start=i*chunk;end=min((i+1)*chunk,size)-1
    path=d/f'{a}.{i:03}'
    if path.exists() and path.stat().st_size==end-start+1:return path
    for j in range(6):
        try:
            res=requests.get(u,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'},timeout=(12,65))
            assert res.status_code==206 and res.headers['Content-Range']==f'bytes {start}-{end}/{size}',(res.status_code,res.headers.get('Content-Range'))
            assert len(res.content)==end-start+1
            path.write_bytes(res.content)
            return path
        except Exception as e:
            print('retry',i,j,str(e)[:140],flush=True);time.sleep(2**j)
    raise ValueError(i)
def verify():
    archive=d/a
    assert archive.stat().st_size==size
    with archive.open('rb') as f: ch=hashlib.file_digest(f,'sha256').hexdigest()
    print('sha256',ch,flush=True)
    seen={}
    with gzip.open(archive,'rb') as h:
        with tarfile.open(fileobj=h,mode='r|') as t:
            for member in t:
                print('archive',member.name,member.size,flush=True)
                if not member.isfile():continue
                f=t.extractfile(member)
                if member.name=='uniprot_sprot.fasta.gz':
                    raw=f.read()
                    assert len(raw)==member.size
                    seen[member.name]=hashlib.sha256(raw).hexdigest()
                    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as g:
                        data=g.read()
                    n=data.count(b'\n>')+1
                    print('sequences',n,flush=True)
                    assert n>500000
                    (d/'uniprot_sprot.fasta.gz').write_bytes(raw)
                elif member.name in ('uniprot_sprot.dat.gz','uniprot_sprot.dat.gz.md5'):
                    seen[member.name]=hashlib.file_digest(f,'sha256').hexdigest()
        while h.read(1<<20):pass
    assert 'uniprot_sprot.fasta.gz' in seen
    (D/'sources.json').write_text(json.dumps(dict(url=u,size=size,sha256=ch,members=seen,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
    print('Archive integrity OK',flush=True)
if __name__=='__main__':
    if not (d/a).is_file():
        m=(size+chunk-1)//chunk
        parts=[]
        with concurrent.futures.ThreadPoolExecutor(5) as pool:
            for i,p in enumerate(pool.map(part,range(m))):
                parts.append(p)
                if i%5==0: print(i+1,'of',m,flush=True)
        with (d/(a+'.tmp')).open('wb') as output:
            for p in parts:output.write(p.read_bytes())
        (d/(a+'.tmp')).replace(d/a)
    verify()
