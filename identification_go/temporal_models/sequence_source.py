"""Reconstruct reference residues without using AlphaMissense scores or clinical records."""
import gzip,sys
from seq import AM
from hashlib import file_digest
def main():
    data=AM.parents[1]/'data'/'alphamissense'/'AlphaMissense_hg38.tsv.gz'
    with data.open('rb') as f:
        assert file_digest(f,'sha256').hexdigest()=='0516cfd71c0767ac8f9c469252d429000e94e02c008b6e3a46d4b4646fcd3475'
    seqs={}
    last=None
    with gzip.open(data,'rb') as f:
        for row in f:
            if row.startswith(b'#'):continue
            rec=row.split(b'\t',8)
            u,pv=rec[5],rec[7]
            key=(u,pv[:-1])
            if key==last:continue
            last=key
            pos=int(pv[1:-1])
            b=seqs.setdefault(u,bytearray())
            if len(b)<pos:b.extend(b'?'*(pos-len(b)))
            b[pos-1]=pv[0]
    rows=[b'uniprot\tlength\tunknown\tsequence']
    for u,b in seqs.items():
        rows.append(b'\t'.join([u,str(len(b)).encode(),str(b.count(b'?')).encode(),bytes(b)]))
    content=b'\n'.join(rows)+b'\n'
    if AM.exists():
        with gzip.open(AM,'rb') as f:assert f.read().replace(b'\r\n',b'\n')==content
        print('Existing sequence table fully reproduced:',len(seqs))
    else:
        AM.parent.mkdir(exist_ok=True,parents=True)
        with gzip.open(AM,'xb') as f:f.write(content)
if __name__=='__main__':main()
