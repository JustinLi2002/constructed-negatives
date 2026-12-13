from pathlib import Path
import numpy as np, pandas as pd
from hashlib import sha256
from subprocess import run
from datetime import datetime, timezone
import json,sys
D=Path(__file__).resolve().parent
W=D/'work'
O=D/'out'
R=D/'resources'
B=D.parent/'work'
AM=D.parents[1]/'identification_vep'/'work'/'am_sequences.tsv.gz'
def check():
    for line in (D/'PLAN.sha256').read_text().splitlines():
        date,h,file=line.split()
        assert sha256((D/file).read_bytes()).hexdigest()==h
def log(*s): print(datetime.now(timezone.utc).isoformat(),*s,flush=True)
def prepare():
    check()
    ids=pd.Index(sorted(pd.read_parquet(B/'gpi.parquet').query('canonical').protein))
    f=pd.read_csv(AM,sep='\t').set_index('uniprot').reindex(ids)
    s=f.sequence.fillna('').str.replace('[^ACDEFGHIKLMNPQRSTVWY]','X',regex=True)
    keep=s.str.count('X')<=.05*s.str.len()
    keep&=s.str.len()>0
    f['keep']=keep
    f[['length','unknown','keep']].to_csv(O/'sequence_coverage.tsv',sep='\t')
    assert len(ids)==20595 and keep.sum()==19039
    with (W/'query.fa').open('w',newline='\n') as out:
        for i,t in s[keep].items(): out.write('>'+i+'\n'+t+'\n')
    log('universe, kept, length, unknowns',len(ids),keep.sum(),s[keep].str.len().sum(),s[keep].str.count('X').sum())
def seqs():
    lines=(W/'query.fa').read_text().splitlines()
    ids=np.array([v[1:] for v in lines[::2]])
    assert len(set(ids))==len(ids)==19039 and sorted(ids)==list(ids)
    return ids,lines[1::2]
def diamond():
    check()
    exe=R/'diamond.exe'
    run([exe,'makedb','--in','query.fa','--db','go','--threads','6'],cwd=W,check=True)
    run([exe,'blastp','-d','go','--query','query.fa','--sensitive','--max-target-seqs','0','--evalue','0.001','--outfmt','6','qseqid','sseqid','bitscore','--out','hits.tmp','--block-size','0.2','--index-chunks','4','--threads','6'],cwd=W,check=True)
    (W/'hits.tmp').replace(W/'hits.tsv')
    log('DIAMOND complete')
def embed():
    check()
    import os
    os.environ.update(HF_HUB_OFFLINE='1',HF_HUB_DISABLE_PROGRESS_BARS='1')
    import torch,transformers
    from transformers import EsmModel
    torch.set_num_threads(2)
    torch.manual_seed(20261213)
    assert torch.cuda.is_available()
    ids,seq=seqs()
    meta=dict(torch=torch.__version__,transformers=transformers.__version__,gpu=torch.cuda.get_device_name(),dtype='bfloat16')
    log(meta)
    vocab={t:i for i,t in enumerate((R/'vocab.txt').read_text().splitlines())}
    model,info=EsmModel.from_pretrained(str(R),local_files_only=True,add_pooling_layer=False,output_loading_info=True)
    log(str(info)[:550])
    assert not info['missing_keys']
    model=model.to(device='cuda',dtype=torch.bfloat16).eval()
    todo=[]
    for i,t in enumerate(seq):
        c=(len(t)+1021)//1022
        for j in range(c):
            sub=t[j*len(t)//c:(j+1)*len(t)//c]
            todo.append((len(sub),i,sub))
    todo.sort(reverse=True)
    log('blocks',len(todo))
    out=np.zeros((len(ids),480),np.float64)
    cnt=np.zeros(len(ids),int)
    k=0
    if (W/'progress.npz').exists():
        with np.load(W/'progress.npz') as z:
            out[:]=z['vectors'];cnt[:]=z['n'];k=int(z['k'])
    every=k+1200
    with torch.inference_mode():
        while k<len(todo):
            m=todo[k][0]+2
            count=min(48,max(1,5500//m))
            batch=todo[k:k+count]
            a=np.full((len(batch),m),vocab['<pad>'],np.int64)
            for i,(l,r,t) in enumerate(batch):
                a[i,0]=vocab['<cls>'];a[i,1:l+1]=[vocab[c] for c in t];a[i,l+1]=vocab['<eos>']
            tok=torch.from_numpy(a).to('cuda')
            mask=tok!=vocab['<pad>']
            h=model(input_ids=tok,attention_mask=mask.long()).last_hidden_state
            valid=mask & tok.ne(vocab['<cls>']) & tok.ne(vocab['<eos>'])
            emb=(h.float()*valid.unsqueeze(-1)).sum(1).cpu().numpy()
            assert np.isfinite(emb).all()
            for j,(l,i,t) in enumerate(batch): out[i]+=emb[j];cnt[i]+=l
            k+=len(batch)
            if k>=every or k==count:
                log(k,'of',len(todo),'peak MiB',int(torch.cuda.max_memory_allocated()/2**20))
                np.savez(W/'progress_new.npz',vectors=out,n=cnt,k=k)
                (W/'progress_new.npz').replace(W/'progress.npz')
                every=k+1200
    assert (cnt==np.array(list(map(len,seq)))).all()
    vectors=(out/cnt[:,None]).astype(np.float32)
    assert np.all(np.linalg.norm(vectors,axis=1)>0)
    np.save(W/'esm.npy',vectors)
    (O/'inference.json').write_text(json.dumps({**meta,'parts':k,'residues':int(cnt.sum())},indent=2))
    log('done',vectors.shape)
if __name__=='__main__':
    {'prepare':prepare,'diamond':diamond,'embed':embed}[sys.argv[1]]()
