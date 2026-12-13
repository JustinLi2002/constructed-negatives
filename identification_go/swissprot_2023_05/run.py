from pathlib import Path
import datetime,sys,os,hashlib,json,subprocess,concurrent.futures
D=Path(__file__).resolve().parent
T=D.parent/'temporal_models'
def log(*x):print(datetime.datetime.now(datetime.timezone.utc).isoformat(),*x,flush=True)
def step(arm,command):
    for row in (D/'FROZEN.sha256').read_text().splitlines():
        _,h,n=row.split()
        assert hashlib.sha256((D/n).read_bytes()).hexdigest()==h
    p=D/arm/'logs'/command.replace('.py','').replace(' ','_')
    if p.with_suffix('.ok').exists():return
    log(arm,command,'start')
    env=dict(os.environ,GO_RUN=arm,OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',OMP_NUM_THREADS='2')
    with p.with_suffix('.log').open('wb') as stream:
        c=subprocess.run([sys.executable,'-X','utf8','-B','-u',*command.split()],cwd=D,env=env,stdout=stream,stderr=subprocess.STDOUT)
    if c.returncode:raise RuntimeError((p,c.returncode,p.with_suffix('.log').read_text(encoding='utf8',errors='replace')[-800:]))
    p.with_suffix('.ok').write_text(datetime.datetime.now(datetime.timezone.utc).isoformat())
    log(arm,command,'OK')
def restrict(arm):
    import numpy as np
    source=(D/'full_sp' if arm=='paired_sp' else T)/'work'
    target=D/arm/'work'
    rows=(source/'query.fa').read_text().splitlines()
    ix={k:(i,t) for i,(k,t) in enumerate(zip(rows[::2],rows[1::2]))}
    a=(target/'query.fa').read_text().splitlines()
    indices=[]
    for k,t in zip(a[::2],a[1::2]):
        ind,sequence=ix[k];assert sequence==t;indices.append(ind)
    assert len(set(indices))==len(indices)==json.loads((D/'coverage.json').read_text())['shared']
    z=np.load(source/'esm.npy')[indices]
    assert np.isfinite(z).all()
    np.save(target/'esm.npy',z)
    (D/arm/'out/inference.json').write_text(json.dumps({'source':source.parent.name,'sha256':hashlib.sha256((source/'esm.npy').read_bytes()).hexdigest(),'n':len(indices),'exact_subset':True},indent=2))
def analysis(arm,embed=None):
    step(arm,'seq.py diamond');step(arm,'targets.py')
    if embed:embed.result()
    if arm!='full_sp':restrict(arm)
    for name in ('vote','compress','pooled','within','posthoc','verify','figure'):
        step(arm,name+'.py')
    log(arm,'done')
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        gpu=pool.submit(step,'full_sp','seq.py embed')
        am=pool.submit(analysis,'paired_am')
        sp=pool.submit(analysis,'full_sp',gpu)
        concurrent.futures.wait([am,sp],return_when=concurrent.futures.FIRST_COMPLETED)
        paired=pool.submit(analysis,'paired_sp',gpu)
        for x in [gpu,am,sp,paired]:x.result()
    log('DONE')
