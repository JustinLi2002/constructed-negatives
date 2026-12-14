"""Recompute score-completion bounds and paired row deletion thresholds.
Usage: python analyse.py VALIDATION_WORK AP_RESULTS OUT
Work contains ppi/, vep/ and ptm/ as produced by negscope/validation/.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np
base=Path(__file__).resolve().parent
for src in [base/'negscope/src',base.parent/'negscope/src']:
    if src.is_dir():
        sys.path.insert(0,str(src))
        break
from negscope import compare, __version__
from negscope.table import read_columns

def write(path,rows):
    with path.open('w',encoding='utf-8',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

def run(work,ap,out,ppi_only=False):
    assert __version__=='0.2.0'
    out.mkdir(exist_ok=True,parents=True)
    checked,metrics,scan,hits,inputs=[],[],[],[],{}
    def locate(f):
        inputs[f.name]=hashlib.sha256(f.read_bytes()).hexdigest()
        return str(f)
    def data(f,cols):
        return read_columns(locate(f),cols)[0]
    def refs(f):
        with open(locate(ap/f),encoding="utf8") as fh:
            return list(csv.DictReader(fh,delimiter='\t'))
    def save(r,g,case):
        p=g["point"]; dom=r['domain']
        C=dict(domain=dom,case=case)
        w=float(r[dict(PPI='W',PTM='W_R',VEP='W_S')[dom]])
        for name,actual,want in [('W',p['W'],w),*[(k,g["denominators"][k],float(r[k])) for k in ['n_pos','n_O','n_U']],
                              *[(k,p[k],float(r[k.replace('D_', 'dAUROC_')])) for k in
                                ['D_O','D_U','D_target','dAP_O','dAP_U','dAP_target']]]:
            assert abs(actual-want)<1e-10,(case,name,actual,want)
            checked.append(dict(**C,quantity=name,value=actual,archive=want))
        for name,z in g["score_bounds"].items():
            assert z["lower"]-1e-11<=z["D_target"]<=z["upper"]+1e-11
            if name=='pAUC@1.0':
                for key,k in [('lower','id_lo'),('upper','id_hi'),('D_target','D_target'),('D_O','D_O')]:
                    assert abs(z[key]-p[k])<1e-10,(case,name,z[key],p[k])
            if name=='AP':
                assert abs(z['D_target']-p['dAP_target'])<1e-11
            metrics.append(dict(**C,W=w,positive_share=r['share'],metric=name,eligible=z['D_O'],
                                lower=z['lower'],upper=z['upper'],target=z['D_target'],
                                excludes_zero=int(z['lower']>0 or z['upper']<0)))
        if dom!='PPI':
            return
        d=g['deletion']
        for v in d['curve']:
            row=dict(**C,k=v['k_O'],cap=v['cap_O'])
            for c in ['O','U','eligible_only','target','change']:
                row[c+'_min'],row[c+'_max']=v[c]
            scan.append(row)
        z=dict(**C,W=w,D_O=p['D_O'],D_U=p['D_U'],D_target=p['D_target'],change=p['regional_term'],
               loose=abs(p['regional_term'])/(4*w))
        for k in ['target','change']:
            val=d['first_loss'][k]
            z['k_'+k]=val['k_O']
            assert val['k_U']==val['k_O']
            z[k+'_min5'],z[k+'_max5']=d['curve'][500][k]
        z['projected_lower']=(1-w)*float(r['dAUROC_O_lo'])-w
        z['projected_upper']=(1-w)*float(r['dAUROC_O_hi'])+w
        hits.append(z)
    models={'TUnA-R':'tuna','D-SCRIPT':'dscript','Topsy-Turvy':'tt'}
    t=data(work/'ppi/ppi_input.tsv',['y','eligible',*models.values()])
    for r in refs('ap_ppi.tsv'):
        # The archived PPI table records the second model minus the first.
        g=compare(t,label='y',eligible='eligible',score_a=models[r['model_B']],score_b=models[r['model_A']],
                  target_counts=(2733253,31613886),ap_share=.5,max_fpr=[.01,.05,1],
                  trim=np.arange(10000)/10000).groups[0]
        save(r,g,r['comparison'])
    if ppi_only:
        assert (len(checked),len(metrics),len(scan),len(hits))==(30,12,30000,3)
        write(out/'metrics_ppi.tsv',metrics)
        write(out/'deletion.tsv',scan)
        write(out/'thresholds.tsv',hits)
        print('Reproduced the interaction analyses. Tables S19 and S20 and Figure 6 can be checked.')
        return
    models={'pg_BayesDel (addAF)':'bayesdel_addaf','pg_BayesDel (noAF)':'bayesdel_noaf',
            'am':'alphamissense','ESM1b_comb':'esm1b_combined','revel':'revel'}
    t=data(work/'vep/vep_input.tsv.gz',['y','eligible_R1','eligible_R2','eligible_R3',*models.values()])
    for r in refs('ap_vep.tsv'):
        a,b=models[r['model_A']],models[r['model_B']]
        g=compare(t,label='y',eligible='eligible_'+r['rule'],score_a=a,score_b=b,ap_share='rows',max_fpr=[.01,.05,1]).groups[0]
        save(r,g,a+' - '+b+' '+r['rule'])
    ref=refs('ap_ptm_splits.tsv')
    for task in sorted({r['task'] for r in ref}):
        t=data(work/('ptm/ptm_'+task+'.tsv.gz'),['split','y','base','aug','eligible'])
        for g in compare(t,label='y',eligible='eligible',score_a='aug',score_b='base',
                         ap_share='rows',max_fpr=[.01,.05,1],by='split').groups:
            r=next(r for r in ref if r['task']==task and r['split']==g['group'])
            save(r,g,task+' '+g['group'])
    assert (len(checked),len(metrics),len(scan),len(hits))==(360,144,30000,3)
    write(out/'metrics.tsv',metrics)
    write(out/'deletion.tsv',scan)
    write(out/'thresholds.tsv',hits)
    write(out/'archive_checks.tsv',checked)
    (out/'inputs.sha256').write_bytes(''.join(v+'  '+k+'\n' for k,v in sorted(inputs.items())).encode())
    print(len(checked),'values matched. Largest absolute difference:',max(abs(x["value"]-x["archive"]) for x in checked))
    for key in sorted({r['metric'] for r in metrics}):
        s=[r for r in metrics if r['metric']==key]
        print(key,len(s),'excludes zero',sum(r['excludes_zero'] for r in s))
    for h in hits:print(h['case'],h['k_target'],h['k_change'])
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ppi-only',action='store_true',help='run the interaction examples without other domains')
    for arg in ['work','ap','out']:parser.add_argument(arg,type=Path)
    run(**vars(parser.parse_args()))

