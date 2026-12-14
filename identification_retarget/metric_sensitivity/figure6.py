"""Draw Figure 6 from aggregate sensitivity tables. python figure6.py RESULTS OUTPUT.pdf"""
import sys, csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
r=Path(sys.argv[1])
def read(name):
    with (r/name).open(encoding='utf8') as f:return list(csv.DictReader(f,delimiter='\t'))
summary=read('thresholds.tsv')
rows=[x for x in read('deletion.tsv') if x['case']==summary[0]['case'] and int(x['k'])<=1000]
def col(key):return np.array([float(x[key]) for x in rows])
x=col('k')/100
assert len(x)==1001 and x[-1]==10
ink='#192D3D'; muted='#465667'; grid='#DCE3E7'; colours=['#006B78','#A64112']
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':8.4,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
    'axes.edgecolor':muted,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(170/25.4,121/25.4))
def pc(v):return f'{v:.2f}%'
def signed(v,_):
    return '0' if abs(v)<1e-9 else f'{v:+.2f}'.replace('-','−')
for i,(key,title,ylim,ys) in enumerate([('target','Target AUROC difference',(-.065,.085),[-.06,-.03,0,.03,.06]),
        ('change','Change from eligible controls',(-.201,.046),[-.18,-.12,-.06,0])]):
    c=colours[i];left=[.103,.606][i]
    ax=fig.add_axes([left,.59,.36,.30])
    fig.text(left-.084,.938,'ab'[i],fontsize=12,weight='bold',va='center')
    fig.text(left-.005,.938,title,fontsize=9,weight='bold',va='center')
    lo,hi=col(key+'_min'),col(key+'_max')
    ax.fill_between(x,lo,hi,color=c,alpha=.15,lw=0)
    ax.plot(x,hi,color=c,lw=1.15)
    ax.plot(x,lo,color=c,lw=1.15)
    ax.set(ylim=ylim,xlim=(0,10),xticks=[0,2,4,6,8,10],yticks=ys)
    ax.spines['left'].set_visible(False)
    ax.tick_params(length=0,pad=4,labelsize=7.8)
    ax.set_axisbelow(True);ax.grid(axis='y',color=grid,lw=.52)
    ax.axhline(0,color=ink,lw=.72)
    ax.axvline(5,color=muted,lw=.74,ls=(0,(2,2)))
    v=int(summary[0]['k_'+key])/100
    ax.scatter([v],[0],color=c,edgecolor='white',linewidth=.8,s=32,zorder=6,marker=['o','D'][i])
    ax.annotate(pc(v),(v,0),xytext=(v+(.12 if not i else -.42),(.062 if not i else -.075)),
                fontsize=8.6,fontweight='bold',color=c,ha='center',va='center',
                arrowprops=dict(arrowstyle='-',lw=.75,color=c,shrinkA=2,shrinkB=5),
                bbox=dict(facecolor='white',edgecolor='none',pad=1.4))
    ax.set_xlabel('Deletion cap per region (%)',labelpad=4,fontsize=8.2)
fig.text(.019,.421,'c',fontsize=12,weight='bold',va='center')
fig.text(.098,.421,'Smallest cap allowing a tie or opposite sign',fontsize=9.3,weight='bold',va='center')
ax=fig.add_axes([.396,.084,.561,.255])
ax.set_axisbelow(True);ax.grid(axis='x',color=grid,lw=.52)
ax.spines['left'].set_visible(False)
ax.set(xlim=(0,14),ylim=(-.42,2.42),xticks=np.arange(0,15,2),yticks=[])
ax.tick_params(length=0,pad=4,labelsize=7.8)
for i,row in enumerate(summary):
    y=2-i
    a,b=[int(row['k_'+k])/100 for k in ['target','change']]
    ax.plot([a,b],[y,y],lw=1,color='#90A0A9')
    ax.text(-.055,y,row['case'].replace(' - ',' − '),transform=ax.get_yaxis_transform(),fontsize=8.2,ha='right',va='center')
    for j,v in enumerate([a,b]):
        ax.scatter([v],[y],color=colours[j],s=24,marker=['o','D'][j],zorder=4)
        ax.text(v+.38,y+.12,pc(v),color=colours[j],va='center',ha='left',fontsize=7.6,
                bbox=dict(facecolor='white',edgecolor='none',pad=.6))
ax.set_xlabel('Deletion cap per region (%)',labelpad=4,fontsize=8.2)
fig.legend([Line2D([],[],ls='',marker=m,color=c,ms=5) for c,m in zip(colours,['o','D'])],
           ['Target difference','Change from eligible controls'],loc='center left',
           bbox_to_anchor=(.084,.368),ncol=2,frameon=False,fontsize=8,handletextpad=.12,columnspacing=1.5)
fig.savefig(sys.argv[2],metadata={'Author':'Justin Li','Title':'Sensitivity of paired AUROC differences to negative deletions','CreationDate':None})

