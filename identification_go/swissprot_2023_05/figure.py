"""Author-facing study figure with numerical labels drawn only from locked results."""
from seq import O,pd,np,seqs
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'axes.unicode_minus':True,'font.size':9})
def num(x):return ('%+.4f'%x).replace('-','−')
def main():
    all_=pd.read_table(O/'pooled.tsv').query("subset=='all'")
    p=pd.read_table(O/'posthoc_protein.tsv').query("contrast=='History-ESM2'")
    t=pd.read_table(O/'term_support.tsv')
    c=t.loc[t.common]
    A=[];B=[]
    for contrast in ['ESM2-DIAMOND','History-ESM2']:
        for rule in ['SB','SIB']:
            line=all_.loc[(all_.contrast==contrast)&(all_.rule==rule)].iloc[0]
            A.append([tuple(line['D_'+metric+s] for s in ['','_lo','_hi']) for metric in ['O','target']])
    for method in ['pooled','macro']:
        for rule in ['SB','SIB']:
            B.append([p.loc[(p.method==method)&(p.rule==rule)&(p.metric==metric),['value','lo','hi']].iloc[0].values for metric in ['O','target']])
    fig=plt.figure(figsize=(7.5,6.95),facecolor='white')
    navy='#152A3B';grey='#42586A';col=['#B54C10','#116785']
    fig.text(.034,.961,'Predicting later experimental GO annotations',fontsize=14,fontweight='bold',color=navy)
    fig.text(.034,.926,'Change in AUROC between models, with fixed cases and two choices of controls',fontsize=9.7,color=grey)
    fig.legend(handles=[Line2D([0],[0],marker=mk,color=c,ms=5,lw=1.4,label=label) for c,mk,label in zip(col,['o','D'],['Eligible controls only','All target controls'])],bbox_to_anchor=(.026,.902),loc='center left',frameon=False,ncol=2,fontsize=9)
    for k,(data,head,sub,groups) in enumerate([
       (A,'a    Pooled comparisons across all 14,233 terms',f'{t.cases.sum():,} cases and {t.controls.sum():,} controls on {len(seqs()[0]):,} proteins',['ESM2 − DIAMOND','Adding history to ESM2']),
       (B,f'b    Same {len(c)} terms, same scores, different comparison units',f'Adding history to ESM2 on {c.cases.sum():,} cases and {c.controls.sum():,} controls',['Pooled across terms','Equal mean within terms'])]):
        top=.845-.389*k
        fig.text(.034,top,head,color=navy,weight='bold',fontsize=10.7)
        fig.text(.034,top-.028,sub,color=grey,fontsize=8.5)
        ax=fig.add_axes([.33,top-.300,.425,.235])
        ax.set_xlim(-.045,.15);ax.set_ylim(-.53,3.53)
        ax.set_xticks([-.04,0,.04,.08,.12])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: '0' if not v else f'{v:.2f}'.replace('-','−')))
        ax.set_yticks([]);ax.spines[:].set_visible(False)
        ax.grid(axis='x',color='#DFE6EA',lw=.6)
        ax.tick_params(length=0,colors=grey,pad=3,labelsize=8)
        ax.axvline(0,color='#253B4A',lw=.85,ls='--')
        for x,t in [(1.12,'Eligible'),(1.38,'Target')]:ax.text(x,1.03,t,color=grey,ha='center',fontsize=8.4,transform=ax.transAxes,weight='bold')
        for i,row in enumerate(data):
            y=3-i
            if i%2==0:
                ax.text(-.694,y+.235,groups[i//2],transform=ax.get_yaxis_transform(),color=navy,weight='bold',va='center',fontsize=8.6)
            ax.text(-.64,y-.14,('Same branch' if i%2==0 else 'Sibling'),transform=ax.get_yaxis_transform(),color=grey,va='center',fontsize=8.6)
            for j,(point,l,h) in enumerate(row):
                yy=y+(.09 if j==0 else -.23)
                ax.plot([l,h],[yy,yy],lw=1.45,color=col[j],solid_capstyle='round')
                ax.plot(point,yy,'o' if j==0 else 'D',color=col[j],ms=4.8,mec='white',mew=.45)
                ax.text(1.12+.26*j,y-.07,num(point),color=col[j],ha='center',va='center',transform=ax.get_yaxis_transform(),fontsize=8.9,weight='bold')
        ax.axhline(1.54,color='#BEC9CF',lw=.6,xmin=-.69,xmax=1.48,clip_on=False)
        ax.set_xlabel('AUROC difference',fontsize=8.4,color=grey,labelpad=3)
    fig.text(.034,.042,'Intervals use 1,000 paired protein bootstraps. Panel b intervals are post hoc. Positive values favour ESM2 in the',fontsize=8,color=grey)
    fig.text(.034,.022,'first comparison and ESM2 with annotation history in the others. Controls lack a recorded gain at follow-up.',fontsize=8,color=grey)
    fig.savefig(O/'go_model_comparison.pdf')
    fig.savefig(O/'go_model_comparison.png',dpi=240)
    fig.savefig(O.parent/'work'/'preview.png',dpi=132)
if __name__=='__main__':main()
