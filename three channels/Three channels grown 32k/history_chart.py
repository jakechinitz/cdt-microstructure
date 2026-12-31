"""Show fixed 20k readings, separately from the actual 100k decision."""
from pathlib import Path
import csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def draw(prefix):
    rows=list(csv.DictReader(open(prefix+'.csv')))
    final=prefix.endswith('FINAL')
    last=500 if final else 240
    fig,ax=plt.subplots(figsize=(10,4.55),dpi=160)
    fig.subplots_adjust(left=.08,right=.96,bottom=.22,top=.76)
    navy='#163047'
    fig.text(.08,.90,'32k   |   How local alternation changed',fontsize=17,color=navy,weight='bold')
    fig.text(.08,.825,'Each point covers 20,000 sweeps. The locked score uses the final 100,000 measurement sweeps.',fontsize=10,color='#465c70')
    ax.axhline(.135,ls='--',lw=1.3,color='#975032')
    ax.text(2,.142,'0.135 reference',color='#975032',fontsize=9)
    ax.axhline(0,color='#aec1ce',lw=1)
    ax.axvspan(0,60,color='#edf2f6',zorder=-4)
    if final:
        ax.axvspan(400,500,color='#e7f3eb',zorder=-4)
        ax.axvline(300,color='#a6b6c5',lw=1)
    for j,c in [('1','#0b7978'),('2','#a94174')]:
        r=[q for q in rows if q['kind']=='20k' and q['web']==j]
        v=[float(q['L']) if q['L'] else np.nan for q in r]
        ax.plot(np.arange(10,last,20),v,'o-',ms=5,lw=2.1,c=c,label='Web '+j)
    ax.set_xticks(np.arange(0,last+1,50 if final else 20))
    ax.set_xlim(0,last);ax.set_ylim(*[min(-.05,ax.get_ylim()[0]),max(.18,ax.get_ylim()[1])])
    ax.grid(axis='y',alpha=.3);ax.set_axisbelow(True)
    ax.set_ylabel('Local L',color=navy)
    ax.set_xlabel(('Sweeps in thousands from start of settling' if final else 'Settling sweeps in thousands'),color=navy,labelpad=7)
    ax.tick_params(labelsize=9,colors=navy,length=0,pad=6)
    for sp in ax.spines.values():sp.set_visible(False)
    ax.legend(loc='upper right',frameon=False,ncol=2,fontsize=9)
    fig.text(.08,.036,'Gray shows volume calibration.'+(' Measurement starts at 300k. Green marks the scored window.' if final else ' Both webs are still settling.')+' Negative L means weak agreement between halves.',color='#465c70',fontsize=9)
    with open(prefix+'.png','xb') as f:fig.savefig(f,format='png')
    plt.close(fig)
if __name__=='__main__':draw('LOCAL_HISTORY_240K')
