from local import evolve
import csv,json
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def read(path):
    with open(path) as f:return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
def calc():
    data=read('cadence.csv')
    local=read('local.csv')
    assert len(data)==44 and len(local)==4
    fig,axes=plt.subplots(1,2,figsize=(9.5,4.6),sharey=True)
    info=[]
    for ax,r,col in zip(axes,[.99,.85],['#116a78','#92402d']):
        y=[a for a in data if a['r']==r]
        b,c=[sorted([a for a in y if a['N']==N],key=lambda a:a['m']) for N in (66,88)]
        H,C,n,d,u=next(evolve(88,r,8,times=(0.,),states=True))
        p=abs(u[0])**2
        A2=C.multiply(C)
        coeff=p@np.asarray(A2.sum(0).A1-A2.sum(1).A1)/(p@(n+2))
        z=c[-1]['m']*(c[-1]['ratio']-1)
        caps=max(abs(i['ratio']-j['ratio']) for i,j in zip(b,c))
        l,s=[a for a in local if a['r']==r]
        assert abs(l['TV']-s['TV'])<1e-6
        assert abs(coeff-z)<.01
        assert abs(c[0]['TV'])<1e-9
        assert max(a['normerr'] for a in y)<1e-8
        info.append(dict(r=r,coeff=coeff,observed=z,ratio_cutoff_gap=caps,max_edge88=max(i['edge'] for i in c),
            TV_gap=abs(l['TV']-s['TV']),h14_change=s['all_dE_per_V']*(1-json.loads(Path('vertex.json').read_text())['gamma_one'])))
        ax.axhline(1,color='#586467',ls='--',lw=1)
        x=[i['m'] for i in c]
        ax.plot(x,[i['ratio'] for i in c],marker='o',ms=4.6,lw=2.3,color=col)
        ax.set_xscale('log',base=2)
        ax.set_xticks([1,2,4,8,32,128,512,1024],['1','2','4','8','32','128','512','1024'])
        ax.spines[:].set_visible(False)
        ax.grid(axis='y',alpha=.16)
        ax.tick_params(length=0,pad=5,labelsize=9)
        ax.set_title(('Original' if r==.99 else 'Comparison')+'   r = '+str(r),color=col,fontsize=12)
        ax.set_ylim(.95,1.48)
        ax.annotate(f"{c[1]['ratio']:.3f}×",(2,c[1]['ratio']),xytext=(12,5),textcoords='offset points',color=col)
    axes[0].set_ylabel('Final mean volume / initial mean volume')
    fig.suptitle('Recording every occupied slot changes the apparent growth',fontsize=14)
    fig.text(.53,.103,'Equal intervals per model time unit, with a full record at each end',ha='center',fontsize=10)
    fig.text(.53,.04,'One interval leaves the volume probabilities untouched. Both starts have 8 extras before filtering.',ha='center',fontsize=9,color='#50585a')
    fig.subplots_adjust(left=.09,right=.97,top=.81,bottom=.222,wspace=.11)
    print(info)
    with open('audit.json','x') as f:json.dump(info,f,indent=2)
    with open('cadence.png','xb') as f:fig.savefig(f,dpi=136)
if __name__=='__main__':calc()
