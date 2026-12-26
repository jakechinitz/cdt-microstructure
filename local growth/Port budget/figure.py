from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime
root=Path(__file__).resolve().parent
def read(pattern):
    return json.loads(next(root.glob(pattern)).read_text())
w=[45,60,90,135,180]
r=[read('check_20261226_115414_476086/True_0.025_16.json')]+[read('resolve_*/n%d_0.025.json'%x) for x in w[1:]]
blue='#132e47';teal='#00756e';orange='#b44716'
plt.rcParams.update({'font.size':10,'text.color':blue,'axes.labelcolor':blue,'xtick.color':blue,'ytick.color':blue})
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.6))
fig.subplots_adjust(left=.075,right=.97,bottom=.23,top=.71,wspace=.28)
fig.text(.04,.9,'Four ports can carry a well-resolved wave',weight='bold',fontsize=19)
fig.text(.04,.815,'Periodic growth schedule   /   16-bit messages for the pulse   /   extra communication at four splits',fontsize=11)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=5)
    ax.grid(axis='y',color='#d7e4e7')
a.set_title('Narrow pulse error  (%)',weight='bold',loc='left',pad=12)
a.plot(w,[100*x['peak'] for x in r],color=orange,marker='o',lw=2,label='Peak sampled')
a.plot(w,[100*x['end'] for x in r],color=teal,marker='o',lw=2,label='Final')
a.axhline(5,color=blue,ls=':',lw=1)
a.text(76,5.8,'5% reference',fontsize=9)
a.set_xticks(w);a.set_ylim(0,30);a.legend(frameon=False)
a.set_xlabel('Starting width in parent pairs',labelpad=8)
b.set_title('Where the 1,050 exchanges go  /  width 45',weight='bold',loc='left',pad=12)
d=r[0]['stages']
v=[x['steps']+1 for x in d];s=[x['split_cost'] for x in d]
y=list(range(5));b.grid(False);b.set_yticks(y,['Start','Front 1','Front 2','Front 3','Finish'])
b.barh(y,v,height=.52,color=teal,label='Propagation')
b.barh(y,s,left=v,height=.52,color=orange,label='Split')
for i,(p,q) in enumerate(zip(v,s)):
    b.text(p/2 if p>40 else 26,i,str(p),color='white' if p>40 else blue,ha='center' if p>40 else 'left',va='center',fontsize=9)
    if q:b.text(p+q/2,i,str(q),ha='center',va='center',color='white',fontsize=9)
b.set_ylim(5.3,-.5);b.set_xticks([]);b.legend(frameon=False,loc='lower center',ncol=2)
fig.text(.04,.042,'The pulse varies along one axis. Finer tests resolve the same signal with more sites and more exchanges.',color=blue,fontsize=10)
path=root/datetime.now().strftime('ports_%Y%m%d_%H%M%S.png')
fig.savefig(path,dpi=130);print(path.name)
