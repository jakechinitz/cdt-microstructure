from pathlib import Path
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
folder=Path(__file__).resolve().parent
src=sorted(folder.glob('six*.csv'))[-1]
w=np.genfromtxt(src,delimiter=',',names=True)
fig,ax=plt.subplots(figsize=(10,5.3))
fig.subplots_adjust(left=.11,right=.96,bottom=.24,top=.77)
ink='#1c3247';red='#b84a24';green='#00766b'
fig.text(.11,.92,'How much one distance changes the result',weight='bold',size=17,color=ink)
fig.text(.11,.853,'Birth and return on a 64-event web, relative to staying flat. All other edge lengths held fixed.',size=11,color=ink)
ax.axhline(0,color=ink,lw=1)
ax.grid(axis='y',color='#dde6eb',linewidth=.8)
for y,c,l in [('double_logratio',red,'Two births at one site'),('single_logratio',green,'One birth')]:
    ax.plot(w['q6'],w[y]/np.log(10),lw=2.6,color=c,label=l)
for xx,label in [(3/4,'Test'),(4/3,'Default')]:
    ax.axvline(xx,color='#7b868f',ls='--',lw=.9)
    yy=np.interp(xx,w['q6'],w['double_logratio'])/np.log(10)
    ax.scatter(xx,yy,s=42,c=red,zorder=4)
    ax.annotate(label,(xx,yy),xytext=(9,9) if label=='Default' else (9,-12),textcoords='offset points',color=ink,weight='bold')
ax.set(xlim=(.375,2.26),ylim=(-29,13),xlabel='Squared length for six ticks, in link units squared')
ax.set_yticks([-24,-18,-12,-6,0,6,12],['$10^{-24}$','$10^{-18}$','$10^{-12}$','$10^{-6}$','1','$10^6$','$10^{12}$'])
ax.tick_params(length=0,pad=6,labelcolor=ink)
for sp in ax.spines.values():sp.set_visible(False)
ax.legend(loc='lower center',frameon=False,ncol=2)
fig.text(.11,.05,'Angular weights and symmetry factors only. Four-volumes differ. These ratios are not growth probabilities.',color=ink,size=10)
from datetime import datetime
dest=folder/datetime.now().strftime('sensitivity_%Y%m%d_%H%M%S.png')
with dest.open('xb') as f:fig.savefig(f,format='png',dpi=128)
print(dest.name)
