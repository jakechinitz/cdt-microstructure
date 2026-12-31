from pathlib import Path
import os,csv,psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
D=Path(__file__).resolve().parent
def get(file):
    with (D/file).open() as f:return list(csv.DictReader(f))
w=get('windows.csv')
a=[r for r in w if r['tag']=='block']
f=get('frames.csv')
for key in ('Parent1','Parent2'):
    q=[float(r['pct']) for r in f if r['path']==key and int(r['sweep'])<=180000]
    assert len(q)==400
    print(key,'selection mean',np.mean(q))
for excl in ('','LowB'):
    v=[r for r in a if r['path']!=excl]
    print('omit',excl,spearmanr(*[[float(r[k]) for r in v] for k in ('L','pct')]).statistic)
fig,(x,y)=plt.subplots(1,2,figsize=(11.1,5.0))
fig.subplots_adjust(left=.079,bottom=.22,top=.76,right=.97,wspace=.22)
ink='#142e44'
fig.text(.026,.912,'Stuttering and the CDT bifurcation statistic',size=17,weight='bold',color=ink)
fig.text(.026,.852,'Vertical scale in each panel shows the mean of 100 × OP₂ / N₄₁. Compare within each size.',size=10,color=ink)
for ax in (x,y):
    ax.grid(axis='y',color='#e2e9ed');ax.set_axisbelow(True)
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,pad=6,labelcolor=ink)
x.set_title('260k   |   Last common 200k sweeps',loc='left',size=12,color=ink)
y.set_title('32k   |   Forty 20k intervals',loc='left',size=12,color=ink)
for j,n in enumerate(('H1','H2','H3','H4')):
    r=next(r for r in w if r['path']==n)
    c=('#246684' if j<2 else '#b74a22')
    b=[float(r['batch'+str(t)]) for t in range(1,5)]
    x.plot(j+np.linspace(-.29,.29,4),b,'o-',ms=4,c=c,alpha=.63)
    x.hlines(float(r['pct']),j-.34,j+.34,color=c,lw=3)
    x.text(j,max(b)+.14,r['level']+' L',color=c,ha='center',fontsize=9)
x.set(xticks=range(4),xticklabels=['H1','H2','H3','H4'],ylim=(0,3.8))
x.set_xlabel('Dots show successive 50k batches. Bars show the mean.',size=9,color=ink,labelpad=10)
for key,color,sym in zip(('LowA','HighA','HighB','LowB'),('#246684','#369789','#755d9c','#b74a22'),('o','s','^','D')):
    z=[r for r in a if r['path']==key]
    y.scatter([float(r['L']) for r in z],[float(r['pct']) for r in z],marker=sym,c=color,s=36,label=key,edgecolors='white',lw=.6,zorder=2)
y.set(xlim=(-.045,.235),ylim=(0,5.15))
y.legend(loc='upper left',ncol=4,frameon=False,fontsize=8.5,handletextpad=.15,columnspacing=.7)
y.set_xlabel('Local stuttering score L',size=10,color=ink,labelpad=10)
fig.text(.026,.035,'Intervals share memory. All four high-L intervals came from Low B. Neither panel gives equilibrium odds.',size=9.6,color=ink)
with (D/'comparison.png').open('xb') as out:fig.savefig(out,format='png',dpi=155)
