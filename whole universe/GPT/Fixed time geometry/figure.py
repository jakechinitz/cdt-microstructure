import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from statistics import median
rows=list(csv.DictReader(open('sections.csv')))
assert len(rows)==1440 and all(int(r['components'])==1 for r in rows)
names=['thin','warm','spread']
out=[]
for t,n in [(512,6000),(1024,4000),(2048,1200)]:
    for s in names:
        for c in ['time','alt']:
            u=[r for r in rows if r['stem']==f'u{t}_{s}_{n}_0_{n}' and r['clock']==c]
            assert len(u)==20
            out.append(dict(target=t,start=s,clock=c,**{k:median(float(r[k]) for r in u) for k in ('volume','mean_hops','peak','Kround','Kabs')},net_fraction=median(float(r['K'])/abs(float(r['K']))*abs(float(r['Kround']))/float(r['Kabs']) for r in u)))
with open('section_endpoints.csv','x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b4bfc7','text.color':'#172c42','axes.labelcolor':'#172c42','xtick.color':'#344a62','ytick.color':'#344a62'})
fig,(a,b)=plt.subplots(1,2,figsize=(11.8,4.9))
fig.subplots_adjust(left=.071,bottom=.23,right=.97,top=.76,wspace=.3)
fig.text(.025,.92,'Same time circumference, different geometries',fontsize=18,weight='bold')
fig.text(.025,.86,'Target of 2,048 four-dimensional pieces   /   10 edges around time   /   one chain per start',fontsize=11)
for ax in [a,b]:
    ax.grid(axis='y',color='#e3e9ee');ax.set_axisbelow(True)
a.axvspan(600,1200,color='#eef3f7')
for s,col in zip(names,['#067b83','#be511c','#6143a6']):
    z=np.genfromtxt(f'u2048_{s}_1200_0.csv',delimiter=',',names=True)
    a.plot(z['sweep'],z['distance'],lw=1.65,label=s.title(),color=col)
a.set(xlabel='Monte Carlo sweeps',ylabel='Mean distance in hops',xlim=(0,1200),xticks=np.arange(0,1201,200),ylim=(8,26))
a.set_title('Distance across the full web',loc='left',weight='bold')
a.legend(loc='upper left',ncol=3,frameon=False)
data=[r for r in out if r['target']==2048 and r['clock']=='time']
x=np.arange(3)
for j,(k,col,lab) in enumerate([('Kround','#1a4972','Signed bend'),('Kabs','#d19431','Absolute bend')]):
    bar=b.bar(x+(2*j-1)*.185,[r[k] for r in data],.35,label=lab,color=col)
    b.bar_label(bar,fmt='%.2f',padding=3)
b.set(ylabel='Ratio to a round sphere',xticks=x,xticklabels=[s.title() for s in names],ylim=(0,11.75),xlabel='Starting geometry')
b.axhline(1,ls='--',lw=1,color='#385260')
b.set_title('Spatial bend at the last snapshot',loc='left',weight='bold')
b.legend(loc='upper left',ncol=2,frameon=False)
fig.text(.025,.047,'Shading marks the comparison window. Bars show medians of 20 spatial cuts per web using the first clock. The dashed line is the round reference.',fontsize=9)
with open('geometry.png','xb') as f:fig.savefig(f,format='png',dpi=140)
