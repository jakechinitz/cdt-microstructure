from scores import *
from datetime import datetime
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(11.9,8),layout='constrained')
teal='#097e77';navy='#264c89';brown='#b04b26';gray='#647286';ink='#183949'
fig.suptitle('Equal-volume cells on a changing four-link web',color=ink,fontweight='bold',fontsize=17)
for name,label,color in [('k32','Λ = 3',teal),('low','Λ = 0.75',navy),('zero','Λ = 0',brown)]:
    v=hist(name)[1:]
    a.plot([t['time'] for t in v],[t['measured'] for t in v],'-o',color=color,ms=3,label=label)
a.legend(frameon=False,ncols=3,loc='lower right',fontsize=9)
a.set_title('Regional expansion measured from integer counts')
a.set_ylabel('Rate over previous quarter');a.set_xlabel('Time');a.set_ylim(0,1.12)
v=hist('long')
b.semilogy([t['time'] for t in v],[t['L'] for t in v],color=navy,lw=2)
b.axhline(9,color=gray,ls='--');b.text(.2,11,'Prior two-level ceiling',color=gray)
b.set_title('Long run with implicit cell counts');b.set_xlabel('Time');b.set_ylabel('Length relative to start')
for n,mark in [('b1','o'),('b2','s')]:
    v=sorted([(row['scale'],ratio,row['distance_scale']/row['scale']) for f,row,ratio in probes() if f.startswith(n)])
    x,u,h=np.array(v).T
    c.plot(x,100*(u-1),mark+'-',color=teal,label='Long-wave response' if n=='b1' else None)
    c.plot(x,100*(h-1),mark+'-',color=brown,label='Mean hops' if n=='b1' else None)
c.axhline(0,color=gray,ls=':',lw=1)
c.legend(frameon=False,loc='lower left',fontsize=9);c.set_title('Distances on explicitly built graphs')
c.set_xlabel('Cube root of site-count ratio');c.set_ylabel('Difference from count length (%)')
for (n,v),color in zip(waves(),[brown,gray,navy,teal]):
    d.plot([t['t'] for t in v],[t['error']*100 for t in v],'.-',label=str(n)+' tiles',color=color,lw=2,ms=8)
d.axhline(5,color=gray,ls='--');d.text(.78,5.8,'5% goal',color=gray)
d.legend(frameon=False,ncols=2,fontsize=9)
d.set_title('A wave while the links change');d.set_xlabel('Time');d.set_ylabel('Field error vs continuous solution (%)')
for ax in (a,b,c,d):
    ax.set_axisbelow(True);ax.grid(axis='y',color='#e1e7eb');ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(colors=ink);ax.title.set_color(ink)
p=base/'count_test.png'
if p.exists():p=base/datetime.now().strftime('count_test_%Y%m%d_%H%M%S.png')
fig.savefig(p,dpi=118)
