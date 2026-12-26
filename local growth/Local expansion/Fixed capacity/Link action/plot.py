from results import *
from datetime import datetime
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,(a,b)=plt.subplots(1,2,figsize=(12.6,4.9),layout='constrained')
teal='#047765';blue='#2c5d96';red='#b14526';gray='#687282';ink='#183949'
for r,label,color in zip(wave_runs,['4 × 7, earlier','4 × 7, centered','5 × 6, centered','6 × 6, centered'],[gray,red,blue,teal]):
    a.plot([v['t'] for v in r],[100*v['error'] for v in r],'.-',color=color,lw=2,ms=7,label=label)
a.axhline(5,color=gray,ls='--',lw=1.3)
a.set(ylabel='Relative field error (%)',xlabel='Time',ylim=(-.15,6.8),xticks=[0,.125,.25,.375,.5])
a.legend(frameon=False,ncols=2,fontsize=9,loc='lower right')
a.set_title('Wave on the moving web',fontweight='bold')
w=widths[-1];t=w['t']
b.plot(t,w['smooth'],color=ink,lw=2.2,label='Classical trajectory')
b.plot(t,w['bound'],color=red,ls='--',label='Upper bound, 64')
for w,col in zip(widths,[gray,blue,teal]):
    b.plot(t,w['ratio'],'.-',color=col,label=str(w['k0'])+' tiles initially',lw=2)
b.set(yscale='log',xlabel='Time',ylabel='Length relative to start',ylim=(.5,24))
b.set_yticks([.5,1,2,5,10,20],['0.5','1','2','5','10','20'])
b.legend(frameon=False,loc='upper left',fontsize=9)
b.set_title('Quantum jumps of a whole layer',fontweight='bold')
for ax in a,b:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#dbe6e9');ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(colors=ink);ax.title.set_color(ink)
p=base/'comparison.png'
if p.exists():p=base/datetime.now().strftime('comparison_%Y%m%d_%H%M%S.png')
fig.savefig(p,dpi=125)
