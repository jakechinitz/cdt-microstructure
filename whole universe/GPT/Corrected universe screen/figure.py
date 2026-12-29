import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as t
import numpy as np,csv
from stats import ts,starts,data
from pathlib import Path
rows=list(csv.DictReader(open("summary_b0.csv")))
pal=['#037770','#B84628','#534EA0']
lab=['Spread start','Small start · 3 ticks','Small start · 6 ticks']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'text.color':'#192D3D','axes.labelcolor':'#192D3D','xtick.color':'#324657','ytick.color':'#324657'})
fig,axes=plt.subplots(2,2,figsize=(12.8,8.25))
fig.subplots_adjust(left=.075,right=.975,bottom=.135,top=.815,wspace=.22,hspace=.48)
fig.text(.06,.948,'The starting web is still visible after 14,000 sweeps',fontsize=20,weight='bold')
fig.text(.06,.908,'Corrected causal sampler   /   3 starting geometries   /   5 target volumes   /   No imposed time slices during sampling',fontsize=11,color='#526676')
for ax in axes.flat:
    ax.grid(axis='y',color='#E1E8EE');ax.tick_params(length=0,pad=6)
a,b,c,d=axes.flat
for s,color,label in zip(starts,pal,lab):
    v=[r for r in rows if int(r['start'])==s]
    x=np.array([float(r['N4']) for r in v])
    for ax,key,f in ((a,'share',100),(b,'distance',1)):
        y=[float(r[key])*f for r in v]
        ax.plot(x,y,'o-',lw=2,ms=5,color=color,label=label)
        ax.set_xscale('log',base=2);ax.set_xticks(ts,[f'{i:,}' for i in ts]);ax.set_xlabel('Mean number of pieces',labelpad=7)
    for ax,key,f in ((c,'share',100),(d,'distance',1)):
        z=np.concatenate([data(2048,s,j)[key][1:] for j in (0,1)])*f
        ax.plot(np.arange(100,14000,200),z.reshape(-1,10).mean(1),color=color,lw=1.65)
        ax.set_xlim(0,14000);ax.set_xticks(np.arange(0,14001,3500),['0','3,500','7,000','10,500','14,000'])
        ax.set_xlabel('Sampler sweeps at target 2,048',labelpad=7)
a.set_title('Busiest point falls with size',loc='left',weight='bold',pad=10)
a.axhline(5,color='#617888',ls='--',lw=1.2);a.set_ylim(0,28);a.text(560,3,'5% threshold',color='#617888',fontsize=9)
b.set_title('Distance grows at different rates',loc='left',weight='bold',pad=10)
c.set_title('The gap persists in longer runs',loc='left',weight='bold',pad=10)
d.set_title('Distances remain separated too',loc='left',weight='bold',pad=10)
for ax in [a,c]:ax.yaxis.set_major_formatter(t.PercentFormatter(100,decimals=0));ax.set_ylabel('Share at busiest point')
for ax in [b,d]:ax.set_ylabel('Mean dual distance')
fig.legend(*a.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.052,.897),ncol=3,frameon=False)
fig.text(.06,.045,'Top row uses the last half of 2,000 sweeps. Bottom row shows 200-sweep means. Sweeps measure sampling effort, not cosmic time.',fontsize=10,color='#526676')
with open("fresh_screen.png","xb") as f:fig.savefig(f,dpi=155,format='png')
