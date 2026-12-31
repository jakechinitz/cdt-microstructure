import csv,numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
def rows(s):
    with open(s+'.csv',newline='') as f:return list(csv.DictReader(f))
data=[v for v in rows('obs_groups') if v['samples']=='384']
steps=rows('obs_steps')
webs=['H1','H2','H3','H4'];colors=['#56738a','#20405e','#078379','#b14b22']
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.7))
fig.subplots_adjust(left=.079,right=.97,bottom=.25,top=.745,wspace=.29)
fig.text(.052,.91,'Does stuttering change how much is within reach?',size=18,color='#173349',weight='bold')
fig.text(.052,.847,'Archived 260k geometries    /    H1 and H2 are calm. H3 and H4 stutter. Each web contributes eight snapshots.',size=10.7,color='#30485e')
for ax in a,b:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7,colors='#405468')
    ax.grid(axis='y',color='#dae4e9',lw=.8)
    ax.set_axisbelow(True)
a.set_title('Variation relative to the calm mean',loc='left',weight='bold',color='#16364c',pad=12)
a.set_ylim(.72,1.345);a.set_yticks([.75,.875,1.,1.125,1.25],['0.75×','0.875×','1×','1.125×','1.25×'])
a.axhline(1.25,lw=1.3,color='#9e4a27',ls='--')
a.axhline(1,lw=1.3,color='#597482')
a.text(-.43,1.27,'Excess threshold',color='#9e4a27',fontsize=10)
a.set_xlim(-.48,3.48)
a.set_xticks(range(4),['1%','10%','1%','10%'])
a.axvline(1.5,color='#dce2eb',lw=1)
for j,label in enumerate(['Either direction','Forward time links']):
    a.text(.25+j*.5,-.195,label,ha='center',color='#28445c',transform=a.transAxes,size=10.3)
for j,(m,s) in enumerate([('dual','1%'),('dual','10%'),('arrows','1%'),('arrows','10%')]):
    for i in (2,3):
        vals=[float(z['spread_vs_calm']) for z in data if z['mode']==m and z['scale']==s and z['web']==webs[i]]
        for k,y in enumerate(vals):
            a.scatter(j+(i-2.5)*.30+(k-.5)*.11,y,edgecolor=colors[i],facecolor='white' if k else colors[i],lw=1.8,s=46,zorder=3)
b.set_title('Reach near a busy vertex ÷ reach far away',loc='left',weight='bold',color='#16364c',pad=12)
b.set_xticks(range(1,9));b.set_xlim(.85,8.15)
b.set_xlabel('Forward time steps',labelpad=11,color='#28445c')
b.axhline(1,color='#597482',lw=1.3)
for w,col in zip(webs,colors):
    y=[np.exp(np.mean([float(z['near']) for z in steps if z['web']==w and z['mode']=='arrows' and int(z['step'])==s])) for s in range(1,9)]
    b.plot(range(1,9),y,'o-',color=col,lw=2,ms=4.5)
b.set_ylim(.91,2.08)
b.set_yticks(np.linspace(1,2,6),['1×','1.2×','1.4×','1.6×','1.8×','2×'])
fig.legend([Line2D([],[],marker='o',lw=0,color=c) for c in colors],webs,ncol=4,loc='lower center',bbox_to_anchor=(.53,.038),frameon=False)
fig.text(.055,.026,'On the left, filled dots show the first set, open dots the repeat. On the right, each line averages both sets on a log scale.',color='#405468',size=9.5)
fig.savefig('observer_comparison.png',dpi=125)
