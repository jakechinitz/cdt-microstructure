"""Render the control and endpoint checks from saved output only."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,json
from pathlib import Path
D=Path(__file__).resolve().parent
C=D/'control_20261225_220501_886297'
def read(p):return json.loads(p.read_text())
fig,(a,b)=plt.subplots(1,2,figsize=(12.2,5.4),gridspec_kw={'width_ratios':[1.2,1]})
fig.subplots_adjust(left=.08,right=.975,top=.73,bottom=.22,wspace=.29)
dark='#172C40';blue='#1767AE';teal='#04786B';rust='#AC4528'
fig.text(.032,.91,'Does the geometry settle, and can connections change?',color=dark,size=18,weight='bold')
fig.text(.033,.84,'Classical 3D control   /   Positive vacuum and an expanding start supplied   /   Separate probes of the final states',size=10,color='#43576D')
for ax in (a,b):
    ax.spines[['left','right','top']].set_visible(False)
    ax.spines['bottom'].set_color('#BDD1DE')
    ax.tick_params(length=0,pad=7,colors=dark,labelsize=9)
    ax.grid(axis='y',color='#DCE5EB',lw=.8)
    ax.set_axisbelow(True)
a.set_title('Largest local curvature error',loc='left',size=12,color=dark,weight='bold',pad=10)
for j,color,label in [(1,teal,'Oblique waves'),(0,blue,'Axial waves')]:
    rows=read(C/f'n21_p{j}_s1_L3.json')['rows']
    y=[100*r['curvature_peak'] for r in rows]
    x=[r['t'] for r in rows]
    a.plot(x,y,lw=2.4,color=color,label=label)
    a.scatter([x[-1]],[y[-1]],s=20,color=color)
    a.text(1.074,y[-1],f'{y[-1]:.2f}%',color=color,size=9,va='center',weight='bold')
a.set_yscale('log');a.set_ylim(1.8,120);a.set_xlim(0,1.23)
a.set_yticks([2,5,10,20,50,100],labels=['2%','5%','10%','20%','50%','100%'])
a.minorticks_off();a.set_xticks([0,.25,.5,.75,1.05]);a.set_xlabel('Coordinate time in reference expansion units',labelpad=9,color=dark,size=9)
a.axhline(10,ls='--',color=rust,lw=1)
a.text(.02,11.5,'10% limit',size=8,color=rust)
a.legend(loc='upper right',frameon=False,fontsize=9)
b.set_title('Change in balance at 16 proposed moves',loc='left',size=12,color=dark,weight='bold',pad=10)
for p,color in [(0,blue),(1,teal)]:
    rows=read(D/'net_20261225_220905_113430'/f'p{p}.json')
    for j,row in enumerate(rows):
        x=p*8+j
        top=max(row['steps'][0].values())/.001
        low=row['worst']/.001
        b.plot([x,x],[low,top],lw=1,color='#9FB8C5')
        b.scatter([x],[top],marker='x',s=25,color=rust)
        b.scatter([x],[low],s=25,color=color)
b.set_yscale('log');b.set_ylim(.008,100);b.axhline(1,ls='--',color=rust,lw=1)
b.set_yticks([.01,.1,1,10,100],labels=['0.01×','0.1×','Limit','10×','100×'])
b.set_xticks([3.5,11.5],labels=['Axial','Oblique']);b.minorticks_off()
b.set_xlabel('×  Before adjustment       ●  After adjustment',size=9,color=dark,labelpad=9)
fig.text(.033,.04,'The curves use fixed connectivity. The proposed moves were checked separately, without evolving the changed web.',color=dark,size=10)
fig.savefig(D/'comparison.png',dpi=145,facecolor='white')
