import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import csv,numpy as np
from pathlib import Path
navy='#1a3148';teal='#007c73'; rust='#b75a2c';grey='#637589'
fig,(a,b)=plt.subplots(1,2,figsize=(10.8,4.3),gridspec_kw={'width_ratios':[1.08,1]})
fig.subplots_adjust(bottom=.19,top=.77,left=.026,right=.965,wspace=.24)
fig.text(.5,.93,'One budget for each port, even where growth is blocked',color=navy,weight='bold',ha='center',fontsize=15)
for ax in [a,b]:
    ax.tick_params(length=0,pad=5,colors=navy)
    ax.spines[:].set_visible(False)
a.set_title('Earlier rule  /  lateral ports only',color=navy,weight='bold',fontsize=12)
a.set(xlim=(-.8,7.4),ylim=(-.8,5.6),xticks=[],yticks=[])
for x,y,title in [(0,1.2,'Level'),(3,4.2,'One step'),(6,7.2,'Three steps')]:
    x-=.38; y-=.38
    l=2 if x<1 else (3 if x<4 else 5)
    for start,n in [(x,2),(y,l)]:
        a.plot([start,start],[.6,n],lw=2.8,c='#d6dfe6')
        for i in range(1,n+1):
            a.scatter(start,i,s=105,c=teal if i<=3 else rust,zorder=4)
    for i in range(1,3):a.plot([x,y],[i,i],c=teal,lw=1.6)
    if l>=3:a.plot([x,y],[3,3],c=teal,lw=1.6,ls=':');a.scatter(x,3,facecolors='white',edgecolors=teal,zorder=4,s=105)
    a.text((x+y)/2,.1,title,color=navy,fontsize=10,ha='center',weight='bold')
    a.text((x+y)/2,-.46,str(max(l-3,0))+' return only',color=rust,fontsize=9.5,ha='center')
a.legend(handles=[Line2D([0],[0],color=teal,marker='o',lw=0,label='Can help a move'),Line2D([0],[0],color=rust,marker='o',lw=0,label='Return only')],loc='upper left',frameon=False,fontsize=9.5)
b.set_title('Two stacks  /  equal-volume check',color=navy,weight='bold',fontsize=12)
b.set_axisbelow(True);b.grid(axis='y',color='#dee4ec')
with open('sizes.csv') as f:rows=list(csv.DictReader(f))
for label,c,tag in [('prior',grey,'Earlier rule'),('split',teal,'Nearby ranks')]:
    u=[r for r in rows if r['law']==label and r['N']=='360' and r['start']=='0' and 8<=int(r['V'])<=40]
    b.plot([int(r['V']) for r in u],[100*float(r['gap']) for r in u],'.-',color=c,lw=2,label=tag)
b.set(ylabel='Mean height gap / volume (%)',xlabel='Total units at gt = 5',ylim=(0,23),xticks=[8,16,24,32,40])
b.legend(frameon=False,fontsize=9.5)
fig.text(.5,.035,'The dotted line marks the first possible addition. The curves compare different final volumes at one time.',ha='center',fontsize=9.5,color=navy)
with Path('ports.png').open('xb') as f:fig.savefig(f,format='png',dpi=135)
