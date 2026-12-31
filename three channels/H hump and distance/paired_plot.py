from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
fs=[r for r in csv.DictReader(open('route_frames.csv')) if r['part']=='2']
cs=['#788e9f','#345a7a','#0c827f','#b14421']
fig,axs=plt.subplots(1,2,figsize=(11.3,5.1),sharey=True)
fig.subplots_adjust(top=.72,bottom=.24,left=.068,right=.97,wspace=.13)
fig.text(.046,.905,"What changes when the path can leave the layer?",size=18,weight='bold',color='#102e40')
fig.text(.046,.82,"Far-distance contrast   /   Absolute log points averaged over four snapshots per set. Small dots show individual snapshots.",color='#345067',size=10)
for i,ax in enumerate(axs):
    ax.set_axisbelow(True)
    for j,(name,col) in enumerate(zip(['H1','H2','H3','H4'],cs)):
        rows=[r for r in fs if r['window']==('primary','repeat')[i] and r['web']==name]
        for k,key in enumerate(['inside','through']):
            v=np.abs([float(r[key]) for r in rows])
            x=j+(-.16 if not k else .16)
            mu=v.mean()
            ax.bar(x,mu,.27,facecolor=col if k==0 else 'white',edgecolor=col,lw=1.4)
            ax.plot(x+np.linspace(-.084,.084,4),v,'o',ms=4.7,color='#122e40',markeredgecolor='white',markeredgewidth=.55)
            ax.text(x,max(v)+.67,f'{mu:.1f}',ha='center',va='center',weight='bold',size=10,color=col)
    ax.set_title(['First set','Repeat set'][i],size=12,loc='left',color='#163447',weight='bold')
    ax.set_xticks(range(4),['H1','H2','H3','H4'])
    ax.set_ylim(0,21);ax.set_xlim(-.55,3.55)
    ax.set_yticks(range(0,20,3))
    ax.tick_params(length=0,pad=7,colors='#30485e',labelsize=10)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color='#d9e2eb',linewidth=.65)
handles=[Line2D([],[],marker='s',linestyle='',color='#365870',markerfacecolor=c,markersize=10) for c in ['#365870','white']]
fig.legend(handles,['Inside the layer','Through the whole graph'],ncol=2,loc='lower center',bbox_to_anchor=(.5,.092),frameon=False,fontsize=10)
fig.text(.5,.049,"H1 and H2 are calm. H3 and H4 stutter. Each comparison uses the same pairs of tetrahedra.",ha='center',color='#345067',size=10)
fig.savefig('paired_paths.png',dpi=125)
