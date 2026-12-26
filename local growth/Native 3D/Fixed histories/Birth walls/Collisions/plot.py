from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
src=sorted(root.glob('slices_*.jsonl'))[-1]
r={x['name']:x['series'] for x in map(json.loads,src.read_text().splitlines())}
fig,axes=plt.subplots(1,2,figsize=(11.6,5.25),sharey=True)
ink='#152d42'
fig.subplots_adjust(left=.08,right=.98,bottom=.22,top=.73,wspace=.10)
fig.text(.078,.91,'How much space a collision adds',fontsize=20,weight='bold',color=ink)
fig.text(.078,.842,'Births prescribed on the same 64-event starting web. Volumes measured in units of one regular site.',fontsize=11,color=ink)
for ax,name,title in zip(axes,['unfinished','triple'],['Two births, second at an unfinished edge','Three overlapping births']):
    a,b=r[name]
    X=np.arange(len(a['vol']))+4.5
    for Y,c,l,st in [(a['vol'],'#00756c','Intrinsic volume','-'),(b['vol'],'#cb6030','Alternative lengths','--'),(a['counts'],'#58677b','Event count',':')]:
        ax.plot(X-(.5 if st==':' else 0),Y,color=c,label=l,lw=2.4,ls=st)
    ax.set_title(title,fontsize=11,color=ink,loc='left',pad=12,weight='bold')
    ax.set_xlim(4,38);ax.set_ylim(40,409);ax.set_xticks([5,10,15,20,25,30,35])
    ax.set_yticks([64,125,216,343,400]);ax.grid(axis='y',color='#d2dde1',lw=.7)
    for spine in ax.spines.values():spine.set_visible(False)
    ax.tick_params(length=0,labelcolor=ink,pad=5)
    ax.set_xlabel('Tick',color=ink)
    x=a['peak_cut'];y=a['peak']
    ax.scatter(x,y,color='#00756c',s=24,zorder=4)
    ax.text(x,y+13,str(round(y)),ha='center',color='#00756c',weight='bold')
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.016),ncol=3,frameon=False)
with (root/(src.stem+'.png')).open('xb') as f:fig.savefig(f,format='png',dpi=132)
