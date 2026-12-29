import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
rows=list(csv.DictReader(open('scan_all.csv')))
fig,axes=plt.subplots(1,3,figsize=(12,4.6),sharey=True)
fig.subplots_adjust(left=.064,right=.973,top=.75,bottom=.23,wspace=.13)
fig.text(.015,.917,"How much of the web stays together after the cuts?",size=17,weight='bold',color='#132735')
fig.text(.016,.852,"Largest connected part as a share of all 4-simplices    /    Target volume 1,024    /    Period 10",size=11,color='#405769')
for j,ax in enumerate(axes):
    ax.set_title('α = '+str([.8,1.,1.2][j]),weight='bold',size=12,color='#132735')
    ax.axhline(50,color='#657787',lw=1.3,ls='--')
    for name,c in [('spread','#047C79'),('thin','#B3471A')]:
        z=[r for r in rows if r['run']==f'a{j}_'+name]
        x=[float(r['time']) for r in z];y=[100*float(r['share']) for r in z]
        ax.plot(x,y,color=c,lw=2,marker='o',markersize=3,label=name.capitalize()+' start')
        ax.text(x[-1]+1,y[-1],f'{y[-1]:.0f}%',color=c,weight='bold',fontsize=9,va='center')
    ax.set(xlim=(-1,71),ylim=(0,106),xticks=range(0,61,15),yticks=range(0,101,25))
    ax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelcolor='#405769')
    ax.set_axisbelow(True);ax.grid(axis='y',color='#dfe6ec')
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.007,.035),frameon=False,ncol=2)
fig.text(.335,.075,"Dashed line = 50% threshold",color='#405769')
fig.text(.972,.075,"Elapsed seconds on the PC",ha='right',color='#405769')
with open('paths.png','xb') as f:fig.savefig(f,dpi=145,format='png')
