import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import csv
fig,axes=plt.subplots(1,2,figsize=(10.2,4.55),sharex=True,sharey=True)
fig.subplots_adjust(left=.078,right=.978,bottom=.254,top=.74,wspace=.085)
ink='#172f43'
fig.text(.02,.91,'Requiring two cells per face sharply reduces fragmentation',weight='bold',size=16,color=ink)
fig.text(.02,.837,'Equal lengths, same angular weight and volume controls. Each panel starts from the same web in both runs.',color='#45596e',size=10)
for j,s in enumerate(['thin','spread']):
    ax=axes[j]
    ax.axvspan(3000,6000,color='#eef3f6',lw=0)
    ax.axhline(50,ls='--',color='#78879a',lw=1)
    for path,pre,name,c in [('../Counting control/data1.csv','r1_','Original','#b14c20'),('paired_points.csv','paired_','Two owners per face','#00746b')]:
        rows=[a for a in csv.DictReader(open(path)) if a['run']==pre+s+'_on']
        x=np.array([float(a['sweep']) for a in rows]);y=np.array([float(a['largest'])*100 for a in rows])
        ax.plot(x,y,color=c,lw=.7,alpha=.32)
        ax.plot(x.reshape(-1,10).mean(1),y.reshape(-1,10).mean(1),color=c,lw=2.1,label=name)
        ax.text(6170,np.mean(y[150:]),f'{np.mean(y[150:]):.1f}%',fontsize=10,color=c,va='center',weight='bold')
    ax.set_title(s.capitalize()+' start',color=ink,fontsize=11,weight='bold')
    ax.set(xlim=(-50,7050),ylim=(-1,106),xticks=range(0,6001,1500),yticks=[0,25,50,75,100])
    ax.yaxis.set_major_formatter(PercentFormatter(decimals=0));ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5,labelcolor='#405769',labelsize=9)
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.007,.092),frameon=False,ncol=2)
fig.text(.975,.14,'Sampler sweeps  /  numbers give means over shaded half',ha='right',fontsize=9,color=ink)
fig.text(.02,.047,'Largest component after cutting spatial necks. Bold lines average 200 sweeps. Faint lines show individual checkpoints.',color=ink,fontsize=9)
with open('comparison.png','xb') as f:fig.savefig(f,dpi=130,format='png')
