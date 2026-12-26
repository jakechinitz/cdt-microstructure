from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime
here=Path(__file__).resolve().parent
def fetch(name):return json.loads((here/(name+'.json')).read_text())
teal='#007974'; navy='#103044';red='#b14225';ochre='#976000'
plt.rcParams.update({'font.size':10,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy})
fig,(a,b)=plt.subplots(1,2,figsize=(11.5,4.6))
fig.subplots_adjust(top=.73,bottom=.235,left=.066,right=.97,wspace=.22)
fig.text(.03,.90,'Can the wave cross a growing patch?',fontsize=20,weight='bold')
fig.text(.03,.81,'Expanding classical metric    /    729 starting regions    /    one round of refinement with a speed limit on the front',fontsize=10.5)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d9e2e7')
    ax.tick_params(length=0,pad=5)
    ax.spines[:].set_visible(False)
    ax.set_xticks([0,.2,.4,.6,.8,1])
    ax.set_xlim(0,1.07)
    ax.set_xlabel('Simulation time',labelpad=6)
a.set_title('Regions split  (%)',loc='left',fontsize=12,pad=12,weight='bold')
for fn,n,c in [('113111_111128',1,navy),('113159_388056',27,teal)]:
    r=fetch('metric_20261226_'+fn+'/results')['rows']
    a.step([x['t'] for x in r],[100*x['parents']/729 for x in r],where='post',color=c,lw=2.5,label=str(n)+(' origin' if n==1 else ' origins'))
a.set_ylim(-3,105);a.legend(frameon=False,loc='upper left')
b.set_title('Long-wave error with 27 origins  (%)',loc='left',fontsize=12,pad=12,weight='bold')
for filename,col,lab in [('literal_20261226_113301_823184/packet',red,'Four neighbours'),('literal_20261226_113301_823184/adjusted',ochre,'Conserve momentum'),('active_20261226_113308_391038/case0',teal,'Wider transfer')]:
    r=fetch(filename)['rows']
    b.plot([x['t'] for x in r],[100*x['field'] for x in r],lw=2.2,color=col,label=lab)
b.axhline(5,ls=':',color=navy,lw=1)
b.text(.08,7,'5% target',fontsize=9)
b.legend(frameon=False,loc='upper left',fontsize=9)
b.set_ylim(-2,55)
fig.text(.03,.044,'The wider rule evolves only released modes. It combines information from several nearby regions in each step.',fontsize=10,color=teal,weight='bold')
path=here/datetime.now().strftime('fronts_%Y%m%d_%H%M%S.png')
fig.savefig(path,dpi=130);print(path.name)
