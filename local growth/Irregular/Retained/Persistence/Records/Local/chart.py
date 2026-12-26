from scores import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.25),layout='constrained')
data=list(pulse_scores())[-2:]
blue='#176987';rust='#bb5126';ink='#193445'
fig.suptitle('Four releases on layout 1209',fontsize=16,fontweight='bold',color=ink)
mix=load('mixed_20261226_134424_838817/seed')['spectrum']['errors'][-1]
base_ref=load(l+'pulsefixed1209')
for j,record in enumerate(data):
    color=[blue,rust][j];name=['Thresholds','Spreading seeds'][j]
    total=100*record['difference']
    sm=np.array([record['smooth_error']]*2 if not j else mix)*100*base_ref['spectrum']['smooth']/record['reference']
    vals=[sm.mean(),total-sm.mean(),total]
    x=np.arange(3)+(j-.5)*.32
    a.bar(x,vals,.30,color=color,label=name,yerr=[np.ptp(sm)/2,np.ptp(sm)/2,0],capsize=3,ecolor=ink)
    for t,y in zip(x, vals):a.text(t,y+(.5 if y>0 else -1),f'{y:+.1f}',ha='center',fontsize=9,color=color)
    for key,kind in [('field_record','-o'),('momentum_record','--s')]:
        b.plot(range(1,5),100*np.array(record[key]),kind,color=color,lw=2,ms=5,label=name+(' · field' if key=='field_record' else ' · momentum'))
a.set_title('Where the pulse energy changed',color=ink)
a.set_ylabel('Difference as % of fixed total energy')
a.set_xticks(range(3),['Smooth','Fast','Total'])
a.set_ylim(-9,11);a.axhline(0,color=ink,lw=.8)
a.legend(loc='lower center',ncols=2,frameon=False,fontsize=9)
b.set_title('What the record kept at each release',color=ink)
b.set_xticks(range(1,5));b.set_xlabel('Release');b.set_ylabel('% of incoming squared norm')
b.legend(loc='upper left',fontsize=9,frameon=False)
for ax in [a,b]:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#e4ebef');ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(colors=ink)
path=base/'signals.png'
if path.exists():path=base/datetime.now().strftime('signals_%Y%m%d_%H%M%S_%f.png')
fig.savefig(path,dpi=150)
