from pathlib import Path
from datetime import datetime
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
def load(name,case):
    return json.loads((p/name/(case+'.json')).read_text())
old='series_20261226_125001_106523'
four='four_20261226_125343_786524'
trial='holdout_20261226_125744_677428'
ctrl='holdout_20261226_125708_555321'
ink='#192F45';teal='#087563';red='#AC402E';slate='#506A80'
fig=plt.figure(figsize=(11,7),facecolor='white')
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig.text(.066,.93,'A localized wave through four splits',size=21,weight='bold')
fig.text(.066,.878,'Energy relative to an identical pulse on a fixed grid. Expansion stops at t = 1.05 for a separate persistence check.',size=11)
def style(a):
    for k in ['top','right','left']:a.spines[k].set_visible(False)
    a.set_axisbelow(True);a.grid(axis='y',color='#E3E9EF')
def trace(data):
    r=[s for row in data['rows'] for s in row['readings']]
    return np.array([x['t'] for x in r]),np.array([x['H'] for x in r])
for j,(tag,title,col,limits) in enumerate([(old,'Original transfer',red,(-8,108)),(four,'Four local exchanges per split',teal,(-6,8))]):
    a=fig.add_axes([.093+j*.472,.488,.385,.285])
    style(a);a.set_title(title,loc='left',weight='bold',pad=13)
    t,H=trace(load(tag,'fixed'))
    a.axvspan(1.05,1.4,color='#F1F3F6')
    a.axhline(0,color=ink,lw=1.)
    for time in [.35,.53,.75,1.03]:a.axvline(time,color=slate,lw=.9,ls=':')
    for s,ls,label in [('threshold','-','Thresholds'),('seed','--','Seeds')]:
        u,U=trace(load(tag,s))
        assert np.array_equal(u,t)
        a.plot(t,100*(U/H-1),color=col if s=='threshold' else ink,lw=2,ls=ls,label=label)
    a.set(xlim=(0,1.4),ylim=limits,xticks=[0,.35,.53,.75,1.05,1.4],ylabel='Energy difference (%)',xlabel='Time')
    a.legend(fontsize=9,frameon=False,loc='upper left',handlelength=2.6)
s=load(trial,'threshold')['spectrum'];c=load(ctrl,'fixed')['spectrum']
delta=[100*(s[k]-c[k])/(c['fast']+c['smooth']) for k in ('smooth','fast')]
fig.text(.067,.322,'A narrower pulse on a fresh threshold layout',size=14,weight='bold')
a=fig.add_axes([.26,.104,.60,.175])
a.axvline(0,color=ink,lw=1)
for k,(err,col) in enumerate(zip(delta+[sum(delta)],[red,slate,teal])):
    a.barh(2-k,err,height=.62,color=col)
    a.text(err+.15*np.sign(err),2-k,f'{err:+.2f}%',va='center',ha='left' if err>0 else 'right',weight='bold')
a.set(yticks=[0,1,2],yticklabels=['Total','Short wavelengths','Smooth part'],xlim=(-5.2,6),xticks=[])
a.tick_params(length=0)
for side in a.spines.values():side.set_visible(False)
fig.text(.067,.036,'Each change is measured against the full energy of the fixed-grid control. The two time plots use different vertical scales.',size=9)
with (p/datetime.now().strftime('energy_%Y%m%d_%H%M%S.png')).open('xb') as f:fig.savefig(f,format='png',dpi=130)
