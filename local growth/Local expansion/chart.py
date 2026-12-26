from compare import *
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from datetime import datetime
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(11.7,7.8),layout='constrained')
teal='#087a77';blue='#255896';rust='#b55222';ink='#182e41';gray='#657689'
fig.suptitle('Local expansion on a changing four-link web',fontsize=17,fontweight='bold',color=ink)
def line(ax,key,value,color,name,style='-',width=2.2):
    rows=get(key)['rows']
    xx=[r['t'] for r in rows if value in r and r['t']<=3]
    yy=[r[value] for r in rows if value in r and r['t']<=3]
    ax.plot(xx,yy,style,color=color,label=name,lw=width)
for name,col,title in [('accel/accel30',teal,'Λ = 3'),('screen/low',blue,'Λ = 0.75'),('screen/zero',rust,'Λ = 0')]:
    line(a,name,'h',col,title)
a.set_title('Local rates approach a vacuum-dependent value')
a.set_ylabel('Volume-weighted mean expansion rate');a.set_ylim(0,1.12)
a.legend(ncols=3,loc='lower left',frameon=False)
for name,sty,col,title in [('accel/accel30','-',teal,'Corrected'),('accel/live30','-',rust,'Original'),('large/same','--',ink,'Fixed, width 29')]:
    line(b,name,'curvature',col,title,sty,2 if sty=='-' else 1.6)
b.set_title('Splitting can introduce curvature spikes')
b.set_ylabel('RMS spatial curvature');b.legend(loc='upper right',frameon=False)
r=get('repeat/w9vac3')['rows']
t=[row['t'] for row in r]
c.plot(t,[row['scale'] for row in r],color=teal,lw=2.5,label='Metric length')
c.step(t,[(row['sites']/r[0]['sites'])**(1/3) for row in r],where='post',color=blue,lw=2.2,label='Cube root of site count')
c.set_title('Two generations of splits still reach a ceiling')
c.set_ylabel('Multiple of initial value');c.legend(loc='upper left',frameon=False)
for key,col,title in [('pilot/n15',rust,'15'),('screen/n21',gray,'21'),('accel/accel30',teal,'30, corrected'),('large/same',ink,'29, fixed')]:
    r=get(key)['rows']
    d.plot([y['t'] for y in r if 'wave' in y],[100*y['wave'] for y in r if 'wave' in y],'.-',color=col,label=title,lw=2)
d.axhline(5,color=blue,ls=':',lw=1.5)
d.set_title('Wave error falls at higher initial width')
d.set_ylabel('Relative RMS field error (%)');d.legend(ncols=2,loc='upper right',frameon=False,fontsize=8.5);d.set_ylim(0,11)
for ax in [a,b,c,d]:
    ax.set_xlabel('Proper time');ax.set_axisbelow(True);ax.grid(axis='y',color='#e1e7eb')
    ax.spines[['top','right','left']].set_visible(False);ax.tick_params(colors=ink);ax.title.set_color(ink)
target=base/'outcomes.png'
if target.exists():target=base/datetime.now().strftime('outcomes_%Y%m%d_%H%M%S.png')
fig.savefig(target,dpi=135)
