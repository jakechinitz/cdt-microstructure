import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path
import csv
blue='#226184';gold='#DE773C';ink='#142C40'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig=plt.figure(figsize=(10.8,6.1),facecolor='white')
fig.text(.05,.93,'The same wall count can hide different shortest loops',fontsize=18,weight='bold')
fig.text(.05,.877,'All runs below have 10 net wall crossings per turn and the full angular weight. Target size 1,024.',fontsize=11)
fig.text(.05,.793,'A    Shortest loop held at 10 edges',fontsize=13,weight='bold')
fig.legend(handles=[Patch(color=blue,label='Layered'),Patch(color=gold,label='In contact')],loc='center right',bbox_to_anchor=(.96,.80),frameon=False,ncol=2)
ax=fig.add_axes([.21,.427,.59,.33])
a=list(csv.DictReader(open('intervals.csv')))
r={e['name']:e for e in csv.DictReader(open('report.csv'))}
ns=['s_thin_on','s_spread_on','m0_plain_on','m0_touch_on','m1_plain_on','m1_touch_on']
labels=['Thin','Spread','Layered A','Contact A','Layered B','Contact B']
for j,n in enumerate(ns):
    for z in a:
        if z['name']==n:
            x,y=float(z['start']),float(z['end'])
            ax.barh(j,y-x,left=x,color=gold if int(z['contact']) else blue,height=.62)
    ax.text(6160,j,('%.2f%%'%(100*float(r[n]['active']))).replace('0.00%','0%'),va='center')
ax.text(6160,-.7,'Time in contact',fontsize=9,weight='bold')
ax.set(xlim=(0,6000),yticks=range(6),yticklabels=labels,ylim=(5.5,-.5),xlabel='Monte Carlo sweeps')
fig.text(.05,.295,'B    Shortest loop allowed to be 9 or 10 edges',fontsize=13,weight='bold')
fig.text(.05,.25,'Of 150 saved geometries, 149 were in contact with a nine-edge loop. The other was layered with ten.',fontsize=10.7)
bx=fig.add_axes([.21,.115,.59,.112])
for j,n in enumerate(['w0w1_on','w1w1_on']):
    data=[z for z in csv.DictReader(open('intrinsic.csv')) if z['name']==n]
    for z in data:
        bx.barh(j,16,left=int(z['sweep'])-18,height=.63,color=gold if z['contact']=='1' else blue)
    bx.text(1540,j,str(sum(z['period']=='9' for z in data))+' / 75 at nine',va='center')
bx.set(xlim=(0,1500),yticks=[0,1],yticklabels=['Layered A','Layered B'],ylim=(1.5,-.5),xlabel='One snapshot every 20 sweeps',xticks=range(0,1501,250))
for a in [ax,bx]:
    for s in a.spines.values():s.set_visible(False)
    a.tick_params(length=0,pad=6)
assert not Path('contact.png').exists()
fig.savefig('contact.png',dpi=140)
