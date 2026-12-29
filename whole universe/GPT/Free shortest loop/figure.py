from pathlib import Path
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv
from collections import Counter
from loop import names
ink='#132D42';blue='#226184';gold='#C85C26';green='#00836E'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig=plt.figure(figsize=(11,7),facecolor='white')
fig.text(.06,.94,'Where the short routes go',fontsize=19,weight='bold')
fig.text(.06,.89,'Four histories at target size 1,024. All have ten net wall crossings per turn.',fontsize=12)
a=fig.add_axes([.09,.57,.84,.245])
rows=list(csv.DictReader(open('frames.csv')))
for i,name in enumerate(names):
    series=np.array([float(x['L']) for x in rows if x['run']==name])
    a.plot(np.arange(200,6001,200),series.reshape(-1,10).mean(axis=1),label=['Thin','Spread','Contact A','Contact B'][i],lw=1.8,color=[blue,'#639DC3',gold,'#852C44'][i])
a.axhline(10,color=green,lw=2,ls=(0,(4,2)))
a.text(60,10.16,'Routes avoiding multi-wall vertices in all four runs',color=green)
a.set(ylim=(4.85,10.9),xlim=(0,6000),yticks=range(5,11),ylabel='Shortest loop (edges)',xlabel='Monte Carlo sweeps, averaged in groups of 200')
a.legend(ncol=4,bbox_to_anchor=(1,1.05),loc='lower right',frameon=False,borderaxespad=0)
fig.text(.06,.416,'Shortest loop in the second half of each run',fontsize=14,weight='bold')
fig.text(.06,.373,'Each comparison avoids the same number of vertices in a given geometry, about 6% on average.')
ctrl=list(csv.DictReader(open('controls.csv')))
d=[Counter(int(x['L']) for x in rows if int(x['sweep'])>3000),Counter(int(x['r'+str(i)]) for x in ctrl for i in range(5)),Counter(int(x['highest']) for x in ctrl),Counter(int(x['regularLoop']) for x in csv.DictReader(open('junctions.csv')) if int(x['sweep'])>3000)]
b=fig.add_axes([.26,.135,.67,.188])
for i,c in enumerate(d):
    offset=0
    for k,color in zip(range(5,11),['#702344','#BD4B34','#E68E42','#2F78A0','#354760',green]):
        v=c[k]/sum(c.values())
        b.barh(i,v,left=offset,height=.68,color=color)
        if v>.07:b.text(offset+v*.5,i,str(k)+' edges',color='white' if k!=7 else ink,ha='center',va='center',weight='bold')
        offset+=v
    assert sum(c[k] for k in range(5,11))==sum(c.values())
b.set(xlim=(0,1),ylim=(3.5,-.5),yticks=range(4),yticklabels=['All paths','Avoid random vertices','Avoid busiest vertices','Avoid multi-wall vertices'],xticks=np.arange(6)/5,xticklabels=['0%','20%','40%','60%','80%','100%'])
for ax in [a,b]:
    for x in ax.spines.values():x.set_visible(False)
    ax.tick_params(length=0,pad=6)
fig.text(.06,.035,'600 correlated snapshots. Five random choices per snapshot. Only the route search changes.',fontsize=10)
assert not Path('loops.png').exists()
fig.savefig('loops.png',dpi=132)
