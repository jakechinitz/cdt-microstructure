from run import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ink='#173047';teal='#05786e';blue='#205d8e';yellow='#d27521';red='#992e50'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig=plt.figure(figsize=(10,7.2),facecolor='white')
fig.text(.065,.94,'Contact changes improved local agreement',weight='bold',size=18)
fig.text(.065,.892,'Four starts at the same size and angular weight. Bulk geometry still depends on the run.',size=11)
a=fig.add_axes([.235,.557,.686,.26])
metrics=['L','median','distance','share','largest','N0']
def score(d):
    m={r['key']:float(r['R']) for r in csv.DictReader(open(d/'scores.csv'))}
    return [m[k] for k in metrics]
x=score(base);y=score(Path.cwd())
a.axvspan(1,1.05,color='#dcefe8');a.axvline(1.05,color=teal,ls=':',lw=1)
for j,(u,v) in enumerate(zip(x,y)):a.plot([u,v],[j,j],color='#bbc9d4',lw=2)
a.scatter(x,range(6),s=52,facecolor='white',edgecolor=ink,label='Original',zorder=3)
a.scatter(y,range(6),s=45,c=blue,label='Grouped',zorder=4)
a.set(xlim=(1,2.27),ylim=(5.5,-.5),yticks=range(6),yticklabels=['Shortest loop','Median vertex loop','Distance','Busiest vertex share','Largest part','Vertex count'])
a.legend(frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(1.04,1.25))
fig.text(.064,.839,'A   Agreement across runs',weight='bold',size=13)
fig.text(.235,.485,'R-hat closer to 1 is better. The green band marks the 1.05 threshold.',size=10)
fig.text(.064,.412,'B   Volume variation across ten wall intervals',weight='bold',size=13)
b=fig.add_axes([.108,.14,.81,.22])
rows=list(csv.DictReader(open('bins.csv')))
for n,c,t in zip(names,[blue,teal,yellow,red],['Thin','Spread','Contact A','Contact B']):
    z=[r for r in rows if r['model']=='grouped' and r['run']==n]
    b.plot([float(r['sweep']) for r in z],[float(r['amplitude']) for r in z],c=c,label=t,lw=1.6)
b.set(xlim=(0,6000),ylim=(0,.7),ylabel='First harmonic',xlabel='Monte Carlo sweeps')
b.axvspan(3000,6000,color='#edf1f5',zorder=-2)
b.legend(frameon=False,ncol=4,loc='lower right',bbox_to_anchor=(1.035,-.06),fontsize=9)
for ax in [a,b]:
    ax.tick_params(length=0,pad=6)
    for s in ax.spines.values():s.set_visible(False)
fig.text(.064,.025,'The shaded second half is the comparison interval. The first harmonic measures a single broad volume variation.',size=9.5)
assert not Path('agreement.png').exists()
fig.savefig('agreement.png',dpi=130)
