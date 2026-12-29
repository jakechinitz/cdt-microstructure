from diagnose import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bfccd6','text.color':'#183244','axes.labelcolor':'#183244','xtick.color':'#344a62','ytick.color':'#344a62'})
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.6))
fig.subplots_adjust(left=.128,bottom=.23,top=.726,right=.963,wspace=.43)
fig.text(.025,.919,'A new rotation helps one statistic, but the simulation still depends on its start',size=15.5,weight='bold')
fig.text(.025,.854,'Target 512   /   two sets of seeds   /   three starting shapes   /   16,000 sweeps each',size=11)
teal='#007970';blue='#385178';gray='#c1d2db';brown='#b34a20'
d={r['mode']:r for r in csv.DictReader(open('screens.csv')) if r['seed']=='both'}
fields=['N4','N0','density','distance','share','noninteger']
a.axvspan(1,1.1,color='#e7f4ed');a.axvline(1.10,color='#5c806d',ls='--',lw=1)
for i,k in enumerate(fields):
    z=[float(d[x][k]) for x in ['prior','turn']]
    a.plot(z,[i,i],color='#9bb1ba',lw=1.8)
    a.scatter(z[0],i,color=blue,s=63,marker='o',zorder=4)
    a.scatter(z[1],i,color=brown,s=60,marker='D',zorder=5)
a.set(xlim=(1.035,1.205),ylim=(5.55,-.55),yticks=range(6),yticklabels=['Volume','Vertices','Vertex density','Distance','Busiest share','Timing mismatch'],xlabel='R-hat   /   target ≤ 1.10')
a.set_xticks([1.05,1.10,1.15,1.20]);a.set_title('Agreement among six chains',loc='left',weight='bold',pad=31)
a.legend(handles=[Line2D([],[],marker='o',lw=0,color=blue,label='Previous'),Line2D([],[],marker='D',lw=0,color=brown,label='With rotation')],bbox_to_anchor=(0,1.105),loc='upper left',borderaxespad=0,ncol=2,frameon=False)
r=[v for v in csv.DictReader(open('arcs.csv')) if v['mode']=='turn']
y=np.arange(12)
b.barh(y,[int(z['maximum']) for z in r],color=gray,height=.72,label='Disjoint in the mesh')
b.barh(y,[int(z['simultaneous']) for z in r],color=teal,height=.72,label='On one clock')
b.set(ylim=(11.7,-.7),xlim=(0,10.2),xticks=range(0,11,2),yticks=[.5,2.5,4.5,6.5,8.5,10.5],yticklabels=[k+' '+s for k in ['A','B'] for s in ['thin','warm','spread']],xlabel='Number of minimum-size cross-sections')
b.axhline(5.5,color='#8da9b4',lw=.75)
b.set_title('What the new webs permit',loc='left',weight='bold',pad=31)
b.legend(loc='upper left',bbox_to_anchor=(0,1.105),borderaxespad=0,ncol=2,frameon=False,fontsize=9)
fig.text(.026,.083,'Each pair of bars shows a midpoint and endpoint. Dark bars count cuts verified on a specially chosen clock.',size=9.5)
fig.text(.026,.035,'They give lower bounds. The length of the light bar is a geometric maximum and does not measure physical duration.',size=9.5)
with open('rotation.png','xb') as f:fig.savefig(f,format='png',dpi=140)
