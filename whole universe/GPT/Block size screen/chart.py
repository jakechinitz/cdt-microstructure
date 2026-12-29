from analyze import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c1c9cf','text.color':'#183144','axes.labelcolor':'#183144','xtick.color':'#42586a','ytick.color':'#42586a'})
fig,ax=plt.subplots(2,3,figsize=(12.3,7.3))
fig.subplots_adjust(left=.075,bottom=.157,top=.785,right=.975,wspace=.3,hspace=.6)
fig.text(.036,.93,'The apparent drop in crowding depends on the starting web',fontsize=18,weight='bold')
fig.text(.036,.873,'Period 10   /   one block attempt in eight   /   thin and spread starts at each target   /   α = 1',fontsize=11)
labels=['Thin start','Spread start'];cols=['#156683','#c35321']
ts=[512,1024,2048]
titles=['Peak incidence share','Vertices per piece','Mean distance in hops']
for j,key in enumerate(['share','density','distance']):
    a=ax[0,j];a.grid(axis='y',color='#e3e7ea');a.set_title(titles[j],loc='left',fontsize=11,weight='bold')
    for k in (0,1):
        y=[np.mean(paired(t)[1][k][key]) for t in ts]
        a.plot(range(3),y,'o-',color=cols[k],lw=2,ms=6,label=labels[k])
    a.set_xticks(range(3),['512','1,024','2,048']);a.set_xlim(-.12,2.12)
    a.set_xlabel('Target pieces')
    if key=='share':a.set_ylim(.06,.17);a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    if key=='distance':a.set_ylim(7,46)
    if key=='density':a.set_ylim(.05,.23)
fig.legend(*ax[0,0].get_legend_handles_labels(),loc='upper right',bbox_to_anchor=(.98,.92),frameon=False,ncol=2)
for j,t in enumerate(ts):
    a=ax[1,j];a.set_title(f'{t:,} target   /   timing mismatch',weight='bold',fontsize=11,loc='left')
    a.set_ylim(-.05,1.05);a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    a.grid(axis='y',color='#e3e7ea')
    n,_,traces=paired(t);a.axvspan(n*5,n*10,color='#ecf1f6')
    for k,(q,_) in enumerate(traces):
        a.plot(q['sweep'],q['noninteger'],lw=1.2,color=cols[k])
    a.set_xlabel('Monte Carlo sweeps')
    a.set_xlim(0,max(u['sweep'][-1] for u,_ in traces))
fig.text(.035,.059,'Shading marks the matched windows used above. Mismatch counts pieces where local arrows cannot all be read as one-tick steps.',fontsize=9.5)
fig.text(.035,.026,'The lower panels track sampler motion. At 2,048 the two starts still occupy very different geometries.',fontsize=9.5)
with open('size.png','xb') as f:fig.savefig(f,dpi=132,format='png')
