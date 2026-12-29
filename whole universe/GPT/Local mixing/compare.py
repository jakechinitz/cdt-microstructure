import sys
sys.path.insert(0,'../Fixed time geometry')
from analysis_fixed import rhat, names, np,save
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fields=['N4','N0','density','distance','share','noninteger']
def trace(n,r,base=''):
    return np.array([np.genfromtxt(f'{base}u512_{s}_{n}_{r}.csv',delimiter=',',names=True) for s in names])
base=trace(6000,0,'../Fixed time geometry/')
a=trace(16000,0);b=trace(16000,1)
sets=[base,a[:,:301],a,b,np.concatenate((a,b))]
out=[]
for z,name in zip(sets,['Previous','New','Extended A','Extended B','All six']):
    x=z[:,z.shape[1]//2+1:]
    vals={k:rhat(x[k]) for k in fields}
    print(name,*(round(v,3) for v in vals.values()))
    out.append(dict(group=name,**vals))
save('comparison.csv',out)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b4bfc7','text.color':'#172c42','axes.labelcolor':'#172c42','xtick.color':'#344a62','ytick.color':'#344a62'})
fig,(left,right)=plt.subplots(1,2,figsize=(11.4,5.05))
fig.subplots_adjust(left=.075,bottom=.255,top=.74,right=.975,wspace=.29)
fig.text(.026,.915,'The new moves bring the three starting geometries closer',fontsize=17,weight='bold')
fig.text(.026,.842,'Mean distance across the four-dimensional web   /   same starting states, weight and number of attempts',fontsize=11)
for ax,z,title in [(left,base,'Previous moves'),(right,a[:,:301],'With both new moves')]:
    ax.axvspan(3000,6000,color='#eef3f7')
    for u,name,color in zip(z,names,['#047a80','#be511c','#6143a6']):
        ax.plot(u['sweep'][1:].reshape(-1,10).mean(1),u['distance'][1:].reshape(-1,10).mean(1),label=name.title(),color=color,lw=1.9)
    ax.set(xlim=(0,6000),ylim=(9,26),xticks=np.arange(0,6001,1000),xlabel='Monte Carlo sweeps')
    ax.grid(axis='y',color='#dce3e9',alpha=.65);ax.set_title(title,loc='left',fontsize=12,weight='bold')
left.legend(ncol=3,frameon=False,loc='upper left');left.set_ylabel('Distance in hops')
fig.text(.026,.098,'Each point averages 200 sweeps. Shading marks the window used for the agreement test. Lower R-hat is better.',fontsize=9)
fig.text(.026,.045,'Distance R-hat fell from 1.81 to 1.17. The 1.10 cutoff passed in one of two longer runs at 16,000 sweeps.',fontsize=9)
with open('mixing.png','xb') as f:fig.savefig(f,dpi=132,format='png')
