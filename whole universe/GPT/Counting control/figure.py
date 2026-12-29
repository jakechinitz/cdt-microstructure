from analysis import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
z=load()
fig,axes=plt.subplots(2,3,figsize=(11.2,5.85),sharey=True,sharex=True)
ink='#132735'
grey='#45596e'
fig.subplots_adjust(left=.091,right=.98,bottom=.192,top=.742,wspace=.092,hspace=.21)
fig.text(.019,.925,'Removing the angular weight changes how much stays connected',size=16,weight='bold',color=ink)
fig.text(.02,.865,'Largest share after cutting narrow necks   /   Equal edge lengths, period 10, target 1,024 pieces',color=grey,size=11)
pal={'off':'#037975','on':'#b14c20'}
for i,t in enumerate(['Original volume window','Tighter window · run 1','Tighter window · run 2']):
    axes[0,i].set_title(t,color=ink,size=11,weight='bold',pad=10)
    for j,s in enumerate(['thin','spread']):
        ax=axes[j,i]
        ax.axvspan(3000,6000,color='#edf2f7',alpha=.85,lw=0)
        ax.axhline(50,ls='--',color='#78879a',lw=1)
        for arm in ('on','off'):
            y=z[f'r{i}_{s}_{arm}']
            xs=np.array([r['sweep'] for r in y])
            ys=np.array([100*r['largest'] for r in y])
            ax.plot(xs,ys,color=pal[arm],lw=.6,alpha=.28)
            ax.plot(xs.reshape(-1,10).mean(axis=1),ys.reshape(-1,10).mean(axis=1),marker='o',ms=2,color=pal[arm],lw=1.85)
            ax.plot(6000,ys[-1],marker='o',ms=4,color=pal[arm])
        ax.set(xlim=(-100,6160),ylim=(-2,104),xticks=range(0,6001,1500),yticks=[0,25,50,75,100])
        ax.yaxis.set_major_formatter(PercentFormatter(decimals=0));ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=5,labelcolor=grey,labelsize=9)
        if i==0:ax.set_ylabel(s.capitalize()+' start',color=ink,size=10,weight='bold',labelpad=7)
fig.legend(handles=[Line2D([0],[0],color=c,lw=2.5,label=t) for c,t in [(pal['off'],'Counting only'),(pal['on'],'Angular weight')]],loc='lower left',bbox_to_anchor=(.01,.063),frameon=False,ncol=2)
fig.text(.98,.09,'Sampler sweeps   /   shaded half used for comparisons',ha='right',color=grey,size=10)
fig.text(.02,.026,'Bold lines average 200 sweeps. Faint lines show individual checkpoints. Dots at 6,000 mark final webs. The threshold is 50%.',color=grey,size=9)
with open('control.png','xb') as f:fig.savefig(f,dpi=140,format='png')
