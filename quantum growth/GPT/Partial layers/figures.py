import sys, numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
q,b=map(Path,sys.argv[1:])
def read(p):return np.genfromtxt(p,delimiter=',',names=True)
navy='#19354e';teal='#00867c';orange='#c45220'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'font.size':10})
fig,axes=plt.subplots(2,2,figsize=(11.7,7.3))
fig.subplots_adjust(hspace=.59,wspace=.23,top=.815,bottom=.1,left=.075,right=.965)
fig.text(.06,.935,'A finite layer fills and empties',fontsize=20,weight='bold')
fig.text(.06,.893,'One-family box with eight places. The two time axes describe different measurements.',fontsize=11)
for a in axes.flat:
    a.grid(axis='y',alpha=.24);a.set_axisbelow(True);a.tick_params(length=0,pad=5)
ax=axes[0,0]
r=read(q/'all_0.0459_empty.csv');s=read(q/'front_0.0459_empty.csv')
x=r['tau']/np.pi
ax.plot(x,r['mean'],color=teal,lw=3,label='All sites')
ax.plot(x,8*np.sin(np.pi*x)**2,ls='--',color=navy,lw=1.2,label='Zero cost')
ax.plot(x,s['mean'],color=orange,lw=1.5,label='Connected only')
ax.set(xlim=(0,2),ylim=(0,10),xticks=np.arange(0,2.1,.5),yticks=[0,2,4,6,8],xlabel='Evolution parameter τ / π')
ax.legend(ncol=3,frameon=False,fontsize=8,loc='upper center')
ax.set_title('Mean added events',loc='left',fontweight='bold')
ax=axes[0,1]
y=np.loadtxt(b/'slices_0.csv',delimiter=',',skiprows=1)
t=np.arange(-5,10)+.5
for i,label,col in [(100,'τ = π/2',teal),(50,'τ = π/4',orange),(200,'τ = π',navy)]:
    m=y[i,1:16];sd=y[i,16:]
    ax.plot(t,m,'o-',ms=3,lw=2,label=label,color=col)
    ax.fill_between(t,m-sd,m+sd,color=col,alpha=.13)
ax.set(ylim=(-.1,2.25),xlabel='Slice time in the web',xticks=[-4,-2,0,2,4,6,8])
ax.legend(frameon=False,fontsize=8,loc='upper right')
ax.set_title('Excess spatial volume  ·  bands show 1 SD',loc='left',fontweight='bold')
ax=axes[1,0]
z=read('stiffness.csv')
ax.plot(z['midpoint'],z['stiffness'],'o-',color=teal,lw=2)
ax.set(xlabel='Mean excess volume at slice 2.5 across each step',ylim=(0,.36))
ax.set_title('Response to a volume phase gradient',loc='left',fontweight='bold')
ax=axes[1,1]
r=read('bridge_series.csv')
ax.plot(r['tau']/np.pi,r['cross'],color=teal,lw=2,label='With intermediate state')
ax.axhline(0,color=orange,lw=2,label='Product states alone')
ax.legend(loc='upper center',frameon=False,fontsize=8,ncol=2)
ax.set(xlim=(0,2),ylim=(-.04,1.),xticks=np.arange(0,2.1,.5),xlabel='Evolution parameter τ / π')
ax.set_title('Separate one-site test  ·  crossing probability',loc='left',fontweight='bold')
fig.savefig('summary.png',dpi=165)
