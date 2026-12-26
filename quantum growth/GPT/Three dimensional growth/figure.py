import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
navy='#16324b';teal='#007568';orange='#b9532a';grey='#516a81'
def get(s):return np.genfromtxt(s+'.csv',delimiter=',',names=True)
fig,(a,b)=plt.subplots(1,2,figsize=(11.3,4.7))
fig.subplots_adjust(left=.078,bottom=.235,top=.74,wspace=.30,right=.97)
for ax in a,b:
    ax.spines[:].set_visible(False);ax.grid(axis='y',color='#dee6ef');ax.set_axisbelow(True)
    ax.tick_params(length=0,color=navy,labelcolor=navy,pad=5)
a.set_title('Bare start  /  14 periodic regions',weight='bold',fontsize=12,color=navy,pad=14)
for n,co,l in [(18,teal,'18 extra units allowed'),(12,orange,'12 extra units allowed')]:
    x=get('skew18_cut%d_-1.98'%n)
    a.plot(x['t'],x['extra'],lw=2.6 if n==18 else 1.7,ls='-' if n==18 else '--',c=co,label=l)
a.set(ylim=(0,2.7),xlim=(0,8),yticks=[0,.5,1,1.5,2,2.5],ylabel='Mean units added',xlabel='Time in units of 1/g')
a.legend(ncol=1,fontsize=9.5,frameon=False,loc='upper left')
b.set_title('Populated start  /  six neighbours',weight='bold',fontsize=12,color=navy,pad=14)
y=get('startscan')
for r,co in [('acc_099',teal)]:
    b.plot(y['K'],y[r],lw=2.6,c=co)
b.axhline(0,c=navy,lw=.9);b.axhline(.04,c=grey,lw=1.2,ls='--')
b.set(xscale='log',xlim=(3.7,161),ylim=(-.213,.065),xticks=[4,10,20,40,92,160],ylabel='Initial volume acceleration / volume',xlabel='Centre of initial packet per stack')
b.set_xticklabels(['4','10','20','40','92','160']);b.minorticks_off()
b.scatter(92,y['acc_099'][91],c=orange,s=32,zorder=4)
b.text(4.4,.015,'Large-start limit   +0.04',color=grey,fontsize=9)
b.annotate('Changes sign at 92',(92,0),xytext=(20,-.110),arrowprops=dict(arrowstyle='->',color=orange),color=orange,fontsize=10)
fig.text(.5,.92,'The starting state changes the outcome',weight='bold',color=navy,ha='center',fontsize=16)
fig.text(.5,.835,'Same reversible rule and price  q/g = −1.98',ha='center',color=grey,fontsize=11)
fig.text(.5,.06,'Left shows full finite-time evolution. Right shows the initial acceleration only, for the specified family of packets.',color=navy,ha='center',fontsize=10)
with Path('starts.png').open('xb') as f:fig.savefig(f,format='png',dpi=129)
