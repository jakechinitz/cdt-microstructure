"""Static report figure from actual simulation outputs, no external assets."""
import numpy as np, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
assert not Path('Reversible volume.png').exists()
def rows(path):return np.genfromtxt(path,delimiter=',',names=True,dtype=None,encoding='utf-8')
r=rows('pair_root_trace.csv');co=rows('pair_coherent.csv');m=rows('pair_root.csv')
navy='#183449';teal='#047d77';ochre='#bd5318';gray='#536a78';soft='#dde6e8'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':navy,'axes.labelcolor':gray,'xtick.color':gray,'ytick.color':gray,'axes.edgecolor':soft,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
fig=plt.figure(figsize=(13,8),facecolor='white')
fig.text(.064,.935,'Reversible volume growth',fontsize=25,weight='bold')
fig.text(.064,.887,'One homogeneous quantum model   /   Mean scale from the lowest volume state   /   Dimensionless units',color=gray,fontsize=12)
ax=fig.add_axes([.075,.57,.875,.24])
t=r['t'];a=r['a'];D=2.25;v=.001
dust=(v*v/(2*D)+D*t**2)**(1/3)
ax.plot(t,a,color=teal,lw=3,label='With the archived release history')
ax.plot(t,dust,color=ochre,lw=2,ls='--',label='Without release')
ax.set(xlim=(0,max(t)),ylim=(0,3.1),xlabel='Clock time',ylabel='Scale from mean volume')
ax.legend(loc='upper left');ax.grid(axis='y',color=soft);ax.set_axisbelow(True)
ax.set_title('A    The same start leads to different late expansion',loc='left',weight='bold',fontsize=13,pad=10)
ax=fig.add_axes([.075,.158,.386,.245]);ax.set_title('B    Opposite phases, same initial probabilities',loc='left',fontsize=12,weight='bold',pad=14)
for s,c,title in [(1,teal,'Expanding phase'),(-1,ochre,'Contracting phase')]:
 p=co[(co['center']==350)&(co['orientation']==s)]
 ax.plot(p['time'],p['final_mean']/p['initial_mean'],'o-',c=c,label=title,lw=2)
ax.set(ylabel='Volume / initial volume',xlabel='Time in hopping units',xlim=(-.04,1.54),ylim=(0,4),xticks=[0,.5,1,1.5]);ax.grid(axis='y',color=soft);ax.set_axisbelow(True);ax.legend(fontsize=9)
ax=fig.add_axes([.561,.158,.384,.245]);ax.set_title('C    Total-volume noise falls with averaging',loc='left',fontsize=12,weight='bold',pad=14)
a=m[(m['input']=='mean')&(m['v']==.001)]
ax.barh([2,1,0],100*a['cv_end'],color=[ochre,gray,teal],height=.54)
for i,z in enumerate(a['cv_end']):ax.text(100*z+2,2-i,'%g%%'%(100*z),va='center',fontsize=10,weight='bold')
ax.set(yticks=[2,1,0],yticklabels=['1 mode','64 modes','4,096 modes'],xlabel='Late relative standard deviation (%)',xlim=(0,119),xticks=[0,25,50,75,100])
fig.text(.065,.045,'A and C use the archived mean release curve with a packet volume of 0.001.  B tests a separate constant vacuum.  C assumes independent modes.',color=gray,fontsize=10)
fig.savefig('Reversible volume.png',dpi=145)
