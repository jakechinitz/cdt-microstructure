from diagnose import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ac=read(here/'across.json')
r=read(here/'conditional.json')
d=read(here/'observed.json')['fresh16171']
items=[('32k  Web 1','fresh16171'),('32k  Web 2','fresh16399'),('16k  Parent 1','fresh16171-parent'),('16k  Parent 2','fresh16399-parent'),('64k  Fresh 1','fresh8171'),('64k  Fresh 2','fresh3299'),('64k  Smooth 1','C40'),('64k  Smooth 2','C40B'),('64k  Rough 1','C15'),('64k  Rough 2','C15B')]
fig,ax=plt.subplots(figsize=(10.5,6.5))
fig.subplots_adjust(left=.2,right=.95,bottom=.22,top=.76)
ink='#17344b'
blue='#177e81'
orange='#a84b22'
target=.033031707168157766
for i,(name,k) in enumerate(items):
    y=9-i
    s=ac[k]
    color=blue if not i else '#537595'
    ax.scatter(s['by_quarter'],[y]*4,facecolors='white',edgecolors=color,s=33,zorder=3)
    ax.scatter([s['k1']],[y],facecolors=color,s=60,zorder=4)
ax.set_yticks(range(10),[n for n,k in items][::-1])
ax.set_xlim(.010,.038)
ax.set_ylim(-.6,9.8)
ax.axvspan(target/1.25,target/.8,color='#fff2e5')
ax.axvline(target,color=orange,ls='--')
ax.text(target-.0003,9.25,'Web 1 target',fontsize=10,ha='right',color=orange)
ax.set_xticks(np.arange(.012,.037,.004))
ax.grid(axis='x',color='#c5d4de',alpha=.6)
for spine in ax.spines.values():spine.set_visible(False)
ax.tick_params(length=0,pad=8,labelsize=10,colors=ink)
fig.text(.057,.92,'The low stiffness shows up across the saved r = 5 histories',fontsize=17,fontweight='bold',color=ink)
fig.text(.057,.856,'Independent fitting method on the final 100,000 sweeps. Solid dots show the full estimate.',fontsize=11,color=ink)
fig.text(.057,.814,'Open circles show four 25,000-sweep blocks. Some histories share ancestors.',fontsize=11,color=ink)
fig.text(.57,.121,'Volume stiffness  k₁',ha='center',fontsize=11,color=ink)
fig.text(.057,.059,'Shading shows the displayed part of the agreement range for the width of 32k Web 1 only.',color=orange,fontsize=10)
fig.text(.057,.023,'Other rows test how often low stiffness occurs. Their gravity targets depend on their own widths.',fontsize=10,color=ink)
with (here/'stiffness.png').open('xb') as h:fig.savefig(h,dpi=145,format='png')
