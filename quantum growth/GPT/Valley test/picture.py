import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import csv
navy='#183652';teal='#008576';red='#bc4b1c';pale='#CAD6DF'
fig,axes=plt.subplots(1,3,figsize=(11.8,4.6),gridspec_kw={'width_ratios':[.85,.85,1.18]})
fig.subplots_adjust(top=.74,bottom=.22,left=.035,right=.96,wspace=.26)
fig.text(.045,.89,'Does the weight favour filling a gap?',size=20,color=navy,weight='bold')
fig.text(.045,.805,'Both choices add one event at the same tick. Grey lines show the shared past.',size=11,color=navy)
for i,ax in enumerate(axes[:2]):
    ax.set_aspect('equal')
    ax.set_xlim(-1.45,1.45);ax.set_ylim(-.35,2.64);ax.axis('off')
    ax.set_title(['Fill the gap','Extend the tip'][i],color=navy,fontweight='bold',fontsize=13)
    col=[teal,red][i]
    for sign in (1,-1):
        ax.plot([0,sign*.57],[0,1],lw=2,color=pale)
        if sign==1 or not i:ax.plot([sign*.57,i*1.14],[1,2],lw=2,color=col)
    for x,y in [(0,0),(-.57,1),(.57,1)]:
        ax.add_patch(Circle((x,y),.093,facecolor=navy,zorder=5))
    for x in [0,1.14]:
        ax.add_patch(Circle((x,2),.118,facecolor=col if x==i*1.14 else 'white',edgecolor=col if x==i*1.14 else pale,lw=1.6,zorder=6))
    ax.text(0,-.32,['Two incoming side links','One incoming side link'][i],color=col,fontsize=10,ha='center')
ax=axes[2]
ax.set_title('Valley weight ÷ alternative',fontsize=13,color=navy,weight='bold',pad=10)
rows=list(csv.DictReader(open('contrasts.csv')))
r=[next(r for r in rows if r['test']==k) for k in ['adjacent','stacked_end','stacked_join']]
ax.set(xlim=(.947,1.009),ylim=(-.5,2.5))
ax.axvline(1,color=navy,ls=':',lw=1.3)
for y,(row,label) in enumerate(zip(r[::-1],['Rejoin','Separate ends','Same tick'])):
    d=float(row['euclidean_ratio'])
    ax.plot([d,1],[y,y],lw=3,color=red)
    ax.scatter([d],[y],s=52,color=red)
    ax.text(.9475,y+.21,label,color=navy,fontsize=10)
    ax.text(1.008,y+.21,f'{d:.4f}',color=red,fontsize=10,ha='right',weight='bold')
ax.spines[:].set_visible(False);ax.set_yticks([]);ax.set_xticks([.95,.97,.99,1.]);ax.tick_params(colors=navy,length=0)
fig.text(.045,.074,'Ratios below 1 favour the alternative. Fixed edge sets from the first search, curvature strength 0.0459, zero volume price.',size=10,color=navy)
fig.savefig('valley.png',dpi=140)
