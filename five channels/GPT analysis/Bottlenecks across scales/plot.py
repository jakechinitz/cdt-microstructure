from report import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ink='#182f42'; axis='#385063'; muted='#e0e6eb'
keys=['16k','32k','64k','inherited 64k']
colors=['#087f75','#b43e23','#4872be','#8c5b9b']
fig,axs=plt.subplots(1,2,figsize=(12.8,5.9))
fig.subplots_adjust(top=.72,bottom=.2,left=.07,right=.97,wspace=.23)
fig.text(.04,.901,'Four faces still separate large parts of space',color=ink,fontsize=20,weight='bold')
fig.text(.04,.836,'300 spatial slices  •  10 saved runs  •  Each dot averages three large slices from one checkpoint.',color=axis,fontsize=11.5)
for a in axs:
    a.set_axisbelow(True)
    a.spines[['top','right','left']].set_visible(False)
    a.tick_params(axis='both',length=0,pad=6,colors=axis)
    a.grid(axis='y',color=muted)
a=axs[0]
for key,c in zip(keys,colors):
    s=f[f.group==key].groupby(['branch','step'])[['n','largest']].mean()
    a.scatter(s.n,100*s.largest,alpha=.72,c=c,s=27,lw=0,label=key if key=='inherited 64k' else 'fresh '+key)
a.set_ylim(0,52);a.set_xlim(400,3100)
a.set_yticks(range(0,51,10));a.yaxis.set_major_formatter(PercentFormatter(100,0))
a.set_title('Smaller side of the most even four-face split',loc='left',fontsize=12,color=ink,weight='bold',pad=13)
a.set_xlabel('Tetrahedra in a spatial slice',labelpad=9)
a.legend(frameon=False,loc='lower left',ncol=2,fontsize=10)
a=axs[1]
order=['round','refined','joined_round','joined_refined']+keys
lab=['Round','Refined round','Two joined','Two refined, joined','Fresh 16k','Fresh 32k','Fresh 64k','Inherited 64k']
vals=[ref[ref.branch==k].ac.iloc[0] for k in order[:4]]+[f[f.group==k].ac.mean() for k in keys]
a.barh(range(8),vals,color=['#9aa8b2']*4+colors,height=.58)
a.set_ylim(7.65,-.65)
a.set_yticks([])
for i,(k,v) in enumerate(zip(lab,vals)):
    a.text(-.025,i,k,ha='right',va='center',fontsize=9.4,color=axis)
    a.text(v+.014,i,'%.2f'%v,va='center',color=ink,fontsize=10)
a.set_xlim(-.40,1.085)
a.set_xticks([0,.25,.5,.75,1])
a.set_title('Slow exchange remains visible after grouping',loc='left',fontsize=12,color=ink,weight='bold',pad=13)
a.set_xlabel('Remaining correlation after size-adjusted diffusion',labelpad=9)
a.axvline(0,color=axis,lw=.7)
fig.text(.04,.044,'Higher correlation means slower mixing. Blocks average about 64 tetrahedra. Diffusion measures geometry, not physical time.',color=axis,fontsize=10)
fig.savefig(out/'comparison.png',dpi=145)
