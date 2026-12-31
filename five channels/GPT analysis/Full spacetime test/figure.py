from results import *
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
assert len(g)==30
fig,ax=plt.subplots(1,2,figsize=(12.6,5.8))
fig.subplots_adjust(left=.06,right=.96,bottom=.225,top=.735,wspace=.25)
ink='#1a3345';tone='#445b70';teal='#067566';gold='#ae520e';blue='#355999'
fig.text(.042,.9,'Neighboring layers open routes, but diffusion stays slow',fontsize=18.8,color=ink,weight='bold')
fig.text(.042,.825,'Full four-dimensional histories   /   Equal rates through each shared face   /   30 saved geometries',color=tone,fontsize=11)
for a in ax:
    a.set_axisbelow(True);a.spines[['top','right','left']].set_visible(False)
    a.tick_params(axis='both',length=0,pad=6,colors=tone)
    a.grid(axis='y',color='#dae3e8')
group=['16k','32k','64k','inherited']
names=['16k','32k','Fresh 64k','Older 64k']
r0=r[r['mode']=='graph']
a=ax[0]
data=[r0[r0.name.str.startswith('regular')].cross_ac]+[g[g.group==s].cross_ac for s in group]+[r0[r0.name.str.startswith('pinched')].cross_ac]
for i,sub in enumerate(data):
    color=teal if i==0 else (gold if i==5 else blue)
    a.bar(i,sub.mean(),color=color,alpha=.82,width=.65)
    a.scatter(i+np.linspace(-.2,.2,len(sub)),sub,s=18,edgecolors='white',color=ink,lw=.5,zorder=4)
    a.text(i,max(sub)+.04,'%.2f'%sub.mean(),ha='center',color=ink,weight='bold',fontsize=10)
a.set_xticks(range(6),['Regular','16k','32k','Fresh\n64k','Older\n64k','Pinched'])
a.set_ylim(0,1);a.set_title('How much of a spatial split remains?',loc='left',color=ink,fontsize=12,pad=15,weight='bold')
a=ax[1]
a.axhspan(3.5,4.5,color='#e4eee9')
a.axhline(4,color=teal,lw=1,linestyle=':')
k=[8,16,32,64,128,256]
for label,z,c,mark in [('Flat 4D',r0[r0.name=='flat8'],teal,'s'),('32k',g[g.group=='32k'],blue,'o'),('Older 64k',g[g.group=='inherited'],gold,'D')]:
    y=np.array([z['ds%d'%j].mean() for j in k])
    ok=np.array([z['tr%d'%(2*j)].min()>=10 for j in k])
    a.plot(np.arange(6),y,c=c,lw=1.5,ls='--',alpha=.45)
    a.plot(np.arange(6)[ok],y[ok],color=c,lw=2.3,marker=mark,ms=6,label=label)
    a.scatter(np.arange(6)[~ok],y[~ok],marker=mark,edgecolors=c,facecolors='white',s=36,zorder=5)
a.set_xticks(range(6),[str(j)+'–'+str(j*2) for j in k],fontsize=8.5)
a.set_xlabel('Diffusion interval in mean walk steps',labelpad=9,color=tone)
a.set_ylim(0,4.75);a.set_yticks([0,1,2,3,4])
a.legend(loc='lower left',ncol=3,frameon=False,fontsize=9.4)
a.set_title('Dimension inferred from returns',loc='left',color=ink,fontsize=12,pad=15,weight='bold')
fig.text(.04,.078,'Left  /  Higher correlation means slower exchange between sides. Each dot represents a geometry. Bars show means.',fontsize=9.5,color=tone)
fig.text(.04,.033,'Right  /  Open markers flag finite-size risk in at least one history. The shaded band marks the preliminary range around four.',fontsize=9.5,color=tone)
fig.savefig(out/'spacetime.png',dpi=140)
