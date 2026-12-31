from round_check import y,root,np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator
q=y[y['size']==32]
fig,ax=plt.subplots(1,2,figsize=(12,5.5))
fig.subplots_adjust(left=.077,right=.965,top=.73,bottom=.19,wspace=.27)
ink='#1c3144';teal='#057768';red='#b1432b';blue='#3360a5'
fig.text(.047,.9,'One cut, two incompatible area estimates',weight='bold',fontsize=20,color=ink)
fig.text(.047,.828,'41 regular half-volume cuts across the two 32k runs. Each cut uses the original tetrahedra.',fontsize=11,color=ink)
for a in ax:
    a.spines[['top','right','left']].set_visible(False);a.tick_params(axis='both',length=0,pad=7,colors=ink)
    a.set_axisbelow(True);a.grid(axis='y',color='#dee5ec')
a=ax[0]
x=np.array([.02,.25,.5,1])
for key,name,color in [('tube3','Volume near cut',red),('ray','Straight paths',teal)]:
    m=q[[key+'_'+str(i) for i in range(4)]].values
    l,v,u=np.quantile(m,[.1,.5,.9],axis=0)
    a.fill_between(x,l,u,color=color,alpha=.12)
    a.plot(x,v,'o-',color=color,label=name,lw=2)
a.axhline(1,ls='--',color=ink,lw=1)
a.set_yscale('log');a.set_ylim(.30,13)
a.set_yticks([.4,.6,1,2,4,8,12],['0.4','0.6','1','2','4','8','12'])
a.yaxis.set_minor_locator(NullLocator())
a.set_xticks(x,['0.02','0.25','0.50','1.00'])
a.set_xlabel('Probe distance h in edge lengths',labelpad=9)
a.set_title('Estimated area / counted face area',loc='left',color=ink,pad=11,weight='bold')
a.text(.07,7.4,'Volume near cut',color=red,weight='bold')
a.text(.08,.405,'Straight paths',color=teal,weight='bold')
a=ax[1]
a.set_title('Faces needed to divide a slice in half',loc='left',color=ink,pad=11,weight='bold')
xs=np.linspace(940,2140,100)
a.plot(xs,4*np.pi*(xs*np.sqrt(2)/12/(2*np.pi**2))**(2/3)/(np.sqrt(3)/4),color=ink,ls='--')
a.text(1435,148,'Round-space minimum',color=ink)
for j,c,m in [(0,blue,'o'),(1,'#a36203','^')]:
    w=q[q.slot==j]
    a.scatter(w.n,w.nf,s=33,color=c,marker=m,label='Branch '+str(j+1),alpha=.85)
a.set_xlim(900,2200);a.set_ylim(0,170);a.set_xticks([1000,1250,1500,1750,2000]);a.set_yticks([0,40,80,120,160])
a.legend(loc='center right',frameon=False)
a.set_xlabel('Tetrahedra in the slice',labelpad=9)
fig.text(.046,.035,'Left shows medians and the 10th–90th percentiles. Right converts the round-sphere area into units of one triangular face.',fontsize=9,color=ink)
fig.savefig(root/'areas.png',dpi=150)
