from analyze import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#32485c','text.color':'#142d44','xtick.color':'#405669','ytick.color':'#405669','xtick.major.size':0,'ytick.major.size':0,'font.size':10})
colors=['#8293ab','#155280','#107c75','#bb481a']
fig,ax=plt.subplots(1,2,figsize=(12,5.7))
fig.subplots_adjust(left=.065,right=.97,wspace=.22,bottom=.22,top=.73)
fig.text(.05,.915,"Hump-only diffusion and distances within a layer",weight='bold',size=18)
fig.text(.05,.85,"260k archived geometries    /    Solid lines show the first four snapshots per web. Dotted lines show the four repeat snapshots.",size=10.5)
fig.text(.05,.046,"Distance contrast is signed relative to each web’s early high-vertex layers. Negative values mean shorter paths there.",size=10,color='#405669')
curves=[];sens=[]
for tag,style in [('primary','-'),('repeat',':')]:
    rr=get(tag)
    assert len(rr)==16
    for i,n in enumerate(par):
        rows=[r for r in rr if r['name']==n]
        p=np.array([r['P'] for r in rows])
        slopes=d(p.mean(-1)).mean(0)
        base=d(np.array([r['allP'] for r in rows]).mean(-1)).mean(0)
        j=slopes.argmax()
        assert j not in (0,len(slopes)-1)
        omit=[d(np.delete(p,k,axis=-1).mean(-1)).mean(0).max() for k in range(4)]
        sens.append(dict(tag=tag,web=n,omit_probe_min=min(omit),omit_probe_max=max(omit),
             mean_relative_to_floor=np.mean([r['n'] for r in rows]*p.mean(-1)[:,j+1])))
        for k in range(len(slopes)):
            curves.append(dict(tag=tag,web=n,t0=T[k],t1=T[k+1],all=base[k],hump=slopes[k]))
        scores=np.mean([[s[key] for key in keys[:8]] for s in map(spatial,rows)],axis=0)
        a,b=ax
        a.plot(np.sqrt(T[1:]*T[:-1]),slopes,style,color=colors[i],lw=2,label=n if style=='-' else None)
        b.plot(probs,scores,style,color=colors[i],lw=2,marker='o' if style=='-' else '',ms=4)
a.set_xscale('log')
a.set_xticks([10,30,100,300,1000,2000],['10','30','100','300','1,000','2,000'])
a.set_ylim(1.55,4.65)
a.set_title('Spectral dimension from hump starts',loc='left',weight='bold',pad=14)
a.set_xlabel('Diffusion steps  ·  log scale',labelpad=10)
a.axhline(4,color='#818e99',lw=.8,ls='--',zorder=0)
a.legend(frameon=False,ncol=2,loc='upper left')
b.set_xticks([1,10,25,50,75,90],[f'{z}%' for z in (1,10,25,50,75,90)])
b.set_xlabel('Share of pairs reached within that distance',labelpad=10)
b.set_title('Alternation in distance  ·  log points',loc='left',weight='bold',pad=14)
b.axhline(0,color='#879fb3',lw=.8)
for c in ax:
    c.grid(axis='y',lw=.7,color='#dfe7ed')
    c.set_axisbelow(True)
    c.minorticks_off()
fig.savefig('distances_and_diffusion.png',dpi=135)
for file,data in [('curves.csv',curves),('sensitivity.csv',sens)]:
    if not Path(file).exists():output(file,data)
