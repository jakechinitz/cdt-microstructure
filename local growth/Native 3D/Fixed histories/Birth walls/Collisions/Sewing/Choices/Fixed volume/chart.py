from ensemble import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
def read():
    data=[];p={}
    for d in ['windows','long']:
        folder=sorted(root.glob(d+'*/counts.csv'))[-1].parent
        data+=list(csv.DictReader((folder/'counts.csv').open()))
        p.update(dict(np.load(folder/'profiles.npz')))
    return [r for r in data if r['target']=='125' and r['half_pct']=='0.1' and r.get('peak')],p
def plot():
    d,P=read()
    R=load()
    fig=plt.figure(figsize=(12,7.3))
    gs=fig.add_gridspec(2,2,left=.078,right=.966,top=.77,bottom=.127,wspace=.19,hspace=.49,height_ratios=[1.15,1])
    colors=['#0A756A','#AB471C'];ink='#172D40'
    fig.text(.073,.93,'The two length rules give different growth histories',fontsize=18,fontweight='bold',color=ink)
    fig.text(.073,.881,'408 layers   /   64 sites at both ends   /   four-volume within 0.1% of 51,000 regular site units',color=ink,fontsize=11)
    def style(ax):
        ax.grid(axis='y',color='#dfe5ea',lw=.75);ax.set_axisbelow(True)
        for sp in ax.spines.values():sp.set_visible(False)
        ax.tick_params(length=0,pad=5,labelcolor=ink,labelsize=9)
    for j,name in enumerate(['4/3','3/4']):
        ax=fig.add_subplot(gs[0,j]);style(ax)
        y,s=P['d408_'+str(j)+'_both_action'];x=np.arange(len(y))
        ax.fill_between(x,y-s,y+s,alpha=.14,color=colors[j],lw=0)
        # The first draw in the main run is recovered using its seed.
        T=info(R,j,408,125,.001)
        r,(idx,pr)=measure(T,j,408,125,.001,'both','action')
        rng=np.random.default_rng(497+16+j*4+1)
        case=rng.choice(idx,2048,p=pr)[0]
        v=series(rng,T[0][case],slices(R,j))
        ax.plot(x,v,lw=1,color=ink)
        ax.plot(x,y,color=colors[j],lw=2)
        ax.set(xlim=(0,408),ylim=(0,269),xticks=[0,100,200,300,408],yticks=[0,64,125,216],xlabel='Layer')
        if j==0:ax.set_ylabel('Spatial volume')
        ax.set_title(('Default' if not j else 'Alternative')+'    q(6) = '+name,loc='left',fontweight='bold',color=colors[j],pad=8,fontsize=12)
        del T;gc.collect()
    fig.text(.075,.822,'Thin line shows one draw. The thicker line and shading show the ensemble mean and one standard deviation.',fontsize=10,color=ink)
    for j,policy in enumerate(['both','distinct']):
        ax=fig.add_subplot(gs[1,j]);style(ax)
        for h,q in enumerate(['4/3','3/4']):
            for mode in ('count','action'):
                b=sorted([r for r in d if r['pile']==policy and r['mode']==mode and r['rule']==q],key=lambda r:int(r['layers']))
                ax.plot([int(r['layers']) for r in b],[float(r['episodes']) for r in b],color=colors[h],ls='--' if mode=='count' else '-',lw=1.2 if mode=='count' else 2.1,marker='.' if mode=='count' else 'o',ms=5)
        ax.set(xticks=[136,204,272,340,408],yticks=[1,2,3,4,5],ylim=(.6,5.3),xlabel='Duration in layers')
        if j==0:ax.set_ylabel('Mean excursions')
        ax.set_title(['Same-site births allowed','Distinct birth sites required'][j],loc='left',fontsize=11,fontweight='bold',color=ink,pad=6)
    fig.text(.075,.033,'Solid lines include the angular weight. Dashed lines show counting alone. An excursion ends on return to width four.',fontsize=10,color=ink)
    path=root/datetime.now().strftime('profiles_%Y%m%d_%H%M%S.png')
    with path.open('xb') as f:fig.savefig(f,format='png',dpi=120)
    print(path.name)
if __name__=='__main__':plot()
