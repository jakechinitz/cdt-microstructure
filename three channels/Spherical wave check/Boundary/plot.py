from rig import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def draw():
    read=lambda name:json.loads((base/name).read_bytes())
    a=read("scores.json")
    fig,ax=plt.subplots(1,2,figsize=(10,4.5),sharey=True)
    fig.subplots_adjust(left=.10,right=.97,top=.73,bottom=.20,wspace=.075)
    colors={2:'#b54c0a',0:'#657581',-2:'#006fa3'}
    for j,sign in enumerate((-1,1)):
        for i in range(6):
            run=read('reading%d.json'%i)
            if run['bulk']!=sign:continue
            val=np.array([r['a'] for r in run['rows']])[:, :,2,0].mean(1)/a['ref']
            src=run['source']
            ax[j].plot(np.arange(16)*100,val,lw=2,color=colors[src],ls='--' if src==0 else '-',label={2:'Positive boundary',-2:'Negative boundary',0:'Neutral boundary'}[src])
        ax[j].set_ylim(-.65,.65)
        ax[j].set_xticks([0,500,1000,1500])
        ax[j].axhline(0,color='#3a4652',lw=1)
        ax[j].axvspan(1050,1500,color='#555555',alpha=.08)
        ax[j].set_title(['Negative starting shear','Positive starting shear'][j],size=11)
        ax[j].set_xlabel('Sampling sweeps')
        ax[j].grid(axis='y',alpha=.2)
        ax[j].spines[['top','right']].set_visible(False)
    ax[0].set_ylabel('Shear relative to boundary amplitude')
    l,n=ax[0].get_legend_handles_labels()
    fig.legend(l,n,loc='upper left',bbox_to_anchor=(.08,.907),frameon=False,ncol=3)
    fig.text(.08,.93,'Two layers away, the interior remembers its starting shear',size=15,weight='bold')
    fig.text(.1,.038,'Shading marks the last five snapshots. Each curve is one short trajectory on a periodic calibration box.',size=9,color='#3c4e5f')
    p=base/'response.png'
    if not p.exists():fig.savefig(p,dpi=130)
if __name__=='__main__':
    job=guard.limit()
    draw()
