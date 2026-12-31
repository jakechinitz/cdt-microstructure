from duration import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def generate():
    assert all(sha(here0/k)==v for k,v in read('duration_lock.json').items())
    y=[]
    for i in [0,1]:
        initial=[read(f'pair_{i}_1/{k}.json') for k in range(6)]
        pre=[read(f'late_{i}_8/{k}.json') for k in range(5)]
        age=[read(f'age{i}/{k}.json') for k in [1000,1250,1500]]
        x=[0,100,200,300,400,500,550,600,650,700,750,1000,1250,1500]
        tet=[100*(1-np.mean(s['kept'][1:])) for s in initial]+[100*(1-np.mean(s['original'][1:])) for s in pre]+[100*(1-np.mean(s['remaining'][1:])) for s in age]
        edges=[sum(s['gone']) for s in initial]+[s['grid_gone'] for s in pre]+[s['still_gone'] for s in age]
        allr=[s['remaining'][1:] for s in age]
        ranges=[np.min(1-np.array(allr[-1])),np.max(1-np.array(allr[-1]))]
        print(i,tet[-3:],edges[-3:],ranges)
        print([[r['spatial'],r['timelike'],r['sites'],r['fresh'],r['new_loss'],r['gone250'],r['availability']['direct'],r['old_vertex_lost'],np.mean(r['vol'][-100:])] for r in age])
        y.append(dict(i=i,x=x,tet=tet,edges=edges,final_range=ranges))
    put(here0/'progress.json',y)
    fig,ax=plt.subplots(1,2,figsize=(10.5,4.55))
    fig.subplots_adjust(left=.075,right=.98,top=.76,bottom=.2,wspace=.18)
    for i,d in enumerate(y):
        color=['#01665e','#a14d13'][i]
        name=['Web A','Web B'][i]
        ax[0].plot(d['x'],d['tet'],color=color,label=name,marker='o',ms=3,lw=2)
        doses=[0,1,8]
        rows=[read(f'late_{i}_{r}/4.json') for r in doses]
        bars=ax[1].bar(np.arange(3)+(i-.5)*.37,[a['gone'] for a in rows],width=.34,color=color)
        ax[1].bar_label(bars,padding=2)
    ax[0].set_ylim(0,102);ax[1].set_ylim(0,108)
    ax[0].axhline(90,ls='--',color='#686868')
    ax[0].text(40,93,'90% minimum per layer',size=9)
    ax[0].axvline(500,color='#929292',ls=':')
    ax[0].text(535,72,'Higher frequency',size=9)
    ax[0].legend(frameon=False,loc='upper right',bbox_to_anchor=(1,.89),ncol=2,fontsize=8)
    ax[0].set_xticks([0,500,1000,1500]);ax[0].set_xlabel('Sampling sweeps')
    ax[1].set_xticks([0,1,2],['Off','Standard','8× standard']);ax[1].set_xlabel('Frequency of collective attempts')
    ax[0].set_title('Original spatial tetrahedra replaced, mean %',size=11)
    ax[1].set_title('Spatial edges replaced over the same 250 sweeps',size=11)
    for a in ax:a.grid(axis='y',alpha=.15);a.spines[['right','top']].set_visible(False);a.set_axisbelow(True)
    fig.text(.06,.91,'Collective moves help, but much of the original mesh survives',size=15,weight='bold')
    fig.text(.06,.045,'Left   High-frequency trajectory after sweep 500.        Right   Paired tests from the same two sweep-500 states.',size=10)
    p=here0/'mobility.png'
    if not p.exists():fig.savefig(p,dpi=130)
if __name__=='__main__':
    job=guard.limit()
    generate()
