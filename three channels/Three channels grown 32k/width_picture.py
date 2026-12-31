from width_context import *
def picture(prefix):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r=read(Path(prefix+'.json'));v=r['observed'];m=r['model']['trace'];ends=prefix=='WIDTH_MEASUREMENT'
    A='#0c787a';B='#a54072';ink='#152f46';note='#425a70'
    fig,(a,b)=plt.subplots(1,2,figsize=(11,4.8),dpi=155,gridspec_kw={'width_ratios':[1,1.6]})
    fig.subplots_adjust(left=.14,right=.975,bottom=.24,top=.73,wspace=.32)
    fig.text(.04,.89,'32k   |   How much does the hump width vary?',color=ink,weight='bold',fontsize=16)
    fig.text(.04,.815,'Width in layers, measured from spatial volume  ·  '+r['phase'],fontsize=10,color=note)
    for ax in (a,b):
        for edge in ax.spines.values():edge.set_visible(False)
        ax.tick_params(labelsize=9,colors=note,length=0,pad=7);ax.set_axisbelow(True)
    for pos,(z,c) in enumerate([(v[1]['V'],B),(v[0]['V'],A),(m,'#516981')]):
        a.plot(z['q'][::2],[pos,pos],lw=6,c=c,solid_capstyle='round')
        a.scatter([z['mean']],[pos],color=c,s=92,zorder=5,edgecolor='white',linewidth=1.4)
        a.text(z['mean'],pos+.19,'%.2f'%z['mean'],ha='center',fontsize=10,color=c,weight='bold')
    a.set_yticks([0,1,2],['Web 2','Web 1','Fitted model']);a.set_xlim(6,16);a.set_ylim(-.45,2.54)
    a.grid(axis='x',alpha=.27);a.set_title('Single snapshots',fontsize=11,loc='left',color=ink,weight='bold')
    b.set_title('Same web over five successive 20k blocks',fontsize=11,loc='left',color=ink,weight='bold')
    b.grid(axis='y',alpha=.27)
    for i,c in enumerate([A,B]):
        h=v[i]['V']['blocks']
        b.plot(range(1,6),h,color=c,lw=2,marker='o',ms=6)
        b.text(5.12,h[-1],'Web '+str(i+1),fontsize=9,color=c,weight='bold',va='center')
    b.set_xlim(.72,5.95);b.set_xticks(range(1,6));b.set_ylim(min(6,*[min(q['V']['blocks'])-.5 for q in v]),max(15,*[max(q['V']['blocks'])+.5 for q in v]))
    b.set_xlabel('Block number',color=note,fontsize=9)
    fig.text(.04,.077,'Left bars cover the central 90% of snapshots. Dots show means. The fitted model uses both webs’ settling data.',fontsize=9,color=note)
    fig.text(.04,.032,'The fitted snapshot range cannot set a pass mark for a 100,000-sweep average.',fontsize=9,color=note)
    with open(prefix+'.png','xb') as f:fig.savefig(f,format='png')
if __name__=='__main__':
    if sys.argv[1:]==['watch']:
        watch()
        if Path('WIDTH_MEASUREMENT.md').exists():
            picture('WIDTH_MEASUREMENT')
            with open('WIDTH_MEASUREMENT.md','a',encoding='utf8') as f:f.write('\n![Distribution and blocks](WIDTH_MEASUREMENT.png)\n')
    elif sys.argv[1:]==['settling']:picture('WIDTH_SETTLING')
