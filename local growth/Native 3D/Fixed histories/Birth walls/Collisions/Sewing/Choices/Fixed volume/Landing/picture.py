from rerun import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def data():
    r=combined()
    score={n:r[str(n)+str(n+1)]['rules']['claude']['raw'] for n in [3,4,5,6]}
    for n in (7,8):
        score[n]=json.loads(sorted(folder.glob('wide_%s_*.json'%n))[-1].read_text())['rules']['claude']['raw']
    for n in (4,10,12):
        v=json.loads(sorted(folder.glob('big_%s_*.json'%n))[-1].read_text())['raw']
        if n==4:assert abs(score[n]-v)<1.e-8
        score[n]=v
    return score
if __name__=='__main__':
    d=data()
    x=np.arange(3,7)
    fit=np.polyfit(x,[d[k] for k in x],2)
    print(d,fit,'residual',max(abs(np.polyval(fit,k)-v) for k,v in d.items()))
    fig,(a,b)=plt.subplots(1,2,figsize=(12.8,5.7),gridspec_kw={'width_ratios':[1.15,1]})
    fig.subplots_adjust(left=.071,right=.971,top=.737,bottom=.22,wspace=.24)
    ink='#152E46';teal='#02756B';rust='#AE491C'
    fig.text(.064,.902,'A wider web reverses the score for adding one layer of cells',fontsize=19,weight='bold',color=ink)
    fig.text(.065,.839,'Landing distances  /  Claude’s feasibility completion  /  Angular score before multiplication by 0.04593',fontsize=11,color='#50647A')
    for ax in (a,b):
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#c2cdd5')
        ax.tick_params(length=0,pad=7,colors=ink)
        ax.grid(axis='y',color='#dbe3ea',lw=.75)
        ax.set_axisbelow(True)
    a.set_title('One birth, from width n to n + 1',loc='left',fontsize=13,weight='bold',pad=15,color=ink)
    z=np.linspace(3,12,140)
    a.plot(z,np.polyval(fit,z),color=teal,ls='--',lw=1.6)
    a.axhline(0,lw=1,color='#73899e')
    for k,v in d.items():
        a.scatter([k],[v],s=62,edgecolors=teal if v>0 else rust,linewidth=2,c=(teal if k<=6 else 'white'),zorder=3)
        if k in (5,8,10,12):a.text(k-.08,v+2.1,'%.2f'%v,ha='center',fontsize=10.5,weight='bold',color=teal if v>0 else rust)
    a.set(xticks=range(3,13),ylim=(-16,21),xlim=(2.6,12.62),xlabel='Initial width n')
    a.text(.02,.07,'Dashed curve fitted to widths 3–6 only',transform=a.transAxes,fontsize=9.5,color=ink)
    b.set_title('Excursions in 408 layers',loc='left',fontsize=13,weight='bold',pad=15,color=ink)
    logs=rows(sorted(folder.glob('timing*.csv'))[-1])
    for k,mode in enumerate(['count','action']):
        y=[float(r['episodes']) for r in logs if r['layers']=='408' and r['half_pct']=='0.1' and r['mode']==mode]
        b.bar(np.arange(4)+(k-.5)*.36,y,.34,label=['Counting only','Counting + angles'][k],color=['#A7BCCF',teal][k])
    b.set(xticks=range(4),xticklabels=[30,34,38,42],ylim=(0,7.4),xlabel='Minimum transition length in layers')
    b.legend(ncol=2,loc='upper right',frameon=False,fontsize=9)
    fig.text(.065,.045,'Right panel uses the nonnegative, symmetric completion. Volume target 51,000 ± 51. Each excursion leaves width 4 and returns.',fontsize=10,color=ink)
    fig.savefig(folder/datetime.now().strftime('landing_%Y%m%d_%H%M%S.png'),dpi=145)
