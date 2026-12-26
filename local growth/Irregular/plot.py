"""Plot archived results. Never overwrite a figure."""
from topology import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
def read(p):
    return json.loads((home/p).read_text())
def end(p):return 100*read(p)['rows'][-1]['error']
fig=plt.figure(figsize=(11,8.7),facecolor='white')
ink='#17314A';teal='#017A74';red='#AE4430'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig.text(.055,.945,'Irregular growth on a four-link network',fontsize=21,weight='bold')
fig.text(.055,.907,'Each coloured square marks when a parent pair splits into 27 pairs. One cross section of a 27³ grid, seed 1201.',fontsize=11)
cmap=ListedColormap(['#E6EDF0','#112F49','#14777E','#68BCA1','#F1CA7F'])
for j,(rule,label) in enumerate([('threshold','Independent thresholds'),('seed','Spreading from seeds')]):
    a=fig.add_axes([.058+.33*j,.56,.272,.28])
    ms=list(fronts(27,1201,rule))
    grid=np.where(ms[-1],5-np.sum(ms,axis=0),0)
    a.imshow(grid[:,:,13].T,origin='lower',cmap=cmap,vmin=0,vmax=4,interpolation='nearest')
    a.set_title(label,fontsize=12,weight='bold');a.axis('off')
fig.legend([Patch(facecolor=x) for x in cmap.colors[1:]+cmap.colors[:1]],
    ['First split','Second','Third','Fourth','Still coarse'],loc='center left',bbox_to_anchor=(.72,.7),frameon=False,fontsize=11,labelspacing=.9)
def panel(x,title):
    a=fig.add_axes([x,.135,.375,.305])
    for side in ['top','right','left']:a.spines[side].set_visible(False)
    a.set_title(title,loc='left',fontsize=12,weight='bold',pad=14)
    a.grid(axis='y',color='#DCE6EB');a.set_axisbelow(True)
    return a
a=panel(.085,'Short diagonal wave · endpoint error')
ys=[end(s) for s in ['fresh_20261226_120441_376227/diagonal.json','diag_20261226_120632_591033/d0.json','resolution_20261226_121033_627458/n45.json']]
a.bar(['27','33','45'],ys,color=[red,red,teal],width=.48)
a.set_ylim(0,11);a.axhline(5,ls='--',color=ink,lw=1);a.text(-.35,5.28,'5% target',size=9)
for i,y in enumerate(ys):a.text(i,y+.3 if y>5 else y-1,f'{y:.2f}%',ha='center',weight='bold',color=ink if y>5 else 'white')
a.set_xlabel('Initial width in parent pairs')
a=panel(.579,'Largest isolated impulse gain · width 15')
for path,mark,col,label in [('impulses_20261226_121151_434048','o',red,'Original transfer'),('stable_20261226_121309_365896','s',teal,'Stronger damping')]:
    ys=np.max([[x['peak'] for x in read(path+'/'+r+'.json')] for r in ['threshold','seed']],axis=0)
    a.plot(range(1,5),ys,color=col,marker=mark,label=label,lw=2.4)
    a.text(4.07,ys[-1],f'{ys[-1]:.2f}×',va='center',color=col,weight='bold')
a.set(xlim=(.85,4.81),ylim=(0,12),xticks=range(1,5),xlabel='Split stage')
a.legend(frameon=False,loc='upper left')
fig.text(.055,.032,'Left uses the original transfer with independent thresholds. Right takes the worst input over both growth rules at each stage.',fontsize=9)
with (home/datetime.now().strftime('fronts_%Y%m%d_%H%M%S.png')).open('xb') as f:fig.savefig(f,format='png',dpi=125)
