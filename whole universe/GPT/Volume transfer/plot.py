from results import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#17354A';red='#B64D27';teal='#03776B';blue='#376893'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'ytick.color':ink,'xtick.color':ink,'font.size':10.5})
fig=plt.figure(figsize=(10,6.7),facecolor='white')
fig.text(.05,.932,'The fast start did not last',size=19,weight='bold')
fig.text(.05,.876,'Change in broad volume variation per second, relative to the existing moves. Higher is faster.',size=11)
ax=fig.add_axes([.305,.557,.60,.251])
a=[r for r in csv.DictReader(open('rates.csv')) if r['metric'] in ['A','spatial']]
ax.axvline(1,color=ink,ls='--',lw=1)
for i,r in enumerate(a):
    y=float(r['ratio']);u=float(r['lower']);v=float(r['upper']);col=teal if i==3 else blue
    ax.plot([u,v],[i,i],lw=3,color=col);ax.scatter(y,i,s=60,c=col,zorder=3)
    ax.text(v+.12,i,f'{y:.2f}×',va='center',size=10,weight='bold')
ax.set(ylim=(3.5,-.5),xlim=(0,6.12),yticks=range(4),yticklabels=['Time-edge, short','Time-edge, long','Vertex, short','Vertex, spatial measure only'],xticks=range(6),xticklabels=[f'{j}×' for j in range(6)])
fig.text(.05,.466,'The first three rows measure four-volume. Lines show 95% bootstrap intervals on these four starts.',size=10)
fig.text(.05,.383,'What each move can change',size=14,weight='bold')
data=list(csv.DictReader(open('split.csv')))
for j,(k,label,col) in enumerate([('spatialMove','Spatial walls',teal),('residualMove','Remaining contribution',blue),('netMove','Total four-volume profile',ink)]):
    b=fig.add_axes([.202+j*.265,.113,.235,.19])
    for i,t in enumerate(['shortBase','shortNew','shortP']):
        x=np.sqrt(np.mean([float(r[k])**2 for r in data if r['tag']==t]))
        b.barh(i,x,color=col,height=.49)
        b.text(x+.00065,i,f'{x:.3f}' if x else 'fixed',va='center',size=10)
    b.set(ylim=(2.5,-.5),xlim=(0,.04),xticks=[],yticks=range(3),yticklabels=['Existing moves','Time-edge','Vertex'] if not j else ['']*3)
    b.set_title(label,size=11,loc='left',weight='bold')
    for s in b.spines.values():s.set_visible(False)
    b.tick_params(length=0)
for s in ax.spines.values():s.set_visible(False)
ax.tick_params(length=0,pad=6)
fig.text(.05,.044,'Bars show RMS changes across short reset trials, before dividing by runtime. Each profile is normalized separately.',size=9.5)
assert not Path('transfer.png').exists()
fig.savefig('transfer.png',dpi=135)
