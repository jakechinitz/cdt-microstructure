from audit import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#163242';blue='#286582';teal='#008576';orange='#b55a24';red='#9e3456'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig=plt.figure(figsize=(11,7.1),facecolor='white')
fig.text(.062,.935,'Changing settings and changing geometry are different tests',weight='bold',size=17)
fig.text(.062,.886,'Each line follows one web for 3,000 sweeps. A complete shape trip visits both shaded bands and returns.',size=11)
tr=rows('walkers','csv')
for i,(nm,label) in enumerate(zip(names,['Thin','Spread','Contact A','Contact B'])):
    ax=fig.add_axes([.09+(i%2)*.475,.537-(i//2)*.36,.392,.237])
    data=rows(nm,'frames')
    z=np.array([float(r['A']) for r in data]).reshape(301,5)
    w=np.array([int(r['walker']) for r in data]).reshape(301,5)
    y=np.take_along_axis(z,np.argsort(w,axis=1),axis=1)
    ax.axhspan(0,.20,color='#e6f4f0');ax.axhspan(.45,.70,color='#e6f4f0')
    for v in [.2,.45]:ax.axhline(v,color='#65a99a',lw=1,ls='--')
    for j,c in enumerate([blue,teal,orange,red,'#7B69AC']):
        ax.plot(10*np.arange(301),y[:,j],lw=1.4,color=c)
    ax.set(xlim=(0,3000),ylim=(0,.70),xticks=[0,1000,2000,3000],yticks=[0,.2,.45,.65])
    info=[t for t in tr if t['run']==nm]
    st=sum(int(t['slot_trips']) for t in info);gt=sum(int(t['shape_trips']) for t in info)
    ax.text(0,1.115,label,weight='bold',transform=ax.transAxes,size=12)
    ax.text(1,1.115,f'{st} setting trips  /  {gt} shape trips',transform=ax.transAxes,ha='right',size=10)
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(length=0,pad=6)
    if i%2==0:ax.set_ylabel('Volume variation')
    if i>=2:ax.set_xlabel('Monte Carlo sweeps')
fig.text(.062,.038,'Volume variation is the first harmonic of ten wall counts. Larger values mean a stronger broad variation around a turn.',size=10)
assert not Path('walkers.png').exists()
fig.savefig('walkers.png',dpi=137)
