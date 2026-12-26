"""Comparison on identical old cells. Times shown are samples, not a fitted curve."""
from pathlib import Path
import numpy as np,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
here=Path(__file__).resolve().parent
fig=plt.figure(figsize=(11,6.7),facecolor='#F8F8F4')
dark='#163646';blue='#086961';gold='#AE532C'
plt.rcParams.update({'text.color':dark,'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,'font.size':11,'axes.facecolor':'#F8F8F4'})
fig.text(.08,.925,'The disturbance reaches the old cells, then fades',fontsize=22,fontweight='bold')
fig.text(.08,.867,'301,056 original tetrahedra    /    43,008 added in a strip    /    Same initial motion in both runs',fontsize=12)
data=list(csv.DictReader(open(here/'matched3584.csv')))
def series(method,name):return np.array([float(i[name]) for i in data if i['method']==method])
t=series('angles','t')
def base(pos,title):
    ax=fig.add_axes(pos)
    ax.set_title(title,loc='left',fontsize=13,fontweight='bold',pad=17)
    ax.spines[['top','right','left']].set_visible(False);ax.spines['bottom'].set_color('#bec6c3')
    ax.grid(axis='y',color='#ccd5d4',alpha=.7,linewidth=.8)
    ax.tick_params(length=0,pad=7)
    return ax
a=base([.08,.26,.38,.49],'Curvature difference on old cells')
for method,col,marker in [('angles',blue,'o'),('metric',gold,'+')]:
    v=series(method,'oldRMS')
    a.plot(t,v,color=col,lw=2 if marker=='o' else 0,marker=marker,ms=6 if marker=='o' else 9,markerfacecolor='white',markeredgewidth=1.6)
a.set_xlim(-.06,3.06);a.set_ylim(-.002,.137);a.set_xlabel('Time since addition',labelpad=10)
a.set_yticks([0,.03,.06,.09,.12]);a.yaxis.set_major_formatter(PercentFormatter(1,0))
a.text(1.32,.102,'Peak   12.04%\nEnd       0.011%',color=blue,fontsize=13,linespacing=1.6)
b=base([.58,.26,.38,.49],'Extra proper volume vs. unchanged run')
b.plot(t,series('angles','extra'),color=blue,lw=2,marker='o',ms=6,markerfacecolor='white',markeredgewidth=1.6)
b.plot(t,series('metric','extra'),color=gold,lw=0,marker='+',ms=9,markeredgewidth=1.6)
b.set_xlim(-.06,3.06);b.set_ylim(0,.165);b.set_yticks([0,.05,.1,.15]);b.yaxis.set_major_formatter(PercentFormatter(1,0))
b.set_xlabel('Time since addition',labelpad=10)
b.text(.32,.065,'The region keeps its volume gain.\nAt the end it is 15.1% larger.',color=blue,fontsize=12,linespacing=1.55)
fig.text(.08,.111,'○   Spatial angle evolution',color=blue,fontweight='bold')
fig.text(.355,.111,'+   Metric evolution',color=gold,fontweight='bold')
fig.text(.08,.053,'Curvature is a volume-weighted RMS difference in units of de Sitter curvature. Both calculations use layer symmetry.',fontsize=10)
with open(here/'cell_addition.png','xb') as f:fig.savefig(f,dpi=160,format='png')
