import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
data=json.load(open('readings.json'))['runs']
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#CED5DC','xtick.color':'#485862','ytick.color':'#485862','text.color':'#162b3b','axes.labelcolor':'#485862'})
fig=plt.figure(figsize=(12,6.35),dpi=145)
grid=fig.add_gridspec(2,2,width_ratios=[1.68,1],hspace=.58,wspace=.3,left=.073,right=.945,top=.77,bottom=.19)
ax=fig.add_subplot(grid[:,0]);clr=['#197a74','#365c9c','#b86018','#912f50']
def chart(a):
 a.grid(axis='y',lw=.65,color='#dce3e8')
 a.tick_params(length=0,pad=6);a.set_axisbelow(True)
chart(ax)
fig.text(.048,.926,'The large runs stayed split',fontsize=20,fontweight='bold')
fig.text(.048,.865,'260,000 target N41   /   r = 3   /   80 layers                                               Archive analysis   •   30 December 2026',fontsize=11,color='#4d6474')
ax.set_title('Alternation score L over the preceding 200,000 sweeps',loc='left',fontsize=11,fontweight='bold',pad=12)
ax.set_xlim(193,650);ax.set_ylim(-.014,.308)
ax.set_xticks([200,300,400,500,600],['200k','300k','400k','500k','600k'])
ax.set_xlabel('Sweeps since growth began',labelpad=10)
ax.axhspan(.135,.165,color='#e8ebf0',alpha=.74)
for i,name in enumerate(['H1','H2','H3','H4']):
 r=data[name]
 x=[u['stop']/1000 for u in r['ends']]+[597.5]; y=[u['L'] for u in r['ends']]+[r['windows'][-1]['L']]
 ax.plot(x,y,color=clr[i],lw=2.4,marker='o',ms=3.5)
 ax.text(607,y[-1]+[-.011,.009,0,0][i],name,color=clr[i],va='center',weight='bold')
 if i>=2:
    b=fig.add_subplot(grid[i-2,1]);chart(b)
    b.set_title(name+'   /   Mean order of the busiest vertex',loc='left',fontsize=11,pad=10,fontweight='bold')
    b.plot(r['fixed_arc'],r['raw'],color=clr[i],lw=2.1,marker='o',ms=5)
    b.set_xticks(r['fixed_arc']);b.set_ylim(0,15500);b.set_yticks([0,5000,10000,15000],['0','5k','10k','15k'])
    b.set_xlabel('Layer number',labelpad=5)
fig.text(.048,.067,'Windows overlap. The shaded band runs from 0.135 to 0.165. The full rule includes additional safeguards.',fontsize=9,color='#4d6474')
fig.text(.048,.033,'Right panels use the regions selected at 100k–300k, then measured over 80 later checkpoints. The official 600k–800k window is incomplete.',fontsize=9,color='#4d6474')
with open('comparison.png','xb') as f:fig.savefig(f,format='png')
