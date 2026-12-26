import csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
with open('matched.csv') as f: rows=list(csv.DictReader(f))
with open('ring_52.csv') as f: runs=list(csv.DictReader(f))
def pick(rows,**kw):
    return [r for r in rows if all(r[k]==str(v) for k,v in kw.items())]
vs=lambda rows,k:np.array([float(r[k]) for r in rows])
def exact(t):
    w=np.sqrt(4-1.98**2)
    return 4*(1+(2*np.sinh(.5*w*t)/w)**2)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'axes.titleweight':'bold',
                     'text.color':'#1d3047','axes.labelcolor':'#1d3047','axes.titlecolor':'#1d3047'})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.3))
fig.subplots_adjust(left=.08,right=.98,bottom=.20,top=.73,wspace=.24)
for ax in [a,b]:
    ax.grid(axis='y',color='#dde4e9')
    ax.tick_params(length=0,pad=5,colors='#435063')
    ax.set_axisbelow(True)
v=pick(rows,cut=52,diagonal='fixed',gt=2.0)[:16]
a.plot(vs(v,'V'),vs(v,'uniform'),color='#66748a',lw=2,label='Equal strength')
t=np.linspace(0,2,101)
b.plot(t,exact(t),color='#66748a',lw=2)
for d,col,l in [('fixed','#006f6b','Link rule, fixed price'),('divergence','#bd6020','Link rule, diagonal follows links')]:
    s=pick(rows,cut=52,diagonal=d,gt=2.0)[:16]
    a.plot(vs(s,'V'),vs(s,'rough'),'.-',lw=2,color=col,label=l)
    u=pick(runs,c=1,diagonal=d)
    b.plot(vs(u,'gt'),vs(u,'mean'),'.-',lw=2,color=col)
    assert max(vs(u,'norm_error'))<1e-10
    print(d,'matched to uniform at same mean',vs(u,'diff_over_mean')[-1],1-1/(vs(u,'mean')[-1]/2-1))
a.set(title='Unevenness at equal volume',xlabel='Total units at gt = 2',ylabel='Sum of height differences / volume',xticks=[5,8,12,16,20],ylim=(0,1))
b.set(title='Mean volume over time',xlabel='Time in units of 1/g',ylabel='Total units',xticks=[0,.5,1,1.5,2],yticks=[4,8,12,16,20])
fig.legend(*a.get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,.93))
fig.text(.5,.96,'Four connected stacks   /   Reversible one-event moves',ha='center',fontsize=14,weight='bold')
fig.text(.5,.03,'The left panel conditions on volume. Large outcomes are rare. The equal-strength curves are analytic.',ha='center',fontsize=9)
with Path('comparison.png').open('xb') as f: fig.savefig(f,dpi=140,format='png')
