"""Render the latest completed anisotropic run from the saved samples."""
from pathlib import Path
import json
from datetime import datetime
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
import numpy as np
base=Path(__file__).resolve().parent
fn=sorted(base.glob('shear_*/check_150.json'))[-1]
d=json.loads(fn.read_text())
r=d['rows']
def v(key):return np.array([x[key] for x in r])
t=v('t')
ink='#142f44'
teal='#007a77'
orange='#b74622'
p.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink})
fig,ax=p.subplots(1,2,figsize=(12,5.5))
fig.subplots_adjust(left=.07,right=.973,top=.71,bottom=.23,wspace=.24)
fig.text(.035,.9,'One direction starts in contraction',fontsize=21,weight='bold')
fig.text(.035,.824,'Classical 3D gravity   /   positive vacuum   /   periodic diamond grid   /   evolving metric with initial shear and waves',fontsize=11)
for a in ax:
    a.spines[:].set_visible(False)
    a.set_axisbelow(True)
    a.grid(axis='y',color='#d8e2e7')
    a.set_xlim(0,1.51)
    a.set_xticks([0,.3,.6,.9,1.2,1.5])
    a.tick_params(length=0,pad=6,which='both')
    a.set_xlabel('Simulation time',labelpad=9)
a,b=ax
a.set_title('Local expansion rates  /  de Sitter rate',loc='left',fontsize=12,weight='bold',pad=12)
a.fill_between(t,v('smallest'),v('largest'),color='#d9eeea')
for k in ['smallest','largest']:a.plot(t,v(k),color=teal,lw=2)
a.plot(t,v('mean_rate'),color=ink,lw=2,label='Volume-weighted mean')
a.axhline(0,color=ink,lw=1)
a.text(.34,1.91,'Directional range',color=teal,weight='bold')
a.legend(loc='upper right',frameon=False,fontsize=10)
a.set_ylim(-.36,3.1)
a.annotate(f"{v('smallest')[0]:.3f}",xy=(0,v('smallest')[0]),xytext=(.12,-.28),color=orange,weight='bold',arrowprops=dict(arrowstyle='->',color=orange))
b.set_title('Curvature deviation from de Sitter  /  %',loc='left',fontsize=12,weight='bold',pad=12)
for key,col,label in [('curvature_peak',orange,'Worst point'),('curvature_rms',ink,'Volume RMS')]:
    b.semilogy(t,100*v(key),lw=2.3,color=col,label=label)
    b.scatter([1.05,1.5],100*v(key)[[21,-1]],color=col,clip_on=False,zorder=6,s=25)
b.set_yticks([1,2,5,10,20,50,100,200],labels=['1','2','5','10','20','50','100','200'])
b.set_ylim(1,260)
b.axvline(1.05,ls='--',lw=1,color=ink)
b.text(1.08,25,'First check\nat 1.05',fontsize=10)
b.legend(loc='upper right',frameon=False,fontsize=10)
fig.text(.035,.046,f"{int(v('sites')[0]):,} to {int(v('sites')[-1]):,} numerical sites   /   {len(d['moves'])} global refinements   /   final directional range {v('smallest')[-1]:.3f} to {v('largest')[-1]:.3f}   /   final peak deviation {100*v('curvature_peak')[-1]:.2f}%",fontsize=10,color=teal,weight='bold')
path=base/datetime.now().strftime('turnaround_%Y%m%d_%H%M%S.png')
fig.savefig(path,dpi=140)
print(fn.parent.name,path.name)
