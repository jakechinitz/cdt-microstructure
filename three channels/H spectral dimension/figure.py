from pathlib import Path
import os,psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
os.environ['OPENBLAS_NUM_THREADS']='1'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json,numpy as np
r=json.loads(Path('summary.json').read_text())
p=r['primary']; q=r['extra']
t=np.array(json.loads(Path('curves.jsonl').read_text().splitlines()[0])['times'])
x=np.sqrt(t[1:]*t[:-1])
colors=['#147A82','#194881','#D36124','#A23565']
ink='#172E42';gray='#526576'
fig=plt.figure(figsize=(11,5.25),facecolor='white')
def note(x,y,text,sz=10,c=ink,bold=False):
    fig.text(x,y,text,fontsize=sz,color=c,weight='bold' if bold else 'normal')
note(.06,.92,'Stuttering and calm histories peak at nearly the same dimension',16,ink,True)
note(.06,.86,'Archived 260k webs  /  80 layers  /  four late snapshots per history in each comparison',10,gray)
ax=fig.add_axes([.066,.22,.5,.52])
bx=fig.add_axes([.662,.22,.305,.52])
note(.065,.776,'Spectral dimension of spacetime',11,ink,True)
note(.662,.776,'Peak by history',11,ink,True)
for i,(c,line) in enumerate(zip(colors,p['curve'])):
    ax.plot(x,line,c=c,lw=2.15 if i<2 else 1.7,ls=['-','--',':','-.'][i],label='H'+str(i+1))
    y=3-i
    bx.plot([p['peaks'][i],q['peaks'][i]],[y,y],color=c,alpha=.6,lw=2)
    bx.scatter(q['peaks'][i],y,s=60,facecolors='white',edgecolors=c,linewidth=1.6,zorder=3)
    bx.scatter(p['peaks'][i],y,s=43,color=c,zorder=4)
    bx.text(3.606,y,'%.3f'%p['peaks'][i],va='center',ha='right',fontsize=9.5,color=c,weight='bold')
ax.set_xscale('log')
ax.set_xticks([10,30,100,300,1000,2000],['10','30','100','300','1,000','2,000'])
ax.set_ylim(1.5,4.1);ax.set_xlim(8,2400)
ax.set_xlabel('Diffusion steps',fontsize=10,color=gray)
ax.legend(loc='lower left',ncol=4,frameon=False,handlelength=1.7,columnspacing=1.1,fontsize=9)
bx.set_xlim(3.39,3.61);bx.set_ylim(-.5,3.5)
bx.set_xticks([3.40,3.45,3.50,3.55,3.60])
bx.set_yticks([3,2,1,0],['H1','H2','H3','H4'])
bx.axvline(p['mean_ctrl'],color='#B2C2CB',lw=1,ls='--',zorder=0)
bx.set_xlabel('Solid = primary     Open = repeat',fontsize=10,color=gray)
for a in [ax,bx]:
    a.grid(axis='y' if a==ax else 'x',color='#E6EDF2',lw=.8)
    a.set_axisbelow(True)
    a.tick_params(axis='both',which='both',colors=gray,labelsize=9,length=0,pad=6)
    for s in a.spines.values():s.set_visible(False)
note(.06,.061,'H1 and H2 were calm. H3 and H4 stuttered. The repeat used different snapshots and random probes from the same histories.',9.2,gray)
assert not Path('comparison.png').exists()
fig.savefig('comparison.png',dpi=155)
