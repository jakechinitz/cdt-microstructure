from pathlib import Path
import sys, json, hashlib, math
import numpy as np
home=Path('02 Research/Boundary growth 2026-12-25/R5 200k')
e=home/'Exchange/Fresh16k'
sys.path.insert(0,str(e.resolve()))
from read_pair16_v2 import fw,estimate,rule,half
from clearance import span
def read(p):return json.loads(p.read_bytes())
b=Path('C:/cdt_phase_test/exchange5_Ofresh200k01')
p=b/'block_00050250'
z=read(p/'verified.json')
assert read(b/'end.json')==dict(complete=True,epoch=50250,measured=200000)
assert all(hashlib.sha256((p/v['file']).read_bytes()).hexdigest()==v['sha256'] for v in z['items'])
d=read(b/'design.json')
assert d['walker_ids']==[0,2] and d['lams']==[0,0]
rows={key:[] for key in ['fresh8171','fresh3299']}
with (b/'exchange.jsonl').open() as f:
 for i,l in enumerate(f,1):
  q=json.loads(l);s=q['sweeps']
  assert s==50000+i*4 and [x['id'] for x in q['slots']]==[0,2] and not q['swaps']
  if s>100000 and s%200==0:
   for key,x in zip(rows,q['slots']):
    assert len(x['V'])==80 and x['N41']==sum(x['V']) and sum(x['nv'])==x['N0']
    rows[key].append(dict(since=s,**x))
assert s==200000 and q['slots']==[v['state'] for v in z['items']]
for key in ['C40','C40B']:
 rows[key]=[v for v in map(json.loads,(home/(key+'_metrics.jsonl')).read_bytes().splitlines()) if v['since']>100000]
out={}
for key,w in rows.items():
 assert [x['since'] for x in w]==list(range(100200,200001,200))
 m=dict(width=[fw(x['nv']) for x in w],layer=[max(x['nv'])/x['N0'] for x in w],point=[max(x['O'])/x['N4'] for x in w])
 out[key]=o=dict(est={k:estimate(v) for k,v in m.items()})
 try:
  l=rule.local(w,150000)
  o['stutter']={k:l[k] for k in ('L','U','U2','veto','p','at','last')}
 except ValueError as ex:o['stutter']=str(ex)
 if key.startswith('fresh'):
  a=np.array([x['V'] for x in w]);a=a/a.sum(1)[:,None]
  c=sum(np.roll(a,i,1) for i in range(20)).max(1)
  o['quarter_by_20k']=c.reshape(5,100).mean(1).tolist()
  o['width_by_20k']=np.array(m['width']).reshape(5,100).mean(1).tolist()
  o['end_quarter']=float(c[-1])
  o['late_profile']=np.round(a[-50:].reshape(50,20,4).sum(2).mean(0)*100,2).tolist()
  o['thin8']=np.mean([80-span(x['V'],.05)>=8 for x in w])
 print(key,o)
for key in ('fresh8171','fresh3299'):
 for other in ('C40','C40B'):
  print(key,other,[round(abs(a-b)/math.hypot(x,y),2) for (a,x),(b,y) in zip(out[key]['est'].values(),out[other]['est'].values())])

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
outdir=Path(__file__).resolve().parent
parent={}
for n in ('ordinary5_Fresh16kFrozen01','ordinary5_Grown32k01'):
 pair=[[],[]]
 with (b.parent/n/'measurement/profiles.jsonl').open() as fp:
  for i,line in enumerate(fp,1):
   if i%50 or i<=25000:continue
   x=json.loads(line);assert x['sweeps']==4*i
   for j in (0,1):pair[j].append(x['slots'][j])
 for key,t in zip(['fresh16171','fresh16399'],pair):
  assert len(t)==500
  if '16k' in n:parent[key]=estimate([fw(x['nv']) for x in t])
  else:rows[key]=t
z=read(outdir/'addenda_2_and_3.json')
for k in parent:
 v=z['shape'][k]['est']['width'][0]
 print(k, parent[k],v,v/parent[k][0])
with (outdir/'fresh_pair_readout.json').open('x') as f:
 json.dump(dict(fresh64_and_controls=out,parents16=parent,descriptive_width_ratios={k:z['shape'][k]['est']['width'][0]/parent[k][0] for k in parent}),f,indent=2,default=lambda x:x.item())
fig,axs=plt.subplots(2,2,figsize=(11.5,6.9))
fig.subplots_adjust(left=.09,right=.97,bottom=.18,top=.81,wspace=.17,hspace=.5)
cmap=LinearSegmentedColormap.from_list('vol',['#f2f5fa','#accfe2','#407fa7','#124968','#072330'])
for ax,k,name in zip(axs.flat,['fresh16171','fresh16399','fresh8171','fresh3299'],['32k   /   Web 1','32k   /   Web 2','64k   /   Fresh 1','64k   /   Fresh 2']):
 v=np.array([x['V'] for x in rows[k]],float)
 v=v/v.mean(axis=1)[:,None]
 K=v.shape[1]
 q=ax.imshow(v.reshape(100,5,K).mean(1),extent=(-.5,K-.5,200,100),vmin=0,vmax=5,aspect='auto',interpolation='nearest',cmap=cmap)
 ax.set_yticks([100,125,150,175,200],labels=['100k','125k','150k','175k','200k'])
 ax.set_xticks([0,K//4,K//2,3*K//4,K-1])
 ax.tick_params(labelsize=9,colors='#364e60',length=0,pad=5)
 for spine in ax.spines.values():spine.set_visible(False)
 ax.set_title(name,loc='left',fontsize=13,fontweight='bold',color='#102f46',pad=9)
 ax.set_title(k,loc='right',fontsize=10,color='#42627b',pad=9)
fig.text(.09,.93,'Where volume gathered over the final 100,000 sweeps',fontsize=18,fontweight='bold',color='#102f46')
fig.text(.09,.88,'Read downward as sampling progresses. Each row averages 1,000 sweeps. Layers wrap from right to left.',fontsize=10,color='#364e60')
fig.text(.024,.50,'Measured sweeps',rotation=90,ha='center',va='center',fontsize=11,color='#364e60')
fig.text(.53,.116,'Layer index in the original ring',ha='center',fontsize=10,color='#364e60')
cax=fig.add_axes([.39,.045,.40,.021]);bar=fig.colorbar(q,cax=cax,orientation='horizontal',ticks=[0,1,2,3,4,5])
bar.ax.set_xticklabels(['0','1x','2x','3x','4x','5x+']);bar.outline.set_visible(False);bar.ax.tick_params(labelsize=9,length=0,colors='#364e60')
fig.text(.37,.049,'Volume relative to layer average',ha='right',fontsize=10,color='#364e60')
with (outdir/'four_histories.png').open('xb') as f:fig.savefig(f,dpi=145,format='png')
