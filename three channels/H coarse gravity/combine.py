from contrast import *
def records(f):return list(map(json.loads,open(f)))
def compare(x,par):
 x=np.asarray(x)
 y=np.log(x)@par/8
 return [float(np.expm1(2*a)*100) for a in y]
out={}
for n in names:
 rows=sorted([x for x in records('spatial.jsonl')+records('mid.jsonl') if x['name']==n],key=lambda r:r['t'])
 obs,I,k,sg=region(n)
 assert len(rows)==4
 par=sg*(-1.)**np.arange(k,k+8)
 x=np.array([q['arc'] for q in rows])[:,k:k+8,3]
 adj=np.array([q['contrast'] for q in rows])
 time=dual(n,[v for v in records('long.jsonl') if v['name']==n])
 assert len(time)==2
 y=np.array([[p['spread'] for p in sample['metrics'].values()]for sample in time])
 z=np.array([[p['contrast'] for p in sample['metrics'].values()]for sample in time])
 report=dict(layers=I[k:k+8],parity=par.tolist(),distance=x.tolist(),adj_pct=(100*np.expm1(2*adj.mean(0))).tolist(),
    by_time=(100*np.expm1(2*adj[:,3])).tolist(),undetrended_pct=compare(x,par),
    rms_steps=np.sqrt(y.mean(0)).tolist(),time_contrast=z.tolist(),time_percent=(100*np.expm1(2*z.mean(0))).tolist())
 if n.startswith('H'):
    spec=[q for q in records('spectrum.jsonl')if q['name']==n]
    assert len(spec)==4
    e=np.array([q['contrast']for q in spec])
    report.update(eigen_pct=(100*np.expm1(2*e.mean(0))).tolist(),eigen_each=(100*np.expm1(2*e[:,0])).tolist())
    h=read(n+'/read.json');w=h['diagnostics'];power=np.array([t['power'] for t in w])
    means=[sum(np.array(q['prof'])for q in map(json.loads,open(n+'/profile.jsonl')))/1000]
    report['between']=(1-power[1:].mean(0)/power[0]).tolist()
    report['L']=prior[n]['windows'][-1]['L']
 print(n,'distance raw',np.round(report['undetrended_pct'],1),'adj',np.round(report['by_time'],1),'eigen',np.round(report.get('eigen_each',[]),1),'mean',np.round(report.get('eigen_pct',[]),1))
 out[n]=report
with open('comparison.json','x')as f:json.dump(out,f,indent=1)
