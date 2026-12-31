from pathlib import Path
import os,sys,psutil,json,numpy as np,hashlib,math,csv
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
root=Path('C:/cdt_phase_test')
sys.path.insert(0,str(root/'anchor_128k_2026-12-17/tools'))
import read_71_a4_revised as R
base=root/'large_volume_2026-12-08/runs'
def read(p):return json.loads(Path(p).read_bytes())
def select(rows,a,b):return [r for r in rows if a<r['since']<=b]
def desc(rows,a,b):
 x=select(rows,a,b)
 m=R.local(x,(a+b)//2)
 m.update(level=R.level(m),start=a,stop=b)
 return m
def vals(rows,I):
 x=np.stack([np.array(r['O'],float) for r in rows])
 def w(a):
    return np.mean(np.log(a[:,I]),axis=0)
 cols=dict(peak=x,rank2=np.stack([np.asarray(r['top3'])[:,1] for r in rows]),rank3=np.stack([np.asarray(r['top3'])[:,2] for r in rows]),volume=np.stack([r['prof'] for r in rows]),nv=np.stack([r['nv'] for r in rows]))
 cols['normalized']=x/cols['volume']
 k=np.arange(len(I))
 return {key:np.array(R.A3.windows(w(a)-np.polyval(np.polyfit(k,w(a),2),k))) for key,a in cols.items()}
def main():
 answer=dict(references=R.references(),runs={})
 print('Official:',answer['references'],flush=True)
 for name in ['C15','C40','C21','C27','M64','R64','H1','H2','H3','H4']:
    d=base/name;s0=int((d/'start_sweep.txt').read_text());cfg=read(d/'cfg.json')
    obs=[dict(r,since=r['sweep']-s0)for r in map(json.loads,open(d/'op2_log.jsonl')) if (r['sweep']-s0)%2500==0]
    audits=[r for r in map(json.loads,open(d/'log.jsonl')) if r.get('event')=='audit']
    assert all(q['ok'] for q in audits) and audits
    assert len(obs)==len(set(x['since'] for x in obs)) and all(abs(q['N41']/cfg['couplings']['target_N41']-1)<=.01 for q in obs)
    out=answer['runs'][name]=dict(audits=len(audits),since=obs[-1]['since'],source=cfg['input'],couplings=cfg['couplings'])
    if not name.startswith('H'):
        out['last']=desc(obs,100000,300000)
        print(name,out['last']['L'],out['last']['level'],flush=True);continue
    out['windows']=[desc(obs,a*1000,b*1000)for a,b in ((0,200),(100,300),(200,400),(300,500),(397.5,597.5))]
    out['blocks']=[desc(obs,a*1000,b*1000)for a,b in ((0,100),(100,200),(200,300),(300,400),(400,500),(500,597.5))]
    print(name,'L/p/arc',[(round(m['L'],3),m['p'],m['at'])for m in out['windows']],flush=True)
    out['ends']=[desc(obs,t-200000,t) for t in range(200000,597501,25000)]
    train=select(obs,100000,300000);test=select(obs,397500,597500)
    I=R.a.arcs(train)[0];m=R.A3.profile(train,I);w=np.array(R.A3.windows(m));k=int(np.abs(w).argmax());sg=int(np.sign(w[k]))
    out['fixed_arc']=I[k:k+8];out['sign']=sg
    out['arc']=I
    grid={x['since']:x for x in obs}
    k4=np.loadtxt(d/'k4.csv',delimiter=',',skiprows=1);k4[:,0]-=s0
    v=[];n32=[];pb=[]
    with open(d/'profile.jsonl','rb') as stream:
        for l in stream:
            r=json.loads(l);u=r['sw']-s0
            if u in grid:
                x=grid[u]
                assert sum(r['prof'])==x['N41']==r['n41'] and max(x['O'])==r['maxdeg']
                x['prof']=r['prof']
            if 397500<u<=597500:
                v.append(r['n41']-260000);n32.append(r['n32'])
                if len(v)%25000==0:
                    pb.append([float(np.mean(v[-25000:])),float(np.mean(n32[-25000:]))])
    assert len(v)==200000
    ks=k4[(k4[:,0]>397500)&(k4[:,0]<=597500),1]
    out['volume']=dict(k4=float(ks.mean()),k4sd=float(ks.std()),offset=float(np.mean(v)),sd=float(np.std(v)),n32=float(np.mean(n32)),blocks=pb)
    def on(rows):return {label:float(sg*q[k])for label,q in vals(rows,I).items()}
    out['early']=on(train);out['late']=on(test)
    out['half1']=on(test[:40]);out['half2']=on(test[40:])
    out['raw']=np.mean([np.array(x['O'])[I[k:k+8]] for x in test],axis=0).round().astype(int).tolist()
    out['series']=[[x['since'],on([x])['peak'],x['q']] for x in obs]
    out['parent_on_arc']=float(sg*R.A3.windows(R.A3.profile([read('memory.json')['runs'][name]['points']['0']],I))[k])
    out['old_q']=float(np.mean([r['q'] for r in test]))
    print('late',out['late'],'parent',out['parent_on_arc'],'raw',out['raw'],flush=True)
 with open('readings.json','x')as f:json.dump(answer,f,indent=1)
if __name__=='__main__':main()
