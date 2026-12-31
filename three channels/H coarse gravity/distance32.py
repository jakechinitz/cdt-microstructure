"""Report extra spatial observables separately. Only reads saved files from production."""
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from point_union import *
from spatial import bfs
import sys,time
from pathlib import Path
def fw(x):
    v=np.asarray(x,float);v-=v.min()
    peak=v.argmax();lim=v[peak]/2
    total=0
    for s in [1,-1]:
        z=np.roll(v,-peak)[(np.arange(len(v))*s)%len(v)]
        i=np.where(z<lim)[0][0]
        total+=i-1+(z[i-1]-lim)/(z[i-1]-z[i])
    return float(total)
def readsettle(t,j):
    return json.loads((root/folders['32']/('block_%08d'%t)/'verified.json').read_bytes())['items'][j]['state']
def detrend(x):
    t=np.arange(12)
    return x-np.polyval(np.polyfit(t,x,2),t)
def freeze(j):
    w=[readsettle(t,j) for t in range(101000,150001,1000)]
    n=np.mean([x['nv'] for x in w],axis=0)
    q=np.argmax([np.roll(n,-i)[:8].sum() for i in range(40)])
    I=(q+np.arange(-2,10))%40
    m=np.log([x['O'] for x in w]).mean(0)
    s=1 if detrend(m[I])[2:10]@((-1.)**np.arange(8))>=0 else -1
    return I,s
def frame(size,t,j,I,s):
    a,v,r=new(size,t,j);timev=a[:,1][v];tt=timev[:,0]
    h=(timev==tt[:,None]).sum(1)
    lower=((timev==(tt[:,None]+1)%40).sum(1)==1)&(h==4)
    tip=(timev==(tt[:,None]-1)%40).sum(1)==4
    mask=lower|tip;layer=(tt[mask]-tip[mask])%40
    tetra=np.sort(v[mask][timev[mask]==layer[:,None]].reshape(-1,4),axis=1)
    assert (2*np.bincount(layer)).tolist()==r['V'] and v.max()<65536
    y=[]
    for i in I:
        u=tetra[layer==i].astype('i8');n=len(u);assert n>0
        keys=np.stack([(u[:,b]*65536+u[:,c])*65536+u[:,d] for b,c,d in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]],axis=1).ravel()
        ix=keys.argsort().reshape(-1,2)
        assert np.all(keys[ix[:,0]]==keys[ix[:,1]]) and np.all(np.diff(keys[ix[:,0]])>0)
        near=np.empty(keys.size,'i4');near[ix]=ix[:,::-1]//4
        origins=np.random.default_rng(t+1000000*i+j).choice(n,min(n,128),replace=False)
        y.append(float(bfs(near.reshape(-1,4),origins)[3]/n**(1/3)))
    parity=s*(-1.)**np.arange(8)
    return dict(t=t,values=y,D=float(detrend(np.log(y))[2:10]@parity/8),peak_D=float(detrend(np.log(np.array(r['O'])[I]))[2:10]@parity/8))
def write_out(size):
    final=size=='final'
    if final:
        path=next((root/folders[size]).parent.glob('score_*/results.json'))
        grades=json.loads(path.read_bytes())
    out={}
    for j in range(2):
        I,s=freeze(j)
        frames=[frame(size,t*1000,j,I,s) for t in ([110,130,150,170,190,200] if final else [160,170,180,190,200])]
        x=dict(arc=I[2:10].tolist(),sign=s,frames=frames,
            distance_pct=100*np.expm1(2*np.mean([r['D'] for r in frames])),
            peak_pct=100*np.expm1(2*np.mean([r['peak_D'] for r in frames])))
        name='web'+str(j+1)
        if final:
            grade=grades['branches'][name]
            x.update(grade_source=str(path),locked_pass=grade['passes'],L=grade['shape'].get('stutter',{}).get('L'),R=grade['gravity'].get('R'),excluded=grade['gravity'].get('excluded'),width=grade['shape'].get('est',{}).get('width'))
        else:x['fw_20k']=[np.mean([fw(readsettle(t,j)['nv']) for t in range(stop-19000,stop+1,1000)]) for stop in range(120000,200001,20000)]
        out[name]=x
        print(name,{k:v for k,v in x.items() if k!='frames'},flush=True)
    with open('distance32_'+size+'.json','x') as f:json.dump(out,f,indent=1)
if __name__=='__main__':
    write_out(sys.argv[1])
