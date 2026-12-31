exec(open('/tmp/cut.py').read().split("if __name__=='__main__':")[0])
import itertools
rng=np.random.default_rng(11)
def one(N,c):
    n=len(N);W=(n*2**.5/12/(2*np.pi**2))**(1/3);out=[]
    for s in rng.integers(0,n,c):
        o,d=order(N,int(s));d=np.array(d);D=sum(1 for u in range(n) for w in N[u] if d[w]==d[u]-1)
        l=(np.pi/2*W)/d.mean();out.append((n*(2**.5/12)/l/(D*3**.5/4),(d**2).mean()/d.mean()**2,d.mean()/n**(1/3)))
    return np.mean(out,0)
def rep(lab,webs,top=4,c=6):
    a=[];sz=[]
    for t,q in webs:
        for tt,S in slices(t,q,top):
            N=graph(S)
            if N:a.append(one(N,c));sz.append(len(S))
    a=np.array(a);k=max(1,len(webs));b=a.reshape(k,-1,3).mean(1);print('%-26s %2d webs, slices ~%4d | u_A %.3f +- %.3f | shape %.3f (sphere 1.131) | mean steps / size^(1/3) %.3f'%(lab,len(webs),np.mean(sz),a[:,0].mean(),b[:,0].std(ddof=1)/k**.5 if k>1 else np.nan,a[:,1].mean(),a[:,2].mean()),flush=True);return a[:,0].mean()
def box(k):
    T=set()
    for ax in range(4):
        for side in(0,k):
            o=[i for i in range(4) if i!=ax]
            for p in itertools.product(range(k),repeat=3):
                for pm in itertools.permutations(range(3)):
                    v=[0]*4;v[ax]=side
                    for i,x in zip(o,p):v[i]=x
                    c=[tuple(v)]
                    for i in pm:v[o[i]]+=1;c.append(tuple(v))
                    T.add(tuple(sorted(c)))
    ids={x:i for i,x in enumerate(sorted({y for t in T for y in t}))};return [tuple(sorted(ids[y] for y in t)) for t in T]
for k in(2,3,4,5):
    N=graph(box(k));r=one(N,8);print('CONTROL box %d, %4d cells: u_A %.3f shape %.3f steps %.3f'%(k,len(N),*r),flush=True)
import sys
def npzs(d,files,blocks):return [from_npz(H+d+'/block_%08d/%s'%(b,files)) for b in blocks if os.path.exists(H+d+'/block_%08d/%s'%(b,files))]
B=range(110000,200001,10000);M='ordinary5_Fresh16kFrozen01/measurement';G='ordinary5_Grown32k01/measurement';C='exchange5_O50k01R1';E=range(5000,12701,900)
E=[e for e in range(4000,12701,100) if os.path.exists(H+C+'/block_%08d/1.npz'%e)][::11]
rep('r=5 16k web 1',npzs(M,'0.npz',B));rep('r=5 16k web 2',npzs(M,'1.npz',B));rep('r=5 32k web 1',npzs(G,'0.npz',B));rep('r=5 32k web 2',npzs(G,'1.npz',B))
rep('r=5 64k C40 start',npzs(C,'1.npz',E));rep('r=5 64k C15 start',npzs(C,'3.npz',E))
for r in('M64','R64'):
    F=sorted(os.listdir(L+r+'/snapshots'),key=lambda n:int(re.findall(r'\d+',n)[0]))[-20::4];w=[]
    for f in F:w.append(from_json(L+r+'/snapshots/'+f));gc.collect()
    rep('r=3 64k '+r,w);del w;gc.collect()
rep('r=3 32k A4, A6',[from_json(H+'large_volume_2026-12-08/inputs/'+f) if f.endswith('gz') else None for f in()] or [(lambda s:s)(x) for x in []]) if False else None
