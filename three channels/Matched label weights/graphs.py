import psutil,sys,os,time,itertools as it,json,math,hashlib
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'H coarse gravity'))
import point_union as pu
from numba import njit
import numpy as np,networkx as nx
def patterns():
    gl=[g for g in nx.graph_atlas_g() if 3<=len(g)<=7 and g.size()<=8 and min(dict(g.degree()).values())>=2 and max(dict(g.degree()).values())<=4 and nx.is_connected(g)]
    return sorted(gl+[nx.cycle_graph(8)],key=lambda g:(g.size(),-len(g),nx.to_graph6_bytes(g)))
def spec(g):
    # Fix a root in the smallest automorphism orbit. Use the smallest image in that orbit.
    aut=list(nx.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
    orb=lambda i:{a[i] for a in aut}
    root=min(g,key=lambda i:(len(orb(i)),-g.degree(i)))
    order=[root]
    while len(order)<len(g):
        order.append(max(set(g)-set(order),key=lambda x:(sum(g.has_edge(x,y) for y in order),g.degree(x),-x)))
    prev=np.full((len(g),5),-1,np.int32)
    for j,v in enumerate(order):
        prev[j,4]=int(v in orb(root))
        adj=[i for i,u in enumerate(order[:j]) if g.has_edge(v,u)]
        prev[j,:len(adj)]=adj[::-1]
    return prev,len(aut)//len(orb(root))
@njit
def count(A,labels,nlayers,prev,f):
    hits=np.zeros(nlayers,np.int64)
    path=np.empty(10,np.int32);nxt=np.zeros(10,np.int32)
    used=np.zeros(len(A),np.bool_)
    n=len(prev)
    for root in range(len(A)):
        path[0]=root;used[root]=1
        j=1; nxt[j]=0
        while j:
            if nxt[j]==4:
                j-=1;used[path[j]]=0;continue
            v=A[path[prev[j,0]],nxt[j]];nxt[j]+=1
            if (prev[j,4] and v<root) or used[v]:continue
            ok=True
            for h in range(1,4):
                idx=prev[j,h]
                if idx<0:break
                u=path[idx]
                if u!=A[v,0] and u!=A[v,1] and u!=A[v,2] and u!=A[v,3]:
                    ok=False;break
            if not ok:continue
            if j==n-1:hits[labels[root]]+=1
            else:
                path[j]=v;used[v]=1;j+=1;nxt[j]=0
    assert (hits%f==0).all()
    return hits//f
def dual(tet):
    assert tet.max()<2**21
    tri=tet[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3).astype('int64')
    k=(tri[:,0]<<42)+(tri[:,1]<<21)+tri[:,2]
    ids=k.argsort();kv=k[ids]
    assert (kv[::2]==kv[1::2]).all() and (np.diff(kv[::2])>0).all()
    A=np.empty(len(ids),np.int32);A[ids]=ids.reshape(-1,2)[:,::-1].ravel()//4
    A=A.reshape(-1,4)
    assert (np.diff(np.sort(A,1))>0).all()
    return A
def extract(a,v,r):
    t=a[:,1];K=len(r['nv']);clock=t[v]
    start=(clock[:,0]-(((clock-clock[:,:1])%K)==K-1).any(1))%K
    low=(clock==start[:,None]);n=low.sum(1)
    assert (low|(clock==(start[:,None]+1)%K)).all()
    tet=np.sort(v[low&(n==4)[:,None]].reshape(-1,4),axis=1)
    L=start[n==4];cnt=np.bincount(L,minlength=K)
    assert cnt.min()>0 and 2*cnt.sum()==r['N41'] and (L==t[tet[:,0]]).all()
    assert (np.bincount(tet.ravel())==np.bincount(v[(~low)&(n==1)[:,None]])).all()
    P=np.zeros(K,np.int64);D=P.copy()
    np.maximum.at(P,t,np.bincount(v.ravel()));np.maximum.at(D,t,np.bincount(tet.ravel()))
    assert P.tolist()==r['O'] and np.bincount(t).tolist()==r['nv']
    return tet,L,np.stack([cnt,r['nv'],P,D],1)
def frames(name):
    if name.startswith('H'):
        home=pu.d.base/name
        s=int((home/'start_sweep.txt').read_text())
        rows={x['sweep']-s:x for x in map(json.loads,open(home/'op2_log.jsonl'))}
        for t in range(400000,590001,10000):
            f=home/'snapshots'/('state_%d.json.gz'%(t+s))
            if f.exists():yield t,pu.old(f,rows[t])
    else:
        size,j=name.split('_')
        for t in (range(101000,180001,1000) if size=='32' else range(105000,200001,5000)):
            yield t,pu.new('final' if size=='32' else '16',t,int(j)-1)
def run(names):
    pats=patterns();sp=list(map(spec,pats))
    print([nx.to_graph6_bytes(g,header=False).decode().strip() for g in pats],flush=True)
    start=time.time()
    for name in names:
        with open(name+'.jsonl','x') as out:
            for t,web in frames(name):
                tet,L,meta=extract(*web)
                A=dual(tet)
                counts=np.stack([count(A,L,len(meta),*s) for s in sp],1)
                print(json.dumps(dict(web=name,t=t,meta=meta.tolist(),counts=counts.tolist())),file=out,flush=True)
                print(name,t,round(time.time()-start,2),flush=True)
if __name__=='__main__':run(sys.argv[1:])
