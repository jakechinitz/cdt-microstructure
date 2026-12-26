"""Measure point crowding and exact largest 2-edge separation on canonical outputs, with coherent weight."""
from fifth_reduce import earlier,root,here
from pathlib import Path
from numba import njit
import os,sys,numpy as np,gzip,struct,csv
where=(here/'../Native network independent review 2026-12-24/capacity/screen11').resolve()
os.chdir(where);sys.path.insert(0,str(where))
import generate as g
from fast import quick
from cage import M
os.chdir(here)
MM=np.array(M,dtype=np.int64)
@njit
def measure(zz):
    n=zz.shape[1]//4; out=np.zeros((len(zz),2),np.int64)
    for index in range(len(zz)):
        k=zz[index]
        # Canonical BFS numbering. The edge that first discovers b is the tree edge of b.
        pred=np.full(n,-1,np.int64);pred[0]=0
        chord=n
        paths=np.zeros(2*n+1,np.int64)
        bits=np.zeros(2*n+1,np.int64)
        vt=np.arange(10*n)
        for a in range(n):
            bits[a]=1<<a
            for r in range(4):
                z=k[4*a+r]
                b=z>>8
                if a>b:continue
                if pred[b]<0:pred[b]=a
                else:
                    val=1<<(chord-n);paths[chord]=val;paths[a]^=val;paths[b]^=val;chord+=1
                q=(z>>(6-2*r))&3
                assert k[4*b+q]>>8==a
                for i in range(4):
                    if i==r:continue
                    w=(z>>(6-2*i))&3
                    x=g.find(vt,10*a+i);y=g.find(vt,10*b+MM[q,w]);vt[x]=y
                    x=g.find(vt,10*a+MM[r,i]);y=g.find(vt,10*b+w);vt[x]=y
        assert chord==2*n+1
        pop=np.zeros(10*n,np.int64)
        for i in range(10*n):pop[g.find(vt,i)]+=1
        assert np.count_nonzero(pop)==n+10
        out[index,0]=pop.max()
        for b in range(n-1,0,-1):
            paths[pred[b]]^=paths[b];bits[pred[b]]|=bits[b]
        # Equal rows in a cycle basis characterize a 2-edge cut in a bridgeless graph.
        # The separating vertex set is the symmetric difference of tree subtrees.
        best=0
        for a in range(1,n):
            assert paths[a]!=0
            for b in range(a+1,chord):
                if paths[a]!=paths[b]:continue
                v=bits[a]^bits[b];s=0
                while v:v&=v-1;s+=1
                best=max(best,min(s,n-s))
        out[index,1]=best
    return out
def summary(n,m,w,writer):
    print('N',n,'webs',len(m),'means',np.average(m,axis=0,weights=w),'neck fraction',np.average(m[:,1]>0,weights=w),'point>=half',np.average(2*m[:,0]>=n,weights=w),flush=True)
    y=m[:,0]*100+m[:,1]
    for key in np.unique(y):
        mask=y==key
        writer.writerow([n,key//100,key%100,sum(mask),w[mask].sum()/w.sum()])
def check(zz,m):
    import networkx as nx
    for z,b in zip(zz,m):
        n=len(z)//4;G=nx.Graph()
        for a,t in enumerate(z):G.add_edge(a//4,t>>8)
        best=0
        for x,y in list(G.edges):
            G.remove_edge(x,y)
            for i,j in list(nx.bridges(G)):
                G.remove_edge(i,j);best=max(best,min(map(len,nx.connected_components(G))));G.add_edge(i,j)
            G.add_edge(x,y)
        assert best==b[1]
def main():
    F,A=earlier()
    d=np.load(where/'energy/active/base.npz')
    old=d['W']
    r=np.loadtxt(here/'native_edges.csv',skiprows=1,delimiter=',',dtype=int)
    start=r[(r[:,0]==1)&(r[:,1]==0),2][0]
    keys=np.unique(r[(r[:,0]==1)&(r[:,1]==start),2])
    w40=np.load(here/'native_40.npz')['W']
    s=g.seed;t=g.join(s,0)
    two=next(g.change(t,x) for x in g.swaps(t)[1] if x[0]>0 and x[0]<len(s)<=x[1] and g.base(g.change(t,x),-1,-1)[3]==50)
    h=np.ones(1,np.int64)
    with open(here/'fifth_space.csv','w',newline='') as f:
        writer=csv.writer(f);writer.writerow('N max_point largest_smaller_side shapes weight'.split())
        for i,reps in enumerate([[s],[two],old[keys-20],w40]):
            if i:h=F[i-1]@h
            zz=np.array([quick(a.astype(np.int64))[0] for a in reps])
            m=measure(zz)
            check(zz[:3],m[:3])
            for y,v in zip(reps,m):
                pts=g.base(y.astype(np.int64),-1,-1)[0]
                assert max(np.bincount([g.find(pts,j) for j in range(len(pts))]))==v[0]
            summary(10*(i+1),m,A[i]*h.astype(float)**2,writer)
        results=[];weights=[]
        for part in range(32):
            idx={};codes=[];mass=[];aut=[]
            with gzip.open(root/('%02d.gz'%part),'rb') as stream:data=stream.read()
            for i,a,u,k in struct.iter_unpack('<HHH400s',data):
                j=idx.setdefault(k,len(idx))
                if j==len(aut):codes.append(k);mass.append(0);aut.append(a)
                mass[j]+=int(h[i])*u
            zz=np.frombuffer(b''.join(codes),dtype='<i2').reshape(-1,200)
            m=measure(zz)
            if part==0:check(zz[:5],m[:5])
            results.append(m);weights.append(np.array(aut)*np.array(mass,dtype=float)**2)
            if part%8==7:print('space partitions',part+1,flush=True)
        summary(50,np.vstack(results),np.concatenate(weights),writer)
if __name__=='__main__':main()
