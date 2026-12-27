"""Independent mesh and simplex audit for the static product angle formula."""
from itertools import permutations,product,combinations
from collections import Counter,defaultdict
import numpy as np,csv
from math import pi,acos
from pathlib import Path
pts=np.array(list(product(range(3),repeat=3)))
c=2*pi-6*acos(1/3)
alpha=1/(8*pi)
def S(n0,n3):return 2*pi*n0+c*n3
def idx(x):return int(np.asarray(x)%3@[9,3,1])
def tet(*x):return tuple(sorted(x))
def make(active,flip=True):
    a=set(active)
    V=np.vstack((pts,pts+np.array([.41,.53,.61])))
    mesh=set();changes=[]
    for i,x in enumerate(pts):
        if i not in a:
            for p in permutations(np.eye(3,dtype=int)):
                mesh.add(tet(i,idx(x+p[0]),idx(x+p[0]+p[1]),idx(x+1)))
        else:
            for j in range(3):
                u,v=[np.eye(3,dtype=int)[k] for k in range(3) if k!=j]
                z=np.eye(3,dtype=int)[j]
                for side in [0,1]:
                    o=x+side*z
                    for e in (u,v):
                        mesh.add(tet(i+27,idx(o),idx(o+e),idx(o+u+v)))
                    if side and idx(o) in a and flip:
                        # Larger of the two remaining offset coordinates is along v.
                        changes.append((27+i,27+idx(o),(idx(o),idx(o+v),idx(o+u+v))))
    old=mesh.copy()
    for p,q,f in changes:
        mesh.remove(tet(p,*f));mesh.remove(tet(q,*f))
        for edge in combinations(f,2):
            t=tet(p,q,*edge);assert t not in mesh
            mesh.add(t)
    back=mesh.copy()
    for p,q,f in reversed(changes):
        for edge in combinations(f,2):back.remove(tet(p,q,*edge))
        back.add(tet(p,*f));back.add(tet(q,*f))
    assert back==old
    assert len(mesh)==162+6*len(a)+len(changes)
    return V,sorted(mesh),len(changes)
def checklinks(mesh):
    faces=defaultdict(list);edges=defaultdict(list);vertex=defaultdict(list)
    for j,t in enumerate(mesh):
        for f in combinations(t,3):faces[f].append(j)
        for e in combinations(t,2):edges[e].append(tuple(set(t)-set(e)))
        for x in t:vertex[x].append(tuple(sorted(set(t)-{x})))
    assert all(len(l)==2 for l in faces.values())
    def connected(ed,m):
        g=defaultdict(set)
        for i,j in ed:g[i].add(j);g[j].add(i)
        assert all(len(y)==m for y in g.values())
        todo=[next(iter(g))];seen=set()
        while todo:
            i=todo.pop()
            if i not in seen:seen.add(i);todo.extend(g[i]-seen)
        assert len(seen)==len(g)
    connected(faces.values(),4)
    for l in edges.values():connected(l,2)
    for F in vertex.values():
        ve={x for f in F for x in f};ed=Counter(e for f in F for e in combinations(f,2))
        assert len(ve)-len(ed)+len(F)==2 and set(ed.values())=={2}
    assert len(edges)==len(vertex)+len(mesh)
    return len(vertex)
def audit4(V,tets,regular):
    # Unique IDs at lower and upper level. Each spatial tetrahedron times I yields four 4-simplices.
    x=V[np.array(tets)]
    dv=x-x[:,0:1];dv-=3*np.rint(dv/3)
    assert abs(abs(np.linalg.det(dv[:,1:])).sum()/6-27)<1e-9
    if regular:
        dv=np.broadcast_to(np.vstack((np.zeros(3),np.linalg.cholesky(.5*(np.eye(3)+1)))),dv.shape)
    pos=[];lab=[]
    for k in range(4):
        ii=list(range(k+1))+list(range(k,4))
        ts=np.array([0]*(k+1)+[1]*(4-k))
        pos.append(np.concatenate((dv[:,ii],np.broadcast_to(ts[None,:,None],(len(x),5,1))),axis=2))
        lab.append(np.array(tets)[:,ii]+ts*100)
    pos=np.concatenate(pos);labels=np.concatenate(lab)
    d=pos[:,1:]-pos[:,:1];G=d@d.transpose(0,2,1)
    assert np.min(np.linalg.det(G))>1e-10
    M=np.vstack((-np.ones(4),np.eye(4)))
    N=M@np.linalg.inv(G)@M.T
    total=defaultdict(float);areas={}
    for i,j in combinations(range(5),2):
        beta=np.arccos(np.clip(-N[:,i,j]/np.sqrt(N[:,i,i]*N[:,j,j]),-1,1))
        h=sorted(set(range(5))-{i,j})
        a=pos[:,h[1:]]-pos[:,h[:1]]
        area=np.sqrt(np.linalg.det(a@a.transpose(0,2,1)))/2
        for key,val,theta in zip(map(tuple,np.sort(labels[:,h],axis=1)),area,beta):
            if key in areas:assert abs(areas[key]-val)<1e-9
            areas[key]=val;total[key]+=theta
    interior=[];boundary=[]
    for f,b in total.items():
        end=f[0]>=100 or f[2]<100
        (boundary if end else interior).append(areas[f]*((pi if end else 2*pi)-b))
    assert max(abs(np.array(boundary)))<1e-8
    if not regular:assert max(abs(np.array(interior)))<1e-8
    return sum(interior)+sum(boundary)
def main(w):
    for tag,a in [('zero',[]),('one',[0]),('far',[0,13]),('near',[0,1]),('mixed',[0,1,2,4,5,9,16,24]),('full',range(27))]:
        for flip in [False,True]:
            V,t,m=make(a,flip);n=checklinks(t)
            e=audit4(V,t,True);f=audit4(V,t,False);pred=S(n,len(t))
            assert abs(e-pred)<1.e-8 and abs(f)<1.e-8
            w.writerow([tag,flip,n,len(t),m,f,e,pred,e-pred])
            print(tag,flip,n,len(t),m,round(e,6),flush=True)
    rng=np.random.default_rng(726)
    for _ in range(36):
        a=set(np.flatnonzero(rng.random(27)<rng.random()))
        V,t,m=make(a);checklinks(t)
        i=int(rng.integers(27))
        V2,t2,m2=make(a^{i});checklinks(t2)
        assert t==make((a^{i})^{i})[1]
        assert abs(len(t2)-len(t))==6+abs(m-m2)
if __name__=='__main__':
    with open('prism.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('case flip n0 n3 contacts flat regular formula error'.split())
        main(w)
