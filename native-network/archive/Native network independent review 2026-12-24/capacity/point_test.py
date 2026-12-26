"""Independent local point and path checks. python -B point_test.py
Only saved input webs and finite algebra. No Monte Carlo runs.
"""
from size_kernel import flat,insert,saved,remove,base,analyse,quotient,F,Q,bond,beta
from transition import describe
from geometry import pocket
from collections import Counter,defaultdict
from itertools import combinations
import tarfile
import numpy as np
assert __debug__

def point(w):
    V,E,G,ports=quotient(w)
    n=len(w)//2
    T=Counter(V((c,x)) for c in range(n) for x in range(4))
    allslots=Counter(V((c,x)) for c in range(n) for x in range(10))
    hinges=Counter(E(e) for e in G)
    stars=defaultdict(set)
    for (c,seg) in G:
        for x in seg: stars[V((c,x))].add(E((c,seg)))
    assert all(len({V((c,x)) for x in range(10)})==10 for c in range(n))
    assert T.keys()==allslots.keys()==stars.keys()
    q={}
    for v,t in T.items():
        ll=[hinges[e] for e in stars[v]]
        assert t%2==0 and allslots[v]*2==5*t
        assert len(ll)==2+t//2 and sum(ll)==6*t
        q[v]=2-t//2
        assert 6*q[v]==sum(6-k for k in ll)
    assert sum(q.values())==2*(len(hinges)-2*n)
    fv=[frozenset(V((a,x)) for x in F[r]) for a,r,b,s,u in w]
    assert all(len(z)==6 for z in fv)
    assert Counter(v for face in fv for v in face)==Counter({v:3*t for v,t in T.items()})
    zero=Counter(tuple(sorted(hinges[e] for e in stars[v])) for v in q if q[v]==0)
    return V,q,fv,zero

def direct(w,face,stats):
    V,q,fv,_=stats
    i=w.index(face)
    y=insert(w,face)
    assert set(remove(y,len(w)//2))==set(w)
    W,u,fy,zz=point(y)
    # Verify survival of every old equivalence class, not just representatives.
    lift={v:W(v) for v in q}
    assert len(set(lift.values()))==len(q)
    assert all(W((c,x))==lift[V((c,x))] for c in range(len(w)//2) for x in range(10))
    assert all(u[lift[v]]-q[v]==-(v in fv[i]) for v in q)
    assert Counter(u[v] for v in u.keys()-set(lift.values()))=={1:14}
    return y,(W,u,fy,zz)

def sections(w):
    # Delete one edge at a time and find every bridge by a DFS.
    # A 10-cell last insertion has exactly two bonds to its complement.
    adj=defaultdict(list)
    for k,(a,_,b,_,_) in enumerate(w):adj[a].append((b,k));adj[b].append((a,k))
    result=set()
    for cut in range(len(w)):
        time={};lo={}
        def dfs(x,parent):
            time[x]=lo[x]=len(time)
            s={x}
            for z,k in adj[x]:
                if k in (cut,parent):continue
                if z in time:lo[x]=min(lo[x],time[z])
                else:
                    t=dfs(z,k)
                    s.update(t)
                    lo[x]=min(lo[x],lo[z])
                    if lo[z]>time[x]:
                        result.add(frozenset(t if len(t)<=len(adj)//2 else adj.keys()-t))
            return s
        assert len(dfs(0,-1))==len(adj)
    return result

def hosts():
    p=pocket()
    _,q,_,_=point(p)
    assert Counter(q.values())=={1:20}
    print('sphere q',Counter(q.values()))
    for key in ('flat54','a5','a8','g1'):
        w=flat(3) if key=='flat54' else saved(key)
        stats=point(w)
        V,q,faces,zero=stats
        print(key,'points',len(q),'sum q',sum(q.values()),'range',min(q.values()),max(q.values()),
              'neutral points',sum(zero.values()),'neutral with non-flat hinges',sum(zero.values())-zero[(6,6,6,6)],'top patterns',zero.most_common(4))
        pairs=defaultdict(list)
        for i,(a,_,b,_,_) in enumerate(w):pairs[a].append(i);pairs[b].append(i)
        candidates={tuple(sorted(z)) for sites in pairs.values() for z in combinations(sites,2)}
        assert len(candidates)==6*len(w)//2
        print('old-face incidence pairs by overlap, using exact insertion law',Counter(len(faces[i]&faces[j]) for i,j in candidates))
        # Rebuild two touching moves explicitly. Probe the most populated point.
        v=min(q,key=q.get)
        i,j=next((i,j) for i,j in sorted(candidates) if v in faces[i]&faces[j])
        a,sa=direct(w,w[i],stats)
        b,sb=direct(w,w[j],stats)
        ab,sab=direct(a,w[j],sa)
        ba,sba=direct(b,w[i],sb)
        assert all(sab[1][sab[0](r)]==sba[1][sba[0](r)]==q[r]-int(r in faces[i])-int(r in faces[j]) for r in q)
        print('direct checks for both orders passed at faces',i,j,flush=True)

def nested():
    w=flat(3)
    y,sy=direct(w,w[0],point(w))
    seam=sy[2][-1]
    cuts=Counter()
    example=None
    for i,edge in enumerate(y):
        if min(edge[0],edge[2])<54:continue
        z,sz=direct(y,edge,sy)
        a=sections(z)
        last=[s for s in a if len(s)==10]
        assert last==[frozenset(range(64,74))]
        assert all(len(s) in (10,20) for s in a)
        v,h,links,badf,badc=analyse(z)
        assert v==82 and links=={4:v} and not (badf or badc)
        k=len(sy[2][i]&seam)
        cuts[k]+=1
        if k==0 and example is None:example=describe(edge),sorted(map(len,a))
    print('19 interior second faces, overlap with original seam -> unique last block',cuts)
    print('zero overlap example second face and cut sizes',example)
    # Unit total magnitudes on either hop, distributed across each six-point seam.
    L=np.array([[1.,-1.,0.],[-1.,1.,0.],[0.,0.,0.]])
    M=np.array([[0.,0.,0.],[0.,1.,-1.],[0.,-1.,1.]])
    # Pick one point of the first seam and one on the disjoint inner face.
    A=-L/6-beta*np.diag([0,-.5,-.5])
    B=-M/6-beta*np.diag([0,.5,0])
    c=A@B-B@A
    print('old/created point nested commutator 0,2',c[0,2])
    assert np.isclose(c[0,2],1/36)
    # Independent original faces, including seam overlap by linearity.
    n=np.diag([0.,1.]);l=L[:2,:2]
    A=np.kron(-l/6+beta*n/2,np.eye(2))
    B=np.kron(np.eye(2),-l/6+beta*n/2)
    assert np.allclose(A@B,B@A)
    birth=np.kron(-beta*n/2,np.eye(2))
    print('original-face bracket',abs(A@B-B@A).max(),'new bare point vs old bracket',abs(A@birth-birth@A).max())
    assert np.isclose(abs(A@birth-birth@A).max(),beta/12)
    print('single original point block eigenvalues',np.linalg.eigvalsh(-l/6+beta*n/2))

def archives():
    with tarfile.open(base/'exact small webs/web_lists.tgz') as f:
        for label in ['2x2x2','2x2x3','2x3x3','3x3x3','4x4x4']:
            content=f.extractfile('p'+label).read().splitlines()
            n=int(content[0])
            w=[bond(a,r,b+n,tuple(g)) for a,r,b,*g in (map(int,z.split()) for z in content[1:])]
            _,q,_,_=point(w)
            assert Counter(q.values())=={0:2*n-10-6,-1:6,1:14}
            lines=f.extractfile('g'+label).readlines()
            if not lines[-1].endswith(b'\n'):
                print(label,'ignoring truncated last row',len(lines[-1]))
                lines=lines[:-1]
            assert all(line.endswith(b'\n') for line in lines)
            R=[list(map(bytes.decode,line.split())) for line in lines]
            adj=[{int(k):int(m) for k,m in (x.split(':') for x in z[5:])} for z in R]
            hubs=Counter(int(z[3]) for z in R)
            assert int(R[0][3])==5*(2-min(q.values()))
            assert all(h%5==0 and h>=15 for h in hubs)
            outside=set()
            for i,z in enumerate(R):
                assert i==int(z[0]) and int(z[4])==sum(adj[i].values())
                for j,m in adj[i].items():
                    if j<len(R):assert m*int(R[j][2])==adj[j][i]*int(z[2])
                    else:outside.add(j)
            seen={0}; queue=[0]
            for i in queue:
                for j in adj[i]:
                    if j<len(R) and j not in seen:queue.append(j);seen.add(j)
            assert len(seen)==len(R)
            print(label,'classes',len(R),'outside ids',len(outside),'largest point size counts',dict(sorted(hubs.items())),
                  'all have some q<=-1',min(hubs)>=15,'minimum degree',min(int(z[4]) for z in R))

if __name__=='__main__':
    archives()
    nested()
    hosts()
