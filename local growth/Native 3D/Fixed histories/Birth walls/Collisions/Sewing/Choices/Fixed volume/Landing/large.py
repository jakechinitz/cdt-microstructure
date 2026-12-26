from evaluate import *
from compact import History as Compact
def big(n):
    L=16+3*n
    w=Compact(n,L+4,[o]);t=w.ticks();nv=len(t)
    tt=np.array([t[k] for k in range(nv)],np.int32)
    V=np.frombuffer(w.P,dtype=np.int32).reshape(-1,5)
    V=V[tt[V[:,0]]<L];del w.P
    print(n,len(V),'pieces',flush=True)
    def key(v):return v[:,i].astype('int64')*nv+v[:,j]
    sub=np.array_split(V,1+len(V)//20000)
    ue=np.unique(np.concatenate([np.unique(key(v)) for v in sub]))
    pi=np.empty((len(V),10),np.int32);q=0
    for v in sub:
        pi[q:q+len(v)]=np.searchsorted(ue,key(v));q+=len(v)
    edges=np.stack([ue//nv,ue%nv],axis=1).astype('int32')
    T=tt[edges[:,1]]-tt[edges[:,0]]
    del ue,sub
    unit=[];issues=0
    for E in np.array_split(edges,1+len(edges)//320000):
        a,b,z=paths(w,E)
        assert all(len(set(map(radial,v)))==1 for x,y,v in z[0])
        issues+=len(z[0]);unit.append(a)
    unit=np.concatenate(unit);free=unit<0
    print(n,'edges',len(unit),'free',free.sum(),'issues',issues,flush=True)
    del w,t,edges;gc.collect()
    cnt=np.zeros(len(unit));m=cnt.copy()
    for p in np.array_split(pi,1+len(pi)//20000):
        np.add.at(cnt,p,1);np.add.at(m,p,j-i)
    m/=cnt
    g=dict(pi=pi,T=T,unit=unit,seed=m*(4-m)/3)
    s,loss,it=resolve(g)
    e,bad=check(g,s);assert not any(bad)
    print(n,'resolved',loss,it,e,flush=True)
    # Partition the hinge sum by its earliest tick. Keep all incidences in this bin.
    l=s+T*T/9
    order=tt[V[:,0]].argsort()
    V=V[order];pi=pi[order];ts=tt[V[:,0]]
    dmax=int(max(T));vals=[]
    # Sum each interior triangle once. Deduplicate within a tick bin.
    for lo in range(4,L,3):
        hi=min(lo+3,L);keys=[];area=[];wedge=[]
        x,y=np.searchsorted(ts,[lo-dmax,hi])
        for st in range(x,y,16000):
            ed=min(st+16000,y)
            v=V[st:ed];p=pi[st:ed];z=tt[v]
            vis=(z[:,np.array(tr)[:,0]]>=lo)&(z[:,np.array(tr)[:,0]]<hi)&(z[:,np.array(tr)[:,2]]<L)
            a,h=np.nonzero(vis)
            if not len(a):continue
            v3=v[a[:,None],np.array(tr)[h]].astype(np.int64)
            keys.append((v3[:,0]*nv+v3[:,1])*nv+v3[:,2])
            aa,bb,cc=l[p[a[:,None],TE[h]]].T
            area.append(np.sqrt(4*aa*bb-(aa+bb-cc)**2)/4)
            U=B@np.linalg.inv(gram(l[p]))@B.T
            r,q=opp[h].T
            wedge.append(np.arccos(np.clip(-U[a,r,q]/np.sqrt(U[a,r,r]*U[a,q,q]),-1,1)))
        if not keys:continue
        u,first,rev=np.unique(np.concatenate(keys),return_index=True,return_inverse=True)
        deficit=2*np.pi-np.bincount(rev.ravel(),np.concatenate(wedge))
        vals.append(float(np.sum(deficit*np.concatenate(area)[first])))
    total=math.fsum(vals)
    out=dict(n=n,raw=total,parts=vals,free=int(sum(free)),negative=int(sum(s<0)),mins=e.tolist(),loss=loss,iterations=it)
    print(n,'raw',total,flush=True)
    with (folder/datetime.now().strftime('big_'+str(n)+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(out,f)
if __name__=='__main__':
    for x in sys.argv[1:]:big(int(x));gc.collect()
