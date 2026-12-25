import numpy as np,glob,itertools,sys
from collections import defaultdict
np.seterr(all='ignore')
def slices():
    z=np.load([x for x in glob.glob('/mnt/user-data/uploads/**/certified_birth.npz',recursive=True)][0]);L={}
    for (a,b),s in zip(z['edge_ids'],z['squared_lengths']): L[a,b]=L[b,a]=s
    S=np.sort(z['simplices'],1);fc=defaultdict(int)
    for i in range(5):
        for t in map(tuple,np.delete(S,i,1)): fc[t]+=1
    bd=[f for f,m in fc.items() if m==1];adj=defaultdict(list)
    for f in bd:
        for h in itertools.combinations(f,3): adj[h].append(f)
    seen=set();out=[]
    for f in bd:
        if f in seen: continue
        st=[f];seen.add(f);C=[]
        while st:
            x=st.pop();C.append(x)
            for h in itertools.combinations(x,3):
                for y in adj[h]:
                    if y not in seen: seen.add(y);st.append(y)
        out.append(C)
    return sorted(out,key=len),L
PR=list(itertools.combinations(range(4),2))
class W:
    def __init__(s,T):
        # reorder each tet as cell centre, face centre, point, point
        deg=defaultdict(int)
        for t in T:
            for v in t: deg[v]+=1
        nc=len(T)//24;cc=set()
        # colour: cell centre = vertex in exactly 24 tets whose tets share it in only 4 'face centre' groups; face centre in 12
        fcs={v for v in deg if deg[v]==12}
        for t in T:
            pass
        s.T0=T;nb=defaultdict(set)
        for t in T:
            for v in t: nb[v].update(t)
        # face centres neighbours: 2 cell centres + 6 points =8 others
        fcs={v for v in fcs if len(nb[v])-1==8};
        ccs={v for v in deg if deg[v]==24 and len([u for u in nb[v] if u in fcs])==4 and len(nb[v])-1==14}
        s.ok=(len(fcs),len(ccs),nc)
        R=[]
        for t in T:
            c=[v for v in t if v in ccs];f=[v for v in t if v in fcs];p=[v for v in t if v not in ccs and v not in fcs];assert len(c)==1 and len(f)==1,(t,c,f);R.append((c[0],f[0],p[0],p[1]))
        V=sorted({v for t in R for v in t});s.vi={v:i for i,v in enumerate(V)};s.names=V;T=np.array([[s.vi[v] for v in t] for t in R]);s.T=T;s.nv=len(V)
        E={};te=np.zeros((len(T),6),int)
        for k,t in enumerate(T):
            for j,(a,b) in enumerate(PR): te[k,j]=E.setdefault((min(t[a],t[b]),max(t[a],t[b])),len(E))
        s.E=np.array(list(E));s.te=te;s.ne=len(E);cs=sorted(set(T[:,0]));fs=sorted(set(T[:,1]));s.cell=np.array([cs.index(x) for x in T[:,0]]);s.face=np.array([fs.index(x) for x in T[:,1]]);s.nc=len(cs);s.nf=len(fs);s.cs=cs;s.fs=fs
        s.kind=np.array([0 if any(v in cs for v in e) else 1 if any(v in fs for v in e) else 2 for e in s.E])  # 0 touches cell centre, 1 face centre to point, 2 cage edge
        s.keys=[(V[a],V[b]) for a,b in s.E]
    def tet(s,q):  # q (...,nt,6) squared lengths in order 01 02 03 12 13 23 -> angles at the same edges, volume
        a,b,c,d,e,f=[q[...,i] for i in range(6)];g=np.empty(q.shape[:-1]+(3,3),q.dtype);g[...,0,0]=a;g[...,1,1]=b;g[...,2,2]=c;g[...,0,1]=g[...,1,0]=(a+b-d)/2;g[...,0,2]=g[...,2,0]=(a+c-e)/2;g[...,1,2]=g[...,2,1]=(b+c-f)/2
        det=g[...,0,0]*(g[...,1,1]*g[...,2,2]-g[...,1,2]**2)-g[...,0,1]*(g[...,0,1]*g[...,2,2]-g[...,1,2]*g[...,0,2])+g[...,0,2]*(g[...,0,1]*g[...,1,2]-g[...,1,1]*g[...,0,2])
        co=np.empty_like(g)
        for i in range(3):
            for j in range(3):
                i1,i2=(i+1)%3,(i+2)%3;j1,j2=(j+1)%3,(j+2)%3;co[...,i,j]=g[...,i1,j1]*g[...,i2,j2]-g[...,i1,j2]*g[...,i2,j1]
        m=np.empty(q.shape[:-1]+(4,4),q.dtype);m[...,1:,1:]=co;r=co.sum(-1);m[...,0,1:]=-r;m[...,1:,0]=-r;m[...,0,0]=r.sum(-1)
        th=np.empty_like(q);vol=np.sqrt(det)/6
        for j,(x,y) in enumerate(PR):
            k,l=[z for z in range(4) if z not in (x,y)]
            # tan form: sin part = 3/2 V |edge| scaled: use atan2 of (len*6V, -m_kl)
            th[...,j]=np.arctan(-m[...,k,l]/(np.sqrt(q[...,j])*vol*6)) ;th[...,j]=np.pi/2+np.arctan(m[...,k,l]/(np.sqrt(q[...,j])*vol*6))
        return th,vol,det
    def ev(s,x,jac=True):  # x log squared lengths
        q=np.exp(x);Q=q[s.te];th,vol,det=s.tet(Q);l=np.sqrt(q);d=1-np.bincount(s.te.ravel(),th.ravel(),s.ne)/2/np.pi
        R=np.zeros(s.nv);np.add.at(R,s.E[:,0],l*d/2);np.add.at(R,s.E[:,1],l*d/2)
        v=np.bincount(s.cell,vol,s.nc);tri=Q[:,[3,4,5]];A16=lambda t:2*(t[...,0]*t[...,1]+t[...,0]*t[...,2]+t[...,1]*t[...,2])-(t**2).sum(-1);ar=np.sqrt(A16(tri))/4;A=np.bincount(s.face,ar,s.nf)/2
        out=dict(q=q,d=d,l=l,R=R,v=v,A=A,det=det,good=bool((det>0).all() and (Q[:,0]*Q[:,1]-((Q[:,0]+Q[:,1]-Q[:,3])/2)**2>0).all() and np.isfinite(d).all() and np.isfinite(A).all()))
        if jac and out['good']:
            h=1e-30;Dth=np.zeros((len(Q),6,6));Dv=np.zeros((len(Q),6));DA=np.zeros((len(Q),6))
            for k in range(6):
                P=Q.astype(complex).copy();P[:,k]*=1+1j*h;t2,v2,_=s.tet(P);Dth[:,:,k]=t2.imag/h;Dv[:,k]=v2.imag/h;DA[:,k]=(np.sqrt(A16(P[:,[3,4,5]]))/4).imag/h
            D=np.zeros((s.ne,s.ne))
            for j in range(6):
                for k in range(6): np.add.at(D,(s.te[:,j],s.te[:,k]),-Dth[:,j,k]/2/np.pi)
            G=l[:,None]*D/2;G[np.arange(s.ne),np.arange(s.ne)]+=l*d/4
            JR=np.zeros((s.nv,s.ne));np.add.at(JR,s.E[:,0],G);np.add.at(JR,s.E[:,1],G);Jv=np.zeros((s.nc,s.ne));JA=np.zeros((s.nf,s.ne))
            for k in range(6): np.add.at(Jv,(s.cell,s.te[:,k]),Dv[:,k]);np.add.at(JA,(s.face,s.te[:,k]),DA[:,k]/2)
            out.update(JR=JR,Jv=Jv,JA=JA,JD=D)
        return out
if __name__=='__main__':
    sl,L=slices()
    for C in sl:
        w=W(C);print('tets',len(C),'check',w.ok,'vertices',w.nv,'edges',w.ne)
        x=np.log(np.array([L[k] for k in w.keys]));o=w.ev(x);V0=8/3/3**.5;print(' GPT flat: max bend %.1e, vertex %.1e, volumes %.3f to %.3f cells, faces %.3f to %.3f'%(abs(o['d']).max(),abs(o['R']).max(),o['v'].min()/V0,o['v'].max()/V0,o['A'].min()/6**.5,o['A'].max()/6**.5))
        rng=np.random.default_rng(0);y=x+.001*rng.normal(size=len(x));o=w.ev(y);dx=rng.normal(size=len(x));e=1e-6;p=w.ev(y+e*dx,False);m=w.ev(y-e*dx,False)
        for a,b in (('R','JR'),('v','Jv'),('A','JA')): print('  derivative check',a,'%.1e'%abs((p[a]-m[a])/2/e-o[b]@dx).max())
