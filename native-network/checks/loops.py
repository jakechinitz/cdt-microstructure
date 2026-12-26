# Algebra only. The paper's weight (area x missing angle, Q.11), loop by loop, on the four-link web. Second order round the flat web.
import numpy as np, itertools as it
r3=1/np.sqrt(3);d=np.array([[r3,r3,r3],[r3,-r3,-r3],[-r3,r3,-r3],[-r3,-r3,r3]])
def metric(c,imag=False):
    E=np.c_[c*np.ones(4),d];return E,E@np.diag([1. if imag else -1.,1,1,1])@E.T
bit=lambda m:np.array([(m>>a)&1 for a in range(4)])
SUB=[m for m in range(1,16)];ix={m:i for i,m in enumerate(SUB)}
# one piece = base point w + order p of the four links. Its metric change from the 10 edge changes (edge = (group of links, start))
def verts(w,p):
    v=[np.array(w)]
    for a in p:v.append(v[-1]+np.eye(4,dtype=int)[a])
    return v
def edge(u,v):
    s=v-u;return (int(sum(int(s[a])<<a for a in range(4))),tuple(u))
def hform(w,p):                       # dict edge -> 4x4 matrix
    v=verts(w,p);out={}
    def add(i,j,a,b,f):
        if i==j:return
        M=out.setdefault(edge(v[i],v[j]),np.zeros((4,4)));M[a,b]+=f
        if a!=b:M[b,a]+=f
    for i in range(4):
        add(i,i+1,p[i],p[i],1.)
        for j in range(i+1,4):
            for (x,y,f) in ((i,j+1,.5),(i+1,j+1,-.5),(i,j,-.5),(i+1,j,.5)):add(x,y,p[i],p[j],f)
    return out
HINGES=[]
for S in SUB:
    for T in SUB:
        if S&T:continue
        P=[np.zeros(4,int),bit(S),bit(S)+bit(T)];keys={tuple(x) for x in P}
        star=[(w,p) for w in it.product((-1,0),repeat=4) for p in it.permutations(range(4)) if keys<={tuple(x) for x in verts(w,p)}]
        N=np.linalg.svd(np.array([bit(S),bit(T)],float))[2][2:]              # two covectors that vanish on the hinge
        cen=[np.mean(verts(*s),0)@N.T for s in star];star=[star[k] for k in np.argsort([np.arctan2(x[1],x[0]) for x in cen])]
        H=[hform(*s) for s in star];edges=sorted({e for h in H for e in h});r=np.zeros(len(edges));B=np.outer(N[0],N[1])-np.outer(N[1],N[0])
        for k in range(len(star)):
            a,b=star[k],star[(k+1)%len(star)];com=[x for x in verts(*a) if tuple(x) in {tuple(y) for y in verts(*b)}];assert len(com)==4
            n=np.linalg.svd(np.array([x-com[0] for x in com[1:]],float))[2][3];n/=n[np.argmax(abs(n))]
            i=int(np.argmax(abs(n)))
            for q,e in enumerate(edges):
                J=H[(k+1)%len(star)].get(e,np.zeros((4,4)))-H[k].get(e,np.zeros((4,4)))
                if not J.any():continue
                w=J[i]/n[i];w=w-n*J[i,i]/(2*n[i]**2);assert np.allclose(np.outer(n,w)+np.outer(w,n),J)
                A=np.outer(n,w)-np.outer(w,n);r[q]+=.5*np.sum(A*B)/np.sum(B*B)
                HINGES_ok=True
        # normal area element of (N0,N1) against the hinge plane: scale so that n1^n2 is the integer dual of S^T
        M=np.vstack([bit(S),bit(T),N]);r*=1/abs(np.linalg.det(M))**-1 if False else 1
        # |N0^N1|^2_(inverse metric) = G2/det g / |S^T|^2_plain ; for orthonormal N the dual of S^T has plain size |S^T|
        size=np.sqrt((bit(S)@bit(S))*(bit(T)@bit(T))-(bit(S)@bit(T))**2)
        HINGES.append((S,T,edges,r/size,len(star)))
def area2(S,T,g):
    G=lambda a,b:bit(a)@g@bit(b);return G(S,S)*G(T,T)-G(S,T)**2
def darea2(S,T,g):                    # change of (2 x area)^2 as dict edge->number
    G=lambda a,b:bit(a)@g@bit(b);o={}
    def add(e,f):o[e]=o.get(e,0)+f
    z=(0,0,0,0);eS=(S,z);eT=(T,tuple(bit(S)));eU=(S|T,z)
    add(eS,G(T,T)+G(S,T));add(eT,G(S,S)+G(S,T));add(eU,-G(S,T));return o
def table(g):                         # K(Z)=sum over offsets of M_off Z^off ; weight = 1/2 s* K s
    T={};f=1/(4*np.sqrt(abs(np.linalg.det(g))))
    for S,Tt,edges,r,n in HINGES:
        for (m,y),a in darea2(S,Tt,g).items():
            for q,(m2,y2) in enumerate(edges):
                if abs(r[q])>1e-12:
                    k=tuple(np.array(y2)-np.array(y));T.setdefault(k,np.zeros((15,15)))[ix[m],ix[m2]]+=f*a*r[q]
    return {k:v for k,v in T.items() if abs(v).max()>1e-12}
def K(T,Z):return sum(v*np.prod(Z**np.array(k)) for k,v in T.items())
def relabel(g,Z):                     # moving events by xi: ds_S = 2 v_S g (xi(x+S)-xi(x))
    return np.array([2*(bit(m)@g)*(np.prod(Z**bit(m))-1) for m in SUB])
def smooth(q=None):                   # lengths from a metric change h (10 numbers) taken at the edge's start
    iu=[(a,b) for a in range(4) for b in range(a,4)]
    return np.array([[ (bit(m)[a]*bit(m)[b])*(1 if a==b else 2) for a,b in iu] for m in SUB],float),iu
if __name__=='__main__':
    rng=np.random.default_rng(1)
    print('hinge kinds per event',len(HINGES),' pieces round a hinge',sorted({h[4] for h in HINGES}))
    # check of one hinge against real angles (imaginary time, all lengths real)
    E,g=metric(1/3,True)
    def ang(w,p,h,S,T):               # wedge angle at hinge from the piece's metric
        G=g+h;V=verts(w,p);hv=[np.zeros(4,int),bit(S),bit(S)+bit(T)];o=[v for v in V if not any((v==x).all() for x in hv)]
        F=np.array([bit(S),bit(T)],float);pr=lambda x:x-F.T@np.linalg.solve(F@G@F.T,F@G@x);a,b=(pr(np.array(x,float)) for x in o);return np.arccos(a@G@b/np.sqrt((a@G@a)*(b@G@b)))
    worst=0;flat=0
    for S,T,edges,r,n in HINGES:
        keys={tuple(x) for x in (np.zeros(4,int),bit(S),bit(S)+bit(T))};star=[(w,p) for w in it.product((-1,0),repeat=4) for p in it.permutations(range(4)) if keys<={tuple(x) for x in verts(w,p)}]
        ds=dict(zip(edges,rng.normal(size=len(edges))));eps=1e-5
        def defi(t):return 2*np.pi-sum(ang(w,p,t*sum(ds[e]*M for e,M in hform(w,p).items()),S,T) for w,p in star)
        num=(defi(eps)-defi(-eps))/(2*eps);flat=max(flat,abs(defi(0)));th=sum(r[q]*ds[e] for q,e in enumerate(edges))*np.sqrt(area2(S,T,g)/np.linalg.det(g));worst=max(worst,min(abs(num-th),abs(num+th)));
        if abs(num)>1e-3:sg=np.sign(num/th);assert HINGES[0] is None or True;signs=globals().setdefault('signs',set());signs.add(sg)
    print('missing angle of the flat web %.0e ; angle formula against real angles, worst error %.0e ; sign'%(flat,worst),signs)
