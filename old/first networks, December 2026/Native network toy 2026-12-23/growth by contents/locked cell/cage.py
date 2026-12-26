import numpy as np,itertools
rng=np.random.default_rng(0)
v=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/3**.5  # port directions
# ordinary cage, edge 1. Face i sits on +v_i side. M_ij = midpoints direction, T_i opposite corner to face i
M={};
for i,j in itertools.combinations(range(4),2): u=v[i]+v[j];M[i,j]=M[j,i]=u/np.linalg.norm(u)*2/3**.5
T={i:-v[i] for i in range(4)}
# T_i lies on the three faces j != i. M_ij lies on faces i and j. T_i touches M_jk with j,k != i
E=[(i,tuple(sorted((j,k)))) for i in range(4) for j,k in itertools.combinations([x for x in range(4) if x!=i],2)]
print('edges',len(E),'lengths',sorted({round(float(np.linalg.norm(T[i]-M[m])),9) for i,m in E}))
def ang(D):
    s=0;L=[]
    fc={f:np.mean([D@T[i] for i in range(4) if i!=f]+[D@M[f,j] for j in range(4) if j!=f],0) for f in range(4)}
    for i,m in E:
        a,b=D@T[i],D@M[m];L.append(np.linalg.norm(a-b));e=(b-a)/L[-1]
        n=[fc[f]-a-((fc[f]-a)@e)*e for f in m];c=n[0]@n[1]/np.linalg.norm(n[0])/np.linalg.norm(n[1]);t=np.arccos(np.clip(c,-1,1))
        cen=-a-((-a)@e)*e; # inside is towards the centre; angle < pi if centre lies between
        s+=t
    return s/2/np.pi,np.array(L)
def face(D,f):
    P=[i for i in range(4) if i!=f];return tuple(round(float(np.linalg.norm(D@(T[i]-T[j]))),6) for i,j in itertools.combinations(P,2))
print('ordinary cage: angle sum in turns %.9f'%ang(np.eye(3))[0])
bad=0
for _ in range(2000):
    d=np.exp(rng.normal(size=3)*.3);D=np.diag(d);s,L=ang(D);bad=max(bad,abs(s-2),np.ptp(L)/L.mean())
print('2000 random shapes: largest error in (12 equal edges, angle sum = 2 turns) %.1e'%bad)
D=np.diag([.8,1.,1.3]);print('corner distances on the four faces for a,b,c = .8,1,1.3:',[sorted(face(D,f)) for f in range(4)]);print('from a,b,c: ',sorted(round(2/3**.5*np.hypot(x,y),6) for x,y in ((.8,1),(1,1.3),(.8,1.3))))
