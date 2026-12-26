import pickle
src=open('/tmp/face/face.py').read().split("print('A. forced")[0];exec(src)
ids=list(L0)+list(L1)+[c for c in n2 if c not in L1];ix={c:i for i,c in enumerate(ids)};lay=np.array([0]*len(L0)+[1]*len(L1)+[2]*(len(ids)-len(L0)-len(L1)));w=np.array([1/A[c] for c in ids]);s0=next(iter(L0))
N=len(ids);INC={c:inc(s) for c,s in {**L0,**L1}.items()}
def frow(c,s,t,h,sg,beta):
    M_,q,pl,K=INC[c];ip={p:i for i,p in enumerate(pl)};P,_=points(s);D=np.zeros((len(pl),N));D[:,ix[c]]-=beta/2*q
    def add(F,w_,d):
        for p in F: D[ip[p],ix[c]]+=w_;D[ip[p],ix[d]]-=w_
    for m,d in m1.get(c,[]):  # a swap acts on its two faces, a joining on one: each face carries its own share evenly
        for k in (m[:2],m[2:4]): add(facepts(P,s,k),t/12,d)
    for k,xk,d in (u0 if c in L0 else u1)[c]: add(facepts(P,s,k),sg*h/18,d)
    if c in n1:
        tt=points(s)[1];add([p for p in pl if tt[p]>2],sg*h*2/6,s0)
    return D,M_.T@D
def run(t,h,sg,beta,face,cells=(0,1)):
    R=[frow(c,s,t,h,sg,beta)[face] for c,s in {**L0,**L1}.items()];E=np.vstack(R)/np.sqrt(w);U,S,V=np.linalg.svd(E,full_matrices=True);r=(S>1e-9*S[0]).sum();K=V[r:];v=np.zeros(N);v[ix[s0]]=1;phi=K.T@(K@v);n=phi@phi
    return N-r,n,[(phi[lay==q]**2).sum()/max(n,1e-300) for q in range(3)],S[r-1]/S[0],(S[r]/S[0] if r<len(S) else 0)
for face,lab in ((0,'clocks at points'),(1,'clocks on faces')):
    print(lab)
    for nm,sg,b in (('rule',-1,.26893),('bend off',-1,0.),('wrong sign',1,.26893)):
        for h in (.05,.2,1.):
            f,n,x,a,bb=run(.514,h,sg,b,face);print('  %-10s h %.2f free %d | start surviving %.6f | 10, 20, 30 cells: %s | gap in ranks %.0e to %.0e'%(nm,h,f,n,' '.join('%.3f'%y for y in x) if n>1e-12 else 'nothing',a,bb))
