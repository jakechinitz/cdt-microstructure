import scipy.sparse as sp,scipy.linalg as sl
src=open('/tmp/face/start.py').read().split("def run")[0];exec(src)
upc=Counter()
for c in L1:
    for _,_,d in u1[c]: upc[c,d]+=1
R3=pickle.load(open('/tmp/face/layer3.pkl','rb'))
seen=Counter();need=Counter()
for (z,d),m in upc.items():
    if d in n2: need[d,z]=m*A[d]/A[z]
for c,sw,up,dn in R3:
    for _,k in dn: seen[c,k]+=1
print('ways back: pairs needed %d, pairs seen %d, ratio needed/seen'%(len(need),len(seen)),Counter(round(need[k]/seen[k],3) if seen[k] else 'missing' for k in need))
names=dict(ix);W=list(w);LY=list(lay)
def nm_(k,a,l):
    if k not in names: names[k]=len(W);W.append(1/a);LY.append(l)
    return names[k]
for c,sw,up,dn in R3:
    for m,k,a in sw: nm_(k,a,2)
    for k0,k,a in up: nm_(k,a,3)
W=np.array(W);LY=np.array(LY);NN=len(W);print('unknown webs',NN,Counter(LY.tolist()))
def rows3(t,h,sg,beta,face):
    out=[]
    for c,s in {**L0,**L1}.items(): D=frow(c,s,t,h,sg,beta)[0];E=np.zeros((D.shape[0],NN));E[:,:N]=D;out.append((INC[c][0],E))
    for c,sw,up,dn in R3:
        s=n2[c];M_,q,pl,K=inc(s);ip={p:i for i,p in enumerate(pl)};P,_=points(s);D=np.zeros((len(pl),NN));me=names[c];D[:,me]-=beta/2*q
        def add(F,w_,d):
            for p in F: D[ip[p],me]+=w_;D[ip[p],d]-=w_
        for m,k,a in sw:
            for f in (m[:2],m[2:4]): add(facepts(P,s,f),t/12,names[k])
        for k0,k,a in up: add(facepts(P,s,k0),sg*h/18,names[k])
        for seam,z in dn: add([p for p in seam],sg*h/18*need[c,z]/seen[c,z],names[z])
        out.append((M_,D))
    big=[]
    for M_,D in out:
        X=M_.T@D if face else D;X=X/np.sqrt(W);U,S,V=np.linalg.svd(X,full_matrices=False);k=S>1e-10*S[0];big.append(sp.csr_matrix(S[k][:,None]*V[k]*(abs(V[k])>1e-14)))
    return sp.vstack(big).tocsr()
e=np.zeros(NN);e[names[s0]]=1
for lab,face in (('clocks at points',0),('clocks on faces',1)):
    for nm,sg,b in (('rule',-1,.26893),('bend off',-1,0.),('wrong sign',1,.26893)):
        for h in ((.2,1.) if nm=='rule' else (.2,)):
            E=rows3(.514,h,sg,b,face);dg=np.sqrt(np.asarray(E.multiply(E).sum(1)).ravel());E=sp.diags(1/dg)@E;G=(E@E.T).toarray();ev,U=sl.eigh(G);k=ev>1e-11*ev[-1];g=U[:,k].T@(E@e);y=U[:,k]@(g/ev[k]);phi=e-E.T@y;n=phi@e
            sh=[(phi[LY==q]**2).sum()/max(n,1e-300) for q in range(4)]
            print('%-17s %-10s h %.1f | equations %d rank %d, smallest kept %.0e | start surviving %.2e | 10,20,30,40 cells: %s'%(lab,nm,h,len(ev),k.sum(),ev[k][0]/ev[-1],n,' '.join('%.3f'%x for x in sh) if n>1e-9 else 'nothing'),flush=True)
