from endb import *
def bend(w,P):
    F=np.array(P);tk=w.tick;D=np.array([[[0. if i==j else w.sp(p[i],p[j])+(tk[p[i]]-tk[p[j]])**2/9 for j in range(5)] for i in range(5)] for p in P]);G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2;B=np.r_[-np.ones((1,4)),np.eye(4)];U=B@np.linalg.inv(G)@B.T;an=collections.defaultdict(float);ar={}
    for i,j in itertools.combinations(range(5),2):
        r=[x for x in range(5) if x not in (i,j)];th=np.arccos(np.clip(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]),-1,1));p,q,d=D[:,r[0],r[1]],D[:,r[1],r[2]],D[:,r[0],r[2]];A=np.sqrt(np.maximum(0,2*(p*q+q*d+d*p)-p*p-q*q-d*d))/4
        for n in range(len(F)): k_=(F[n,r[0]],F[n,r[1]],F[n,r[2]]);an[k_]+=th[n];ar[k_]=A[n]
    m=w.m;g=np.linspace(-.5,m-.5,4*m+1);ed=np.array([(.5,a,b,c) for a in g for b in g for c in g if max(abs(np.array([a,b,c])-(m-1)/2))>m/2-1e-9])@E;o=[]
    for k_,a in an.items():
        if (w.rad[list(k_)]<w.R-2.1).all():
            z=ar[k_]*(2*np.pi-a)
            if abs(z)>1e-7: o.append((z,np.linalg.norm(ed-w.X[list(k_)].mean(0),axis=1).min()))
    if not o: return 0.,0.,0.,0
    o=np.array(o);q=np.argsort(o[:,1]);c=np.cumsum(abs(o[q,0]));return o[:,0].sum(),o[:,1].max(),o[q,1][np.searchsorted(c,.95*c[-1])],len(o)
if __name__=='__main__':
    for kind,ms in (('plain',(2,)),('sideways',(2,3,4))):
        for m in ms:
            for R in ((3.9,4.9) if m==2 else (3.9,)):
                w=Web(kind,'mirror',m,R=R);P=w.pieces();a,b=w.isok(P);g=w.rad<w.R-2.;ed={q for p in P for q in itertools.combinations(p,2)};mis=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and g[i]);st=sum(len(set(w.tick[list(p)]))<5 for p in P);ins=collections.Counter(len(w.pv[i]) for i in np.nonzero(g)[0])
                S='';
                if a.all(): S='cost %.2f, bending out to %.2f links from the edge, 95%% within %.2f, %d bent triangles'%bend(w,P)
                print('%s mirror size %d window %.1f | late %d | pieces %d impossible imag %d real %d | not joined %d | same-tick pieces %d | inputs %s | %s  %.0fs'%(kind,m,w.R,len(w.late),len(P),(~a).sum(),(~b).sum(),mis,st,dict(sorted(ins.items())),S,time.time()-t0),flush=True)
