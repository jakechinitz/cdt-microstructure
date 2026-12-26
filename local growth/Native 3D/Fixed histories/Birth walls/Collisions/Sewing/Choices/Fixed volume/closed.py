from witness import *
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
from fractions import Fraction
def certify_bound(X):
    K=sp.Matrix.hstack(*X.nullspace());d=K[3,:]-K[4,:]
    # |y_i| <= duration_i and y.K = b*d. For a closed walk pair with
    # unequal contrast, 2D >= |y.v| = b |v45-v56| >= 2 b by parity.
    c=np.zeros(K.rows+1);c[-1]=-1
    z=linprog(c,A_eq=np.array(K.col_join(-d).T,float),b_eq=np.zeros(K.cols),bounds=[(-int(t),int(t)) for t in X[0,:]]+[(0,None)])
    assert z.success
    Y=sp.Matrix([[sp.Rational(Fraction(float(v)).limit_denominator(1000000)) for v in z.x]])
    y=Y[:,:-1];b=Y[-1]
    assert y*K==b*d and all(abs(t)<=s for t,s in zip(y,X[0,:]))
    return b,y
def minimize(R):
    names,l,X,A=mat(R,0);n=X.cols
    E=X.rref()[0][:X.rank(),:]
    B=E.row_join(-E).row_join(sp.zeros(E.rows,4))
    B=B.col_join(sp.zeros(5,B.cols))
    B[-1,3]=B[-1,n+4]=1;B[-1,4]=B[-1,n+3]=-1
    for a in (0,1):
        for i in (0,1):
            k=2*a+i
            B[-5+k,n*a+3+i]=1
            for t in range(5,n):B[-5+k,n*a+t]=1
            B[-5+k,2*n+k]=-2
    cost=np.r_[np.tile(np.array(X[0,:],float).ravel()/2,2),np.zeros(4)]
    lo=np.zeros(B.rows);lo[-1]=2;hi=lo.copy();hi[-1]=np.inf
    z=milp(cost,integrality=1,bounds=Bounds(0,np.inf),constraints=LinearConstraint(np.array(B,float),lo,hi),options={'time_limit':20,'mip_rel_gap':1e-10})
    print('solver',z.message,z.fun,z.mip_dual_bound,flush=True)
    if z.x is None:return
    sol=sp.Matrix([int(round(y)) for y in z.x])
    assert all(t==0 for t in (B*sol)[:-1]) and (B*sol)[-1]>=2
    P=sol[:n,:];M=sol[n:2*n,:];assert X*P==X*M
    def walk(C):
        # Euler circuit in the three-width graph. One loop per regular wait.
        g={n:[] for n in (4,5,6)};used=set();k=0
        for i,v in enumerate(C):
            a,b=(i+4,i+4) if i<3 else (R[i-3]['n'],R[i-3]['m'])
            for t in range(v):
                g[a].append((b,k,i));g[b].append((a,k,i));k+=1
        st=[(4,-1)];p=[]
        while st:
            v,i=st[-1]
            if not g[v]:p.append(st.pop());continue
            u,t,h=g[v].pop()
            if t not in used:st.append((u,h));used.add(t)
        p.reverse();assert p[0]==(4,-1) and p[-1][0]==4 and len(p)==k+1
        for (a,_),(b,i) in zip(p,p[1:]):
            assert (a==b==4+i) if i<3 else sorted((a,b))==[R[i-3]['n'],R[i-3]['m']]
        assert Counter(i for b,i in p[1:])==Counter({i:int(c) for i,c in enumerate(C) if c})
        return [names[i] for b,i in p[1:]]
    V=X*P
    b,y=certify_bound(X)
    d=dict(solver=z.message,bound=str(b),y=list(map(str,y)),columns=names,duration=int(V[0]),coeff={k:str(c) for k,c in zip(l,V[1:]) if c},
        volume=sum(float(c)*math.sqrt(int(k)) for k,c in zip(l,V[1:])),delta=float((A*(P-M))[0]),walks=[])
    for C in (P,M):
        d['walks'].append(dict(counts={a:int(t) for a,t in zip(names,C) if t},angular=float((A*C)[0]),sequence=walk(C)))
    return d
if __name__=='__main__':
    R=delayed(4)
    b,y=certify_bound(mat(R,0)[2]);print('bound',b,flush=True)
    d=minimize(R)
    if d:
        print(d['duration'],d['volume'],d['delta'],flush=True)
        for w in d['walks']:print(w['counts'])
        with (root/datetime.now().strftime('closed_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(d,f,indent=1)
