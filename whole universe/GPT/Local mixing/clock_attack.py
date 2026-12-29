from independent import *
from clock_section import mesh
import numpy as np,itertools,functools
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
@functools.lru_cache(None)
def directions(signature,M):
    s=np.array(signature).reshape(5,5)
    # integer displacements in barycentric coordinates
    H=1-2*(s!=0)-np.eye(5,dtype=int)
    delta=tuple(v for v in itertools.product(range(-M,M+1),repeat=5) if sum(v)==0 and sum(map(abs,v))<=2*M)
    b=np.array(delta)
    sq=np.sum((b@H)*b,axis=1)
    t=np.column_stack(np.nonzero(s==1))[0];a=H[:,t[1]]-H[:,t[0]]
    return b[(sq>=0)&(b@a>0)]
def test(stem,M):
    p,sg,f,G,_=mesh(stem)
    rows={}
    for i,u in enumerate(p):
        for b in directions(tuple(sg[i].ravel()),M):
            row=tuple(sorted((int(v),int(y)) for v,y in zip(u,b) if y))
            if row not in rows:rows[row]=(int(b@f[i]),i,b.tolist())
    I=[];J=[];X=[]
    for i,key in enumerate(rows):
        for v,y in key:I.append(i);J.append(v);X.append(y)
    A=coo_matrix((X,(I,J)),shape=(len(rows),p.max()+1)).tocsr()
    w=np.array([v[0] for v in rows.values()])
    from scipy.sparse import hstack
    res=linprog(np.r_[np.zeros(A.shape[1]-1),-1],A_ub=hstack([-A[:,1:],np.ones((len(rows),1))]),b_ub=w,bounds=(None,None),method='highs')
    print(stem,M,len(rows),res.message,res.fun,flush=True)
    if res.success and res.fun>=-1.e-10:
        import fractions,math
        ii=np.flatnonzero(res.ineqlin.marginals<-1.e-11)
        z=[fractions.Fraction(-res.ineqlin.marginals[i]).limit_denominator(10**8) for i in ii]
        l=math.lcm(*[v.denominator for v in z]);num=[int(a*l) for a in z]
        selected=A[ii,:].toarray().astype(object)
        assert not np.any(np.array(num,dtype=object)@selected) and sum(int(w[k])*n for k,n in zip(ii,num))<=0
        print('verified integer obstruction',len(ii),max(num))
        vals=list(rows.values())
        with open(stem+'_proof.csv','x',newline='') as out:
            writer=csv.writer(out);writer.writerow(['multiplicity','simplex','b0','b1','b2','b3','b4'])
            for k,n in zip(ii,num):writer.writerow([n,vals[k][1],*vals[k][2]])
        return True
    return False
if __name__=='__main__':
    for stem in sys.argv[1:]:
        for m in range(1,4):
            if test(stem,m):break
