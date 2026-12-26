"""Exact action compression by removing complete regular hinge stars."""
from witness import *
from ast import literal_eval
from sympy.matrices.normalforms import hermite_normal_form
from closed import certify_bound
def features(z):
    H=Counter({literal_eval(k):int(v) for k,v in z['out'].items()})
    for a,b,c in combinations(range(5),3):
        x=b-a;y=c-b
        # A fixed hinge with two disjoint step sets of sizes x,y has
        # x! y! (4-x-y)! surrounding permutations at each possible offset.
        key=('h',(min(x,y),x+y))
        m=math.factorial(x)*math.factorial(y)*math.factorial(4-x-y)
        if x!=y:m//=2  # hinge counts already combine the two orders
        w=('w',regs,min((a,b,c),(4-c,4-b,4-a)))
        H[w]-=H[key]*m
    for k in list(H):
        if k[0]=='h' and k[1][1]<=4:del H[k]
    return H
def run():
    R=delayed(4)
    fs=list(map(json.loads,sorted(root.glob('audits_*.jsonl'))[-1].read_text().splitlines()))
    print('audits',len(fs));R=R[:len(fs)]
    assert [f['label'] for f in fs]==[a['label'] for a in R]
    Z=[features(f) for f in fs]
    labels=sorted(set().union(*Z))
    F=sp.Matrix([[0]*3+[a[k] for a in Z] for k in labels])
    for j in [0,1]:
        names,terms,X,A=mat(R,j)
        K=sp.Matrix.hstack(*X.nullspace())
        d=K[3,:]-K[4,:]
        W=F*K
        print(j,'rank',X.rank(),W.rank(),'nonzero rows',[(labels[i],W[i,9]) for i in range(W.rows) if any(W[i,:])][:12])
        if not j:
            u=W[:,9]/d[9]
            print('remaining discrepancy',(W-u*d).rank())
            print('coefficient',float((A*K)[9]/d[9]))
            if len(fs)<45:continue
            assert W==u*d
            f=K[3,:]+sp.ones(1,K.rows-5)*K[5:,:]
            h=K[4,:]+sp.ones(1,K.rows-5)*K[5:,:]
            B=K.col_join(f/2).col_join(h/2)
            den=sp.ilcm(*(t.q for t in B))
            H=hermite_normal_form((B.T*den).applyfunc(int))
            c=H.inv()*(d*den).T
            assert all(t%12==0 for t in c)
            b,y=certify_bound(X)
            print('multiple',sp.gcd_list(list(c)),'minimum layers',sp.ceiling(6*b))
        elif len(fs)==45:assert W==sp.zeros(*W.shape)
if __name__=='__main__':run()
