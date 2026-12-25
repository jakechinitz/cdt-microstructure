"""Finite reset and clock tests. Run python -B fresh_source.py. No files written."""
from itertools import combinations, product
from math import exp, log, fsum, sqrt
from decimal import Decimal, localcontext
import numpy as np

assert __debug__
def check(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=2e-14)

def source():
    # Bond basis 00,10,01,11. Number-conserving basis change.
    I=np.eye(4)
    seed=I[:,1]
    omega=(I[:,1]+I[:,2])/sqrt(2)
    U=I.copy()
    U[1:3,1:3]=np.array([[1,-1],[1,1]])/sqrt(2)
    H=I.copy()
    H[1,2]=H[2,1]=-1
    check(U.T@U,I)
    check(U@seed,omega)
    check(U@np.diag([0,1,1,2]),np.diag([0,1,1,2])@U)
    check(H@omega,0)
    check(np.linalg.eigvalsh(H),[0,1,1,2])
    check((seed@omega)**2,0.5)
    # Decode, swap active with blank history, encode active.
    swap=np.eye(16).reshape(4,4,4,4).transpose(1,0,2,3).reshape(16,16)
    C=np.kron(U,I)@swap@np.kron(U.T,I)
    V=C@np.kron(I,seed[:,None])
    # A previous gate pre-encodes the input bank. Decode old state on export.
    early=np.kron(I,U.T)@swap@np.kron(I,omega[:,None])
    check(early,V)
    check(C.T@C,np.eye(16))
    check(V.T@V,I)
    check(V@omega,np.kron(omega,seed))
    for i,j in product(range(4),repeat=2):
        E=np.outer(I[i],I[j])
        out=(V@E@V.T).reshape(4,4,4,4)
        check(np.trace(out,axis1=1,axis2=3),np.trace(E)*np.outer(omega,omega))
        hist=np.trace(out,axis1=0,axis2=2)
        check(U@hist@U.T,E)
    print('Bond isometry: all 16 matrix units, early vs internal preparation, history recovery and stationary action PASS')
    print('Bare Q.11 bond Hamiltonian: initial ground-state probability',round((seed@omega)**2,9),'(conserved)')
    for overlap in [1.,.5,0.,-1.]:
        l=np.array([1.,0.])
        r=np.array([overlap,sqrt(1-overlap**2)])
        joint=(np.kron(I[:,1],l)+np.kron(I[:,2],r))/sqrt(2)
        rho=joint.reshape(4,2)@joint.reshape(4,2).T
        check(omega@rho@omega,(1+overlap)/2)
        check(np.trace(H@rho),1-overlap)
        print('record overlap, target probability, bond energy',overlap,round(omega@rho@omega,8),round(np.trace(H@rho),8))
    # Two graph choices, each spanning four modes. Use a fixed even-parity
    # two-occupation seed 1100. The two wedges share the same left ends.
    def ir(i,j):return 2**i+2**j
    def wedge(pairs):
        v=np.zeros(16)
        for i,j in product(*pairs):
            v[ir(i,j)]+=0.5 if i<j else -0.5
        return v
    a,b=wedge(((0,2),(1,3))),wedge(((0,3),(1,2)))
    common=np.eye(16)[ir(0,1)]
    def frame(x):
        v=common-x
        return np.eye(16)-2*np.outer(v,v)/(v@v)
    check(frame(a)@common,a)
    check(frame(b)@common,b)
    check(a@b,0)
    check((frame(a).T@a)@(frame(b).T@b),1)
    print('Matching branches: raw vs common-frame old-bond overlap',a@b, (frame(a).T@a)@(frame(b).T@b))

def entropy(p):
    return -fsum(x*log(x) for x in p if x>0)

def memory(p,q):
    # K=q*identity+(1-q)*reset. Sum directly by grouping diagonal and
    # off-diagonal probabilities within each row.
    h=entropy(p)
    def row(x):
        stay=q+(1-q)*x
        return -stay*log(stay)+(1-q)*(h+x*log(x)-(1-x)*log(1-q))
    conditional=fsum(x*row(x) for x in p)
    return h,conditional,h-conditional

def clocks():
    eta=.0298668443935
    weights=[exp(-eta*(48-(sum(s)**2-sum(i*i for i in s))/3)) for s in combinations(range(-3,4),4)]
    ps=[x/fsum(weights) for x in weights]
    pb=[x/48 for x in ps for _ in range(48)]
    assert len(pb)==1680
    assert all(x>0 for x in pb)
    for k in (0,1,4):
        p=np.kron(pb,np.ones(2**k)/2**k)
        check(entropy(p)-entropy(pb),k*log(2))
        assert np.count_nonzero(p)==1680*2**k
        print('Extra independent prepared halves, local rank required',k,np.count_nonzero(p))
    assert abs(memory(pb,.5)[1]-4.40051)<.00001
    q=exp(-.5)
    hits=[q*q,exp(-1),1-2*exp(-1)]
    p_all=1-q+q*(1-q)**4
    # Exhaust the five binary "at least one host" flags around the center.
    rows=list(product((0,1),repeat=5))
    def weight(t):return q**(5-sum(t))*(1-q)**sum(t)
    check(fsum(weight(t) for t in rows),1)
    check(fsum(weight(t) for t in rows if t[0] or all(t[1:])),p_all)
    check(fsum(weight(t) for t in rows if not t[0] and not t[1]),exp(-1))
    print('Star clocks: per bond P(0,1,>=2)',*[round(x,10) for x in hits])
    print('Four ports all hit',p_all,'center hosts',1-q,'no star touching cell',q**5)
    for name,p,prob in [('ordered cell: rate 1 control',pb,q*q),
                        ('ordered cell: rate 1/2 control',pb,q),
                        ('unordered set: center-only residual at rate 1/2',ps,q),
                        ('unordered set: residual reset at any incident star',ps,q**5)]:
        h,hc,mi=memory(p,prob)
        print(name,'H,Hcond,I (nats)',*(round(x,10) for x in (h,hc,mi)))
        assert 0<hc<h
    # Distinct conditional test: charge the SAME baseline scalar survival once
    # per actual event. Compare log of mean survival to one deterministic hit.
    with localcontext() as ctx:
        ctx.prec=100
        r=(-7*Decimal(str(entropy(pb)))).exp()
        x=-(1-r).ln()
        print('Before marked correction: baseline raw survival deficit r',format(r,'.10E'))
        for mu in (Decimal(1),Decimal('.5')):
            ratio=mu*r/x
            print('Poisson mean',mu,'raw log-gap ratio',format(ratio,'.29f'))
            assert abs((mu-ratio)/mu-r/2)<r*r
    # Nonzero skip with the same mean is enough; Poisson is not required.
    counts=[0,2]
    assert sum(counts)/len(counts)==1 and counts.count(0)/len(counts)==.5

def cuts():
    from renew import flat,insert,color
    w=flat()
    outside=set()
    for i in range(3):
        A,B,c=color(w)
        if not i:
            outside=A|B
        rim=sum((a in outside)!=(b in outside) for a,b in c)
        print('pockets, sites, A/B crossing pairs, pairs across original exterior',i,len(A|B),len(c),rim)
        assert len(c)==256+20*i and rim==(2 if i else 0)
        if i<2:
            w=insert(w,w[-1] if i else w[0])

if __name__=='__main__':
    source()
    cuts()
    clocks()
