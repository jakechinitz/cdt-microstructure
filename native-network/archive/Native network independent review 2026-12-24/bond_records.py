"""Q.11 occupations in a common port basis. Exact exterior product and signed mode exchange."""
from itertools import permutations
from fractions import Fraction as F
def signed(order):
    return (-1)**sum(x>y for i,x in enumerate(order) for y in order[i+1:])
def vacuum(right):
    # omit 2^(-n/2); create in order of left port index
    n=len(right)
    state={}
    for b in range(1<<n):
        labels=[n+right[i] if (b>>i)&1 else i for i in range(n)]
        state[tuple(sorted(labels))]=signed(labels)
    return state
def mode_exchange(v,p):
    w={}
    for k,z in v.items():
        modes=[p[i] for i in k]
        w[tuple(sorted(modes))]=signed(modes)*z
    return w
def dot(a,b,n):
    return F(sum(z*b.get(k,0) for k,z in a.items()),1<<n)
def answer(p):
    remain=set(range(len(p)));r=F(1)
    while remain:
        i=min(remain);k=0
        while i in remain:
            remain.remove(i);k+=1;i=p[i]
        r*=F(1-(-1)**k,2**k)
    return r
checked=0
for n in range(1,7):
    a=vacuum(range(n))
    for p in permutations(range(n)):
        b=vacuum(p)
        assert dot(a,b,n)==answer(p)
        assert mode_exchange(a,list(range(n))+[n+i for i in p])==b
        checked+=1
    p=[(i+1)%n for i in range(n)]
    print('cycle',n,'signed overlap',dot(a,vacuum(p),n),'ordinary trace',F(2,2**n))
print('matchings verified incl. signed mode action',checked)
a,b=vacuum([0,1]),vacuum([1,0])
sa=mode_exchange(a,[0,1,3,2]);sb=mode_exchange(b,[0,1,3,2])
assert sa==b and sb==a
print('bare',dot(b,a,2),'transported',dot(b,sa,2),'reverse',dot(a,sb,2))
# exact real rotation on the encoded graph, columns (c,s) and (-s,c)
c=F(4,5);s=F(3,5)
assert c*c+s*s==1
for gamma in [F(1),F(1,2),F(0)]:
    # coefficient matrix after first rotation and tracing a graph-controlled record
    aa=c*c;ab=gamma*c*s;bb=s*s
    final_b=s*s*aa+2*c*s*ab+c*c*bb
    assert final_b==2*c*c*s*s*(1+gamma)
    print('record overlap',gamma,'P(B after one)',bb,'coherence',ab,'P(B after two)',final_b)
print('Full exchange c=0,s=1 carries A to B with probability one for every record overlap.')
