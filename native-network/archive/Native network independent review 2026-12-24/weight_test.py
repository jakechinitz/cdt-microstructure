"""Exact small counts and area dictionary. No Monte Carlo or fitted data."""
from fractions import Fraction as F
from itertools import product
from math import sqrt,log2
def wire(bits,permutation):
    # Normalized product of binary maximally mixed states. Compare to identity wiring.
    total=0
    for x in product((0,1),repeat=bits):
        total+=all(x[i]==x[j] for i,j in enumerate(permutation))
    return F(total,2**bits)
def repeated_loss(k,duration):
    # A single local unturned swap on a contiguous block of slices.
    return F(1,2**(6*k*duration))*wire(2,(1,0))**2
def main():
    assert wire(2,(0,1))==1 and wire(2,(1,0))==F(1,2)
    assert wire(3,(1,2,0))==F(1,4)
    print("Two binary channels, swap trace",wire(2,(1,0)))
    print("Three binary channels, cyclic trace",wire(3,(1,2,0)))
    # Eigenvalues of a linear order-3 unitary lie in {1,w,w^2}.
    # w^2 = -1-w, list the sums divided by 2 as (constant, w) coefficients.
    roots=[(1,0),(0,1),(-1,-1)]
    traces={(F(x+u,2),F(y+v,2)) for (x,y),(u,v) in product(roots,repeat=2)}
    assert {a for a,b in traces if b==0}=={F(1),F(-1,2)}
    print('Real trace factors of a binary order-dividing-three unitary:',sorted(a for a,b in traces if b==0))
    print('Variant B postulated one-boundary factor',2**(-2/3))
    for k in (1,2,3,4,5):
        assert (2+6*k)%2==0
        r1=repeated_loss(k,1);r2=repeated_loss(k,2)
        assert r2/(r1*r1)==4
        print(f'k={k}: 2+6k={2+6*k}, swap W1/W0={r1}, W2/W1={r2/r1}, W2*W0/W1^2={r2/(r1*r1)}')
    d=1.0731
    ch=2.7657
    t=4*sqrt(2)/3*d
    print('conditional d, a_t:',d,t)
    print('I.5 swept area divided by projected or faceted face area:',sqrt(6)/3,4/(3*sqrt(3)))
    print('Widths in C.8 area units per tick, I.5 step, 3 ticks:',d/ch,d*t/ch,3*d/ch)
    print('Ticks for three C.8 area units:',3*ch/d)
    print('Face areas, projected and faceted, in C.8 area units:',4*d*d/sqrt(3)/ch,sqrt(6)*d*d/ch)
if __name__=='__main__':main()
