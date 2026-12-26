"""Direct checks of integer hinge sectors on the same four-phase shear.
Tests are finite sums and derivatives. No random draws or evolved histories."""
from patch_angles import *
from math import comb
b=mp.log(2)/(2*mp.pi)
sg=(1,1,-1,-1)
def fields():
    z=[(-s.I)**x for x in sg]
    u=s.Matrix([1,-1,0,0]);v=s.Matrix([0,0,1,-1])
    h=(u*v.T+v*u.T)/2
    e=lift_matrix(z)*s.Matrix([h[i,j] for i,j in modes])
    base=[sum(bits(i))-mp.mpf(sum(bits(i))**2)/6 for i in range(1,16)]
    ds=[[mp.mpf(str(s.N(s.re(s.I**k*t),58))) for t in e] for k in range(4)]
    return lambda t:angle_sum([[a+t*b for a,b in zip(base,row)] for row in ds])
def vals(rows,flat,L):
    # L=C/A_ch. Calculate log weights divided by b L, normalized per unit block volume.
    raw=frz=rnd=ind=var=mp.mpf(0)
    groups=defaultdict(list)
    totals=defaultdict(list)
    for (k,A,n,d),(_,A0,_,_) in zip(rows,flat):
        raw+=A*d;frz+=A0*d
        m=2*mp.floor(L*A/2);p=(L*A-m)/2
        rnd+=2*mp.nint(L*A/2)*d/L
        ind+=m*d/L+mp.log1p(p*mp.expm1(2*b*d))/(b*L)
        var+=2*b*p*(1-p)*d*d/L
        groups[k[1:]].append((m,p,d))
        totals[k].extend([m,m+2])
    # All combinations of adjacent even sectors must allow spin closure on every tetrahedron.
    for f in range(4):
        for perm in orders:
            pat=paths(perm)
            for tet in combinations(range(5),4):
                ranges=[totals[( (f+phase(pat[c]))%4,pat[a]^pat[j],pat[j]^pat[c] )]
                      for a,j,c in combinations(tet,3)]
                assert all(y<sum(z[0] for z in ranges)-x for x,y in ranges)
    shared=mp.mpf(0)
    for group in groups.values():
        breaks=sorted([mp.mpf(0),mp.mpf(1)]+[p for m,p,d in group])
        W=mp.mpf(0)
        for a,c in zip(breaks,breaks[1:]):
            W+=(c-a)*mp.exp(b*sum((m+2*(a<p))*d for m,p,d in group))
        shared+=mp.log(W)/(b*L)
    return [i*mp.sqrt(3)/4 for i in (raw,frz,rnd,ind,shared,var)]
def main():
    fn=fields()
    flat=fn(0)
    L=100
    print('C/A_ch',L,'  t | smooth, frozen exact area, nearest even, independent, shared, variance correction')
    for t in map(mp.mpf,['.01','.0001','.000001','1e-8']):
        x=vals(fn(t),flat,L);y=vals(fn(-t),flat,L)
        d=[(i+j)/t**2 for i,j in zip(x,y)]
        print(t,*[mp.nstr(j,14) for j in d])
    assert abs(d[0]+2)<1e-12 and abs(d[1]-2)<1e-12
    assert abs(d[3]-d[0]-d[5])<mp.mpf('1e-8') and abs(d[4]-d[0])<mp.mpf('1e-8')
    print('t=.01, ratios of direct weights in log units to continuous, excluding volume')
    rows=fn(mp.mpf('.01'))
    for L in (100,1000,10000,100000,1000000):
        a=vals(rows,flat,L)
        print(L,*[mp.nstr(i/a[0],12) for i in a[2:5]])
if __name__=='__main__':main()
