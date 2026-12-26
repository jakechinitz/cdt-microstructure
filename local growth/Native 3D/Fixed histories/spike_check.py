"""Use the 5 rank types of elevated simplex, rather than assembling a lattice."""
import mpmath as m
from itertools import combinations
m.mp.dps=55
b=m.mpf('0.04593')
A=range(5)
pairs=list(combinations(A,2))
def q(i,j):
    t=abs(i-j)
    return m.mpf(12*t-2*t*t)/9
# Barycentric gradients on the original chain. Gradients orthogonal to the
# raised direction project by Sherman-Morrison after adding h^2 d lambda_k^2.
U0=m.matrix(5,5)
for i in A:
    for j in A:
        di=[int(i==r+1)-int(i==r) for r in range(4)]
        dj=[int(j==r+1)-int(j==r) for r in range(4)]
        U0[i,j]=m.mpf(3)/4*sum(x*y for x,y in zip(di,dj))+m.mpf(3)/8*sum(di)*sum(dj)
def angle(u,i,j):
    return m.acos(-u[i,j]/m.sqrt(u[i,i]*u[j,j]))
def read(h):
    total=0;vol=0;lead=0;linear=0
    for k in A:
        beta=U0[k,k]
        vol+=m.sqrt(1+beta*h*h)
        lead+=m.sqrt(beta)
        U=U0-h*h/(1+beta*h*h)*U0[:,k]*U0[k,:]
        W=U0-1/beta*U0[:,k]*U0[k,:]
        for i,j in pairs:
            tri=[a for a in A if a not in (i,j)]
            r,s,t=tri
            area2=(4*q(r,s)*q(s,t)-(q(r,s)+q(s,t)-q(r,t))**2)/16
            flat=angle(U0,i,j)
            if k in tri:
                u,v=[a for a in tri if a!=k]
                area2+=q(u,v)*h*h/4
                linear+=m.sqrt(q(u,v))/2*(flat-angle(W,i,j))
            total+=m.sqrt(area2)*(flat-angle(U,i,j))
    raw=24*b*total
    ratio=m.sqrt(768/(768+vol-5))
    return raw,raw*ratio,24*b*linear,24*b*linear*m.sqrt(768/lead)
if __name__=='__main__':
    print('h raw fixed-volume fixed/sqrt(h)')
    for h in (1,2,4,16,64,1000,10000,10**8,10**16):
        raw,y,l,c=read(m.mpf(h))
        print(h,*[m.nstr(v,15) for v in (raw,y,y/m.sqrt(h))])
    print('asymptotic slopes',m.nstr(l,18),m.nstr(c,18))
    print('unit Gram diagonal of gradient matrix',list(U0[i,i] for i in A))
