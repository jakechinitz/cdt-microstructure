import sys
sys.path.append('../Volume transfer')
from check_star import *
from parse_profile import decoded
def ints(seq):return np.array(list(map(int,seq)))
def keyz(seq):return tuple(sorted(seq))
def qa(stem):
    K,E,L,W,V,n=verify(stem+'_0')
    S=surface(stem+'_0')
    def get(x,y,D):return D[x,y] if x<y else -D[y,x]
    def swap(small,big,x,y,p,sgn,up):
        old,new=(small,big) if up else (big,small)
        assert old<=K and not new&K
        K.difference_update(old);K.update(new)
        e=keyz((x,y));factor=1 if x<y else -1
        w=(get(x,p,L)+get(p,y,L))*factor
        if up:
            assert e not in E
            E[e]=factor*sgn;L[e]=w
        else:
            assert E.pop(e)==factor*sgn and L.pop(e)==w
    def patch(d,up):
        a=d[:3];x,y,i,j,u,v=d[3:9];F=d[9:13];b,t=d[13:]
        assert t in [b,(b-1)%10]
        assert all(get(i,z,E)==get(z,j,E)==1 for z in [*a,x,y])
        fsmall={keyz((*a,z,q)) for z in [x,y] for q in [i,j]}
        fbig={keyz((*e,x,y,q)) for e in C(a,2) for q in [i,j]}
        tsmall={keyz((*F,z)) for z in [u,v]}
        tbig={keyz((*e,u,v)) for e in C(F,3)}
        p=[(fsmall,fbig,x,y,a[0],0),(tsmall,tbig,u,v,F[0],1)]
        for params in p[::-1] if up else p:swap(*params,up)
        dz=1 if up else -1
        S[b]+=dz;V[b]+=dz;V[b-1]+=dz;V[t]+=2*dz
    moves=rows(stem,'Q')
    for r in moves:
        h,g,*d=map(int,r[1:]);assert min(h,g)>0 and len(d)==30
        assert (d[13]-d[28])%10 not in (0,1,9)
        patch(d[:15],False);patch(d[15:],True)
    target=verify(stem+'_1')
    assert target[:3]==(K,E,L) and target[-1]==n
    assert np.array_equal(V,ints(rows(stem,'M')[0][18:]))
    assert np.array_equal(S,ints(rows(stem,'P')[0][2:]))
    assert len(moves)==int(rows(stem,'M')[0][16])>0
    print(stem,len(moves),'replayed')
def bench(stem,nruns):
    M=rows(stem,'M');P=rows(stem,'P');h=list(csv.reader(open(stem+'.geom')))
    assert len(M)==len(P)==nruns==len(h)-1
    k=verify(stem+'_0');s=surface(stem+'_0')
    r=k[4]-s-np.roll(s,-1)
    for m,p,g in zip(M,P,h[1:]):
        v=ints(m[18:]);z=ints(p[2:])
        assert v.sum()==int(m[8])==len(k[0]) and int(m[9])==k[-1] and z.sum()==s.sum()
        assert abs(float(m[6])-amp(v))<1e-12 and abs(float(m[5])-amp(k[4]))<1e-12
        assert int(g[7])==0 and h[0][2]==g[2]
        assert ((v-z-np.roll(z,-1)-r)%2==0).all()
    f=stem+'_'+str(nruns);w=verify(f);p=surface(f)
    assert any(np.array_equal(np.roll(v,i),w[4]) and np.array_equal(np.roll(z,i),p) for i in range(10))
if __name__=='__main__':
    for n in names:
        qa(n+'_audit');bench(n+'_audit',1)
        for tag in sys.argv[1:]:bench(n+'_'+tag,32)
    print('All checks passed')
