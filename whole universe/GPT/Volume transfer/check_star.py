from check import *
def surface(stem):
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    p=phase(data);b=np.zeros(10,int)
    for t,r in zip(p,data):
        v=r[:5];s=set()
        for (u,w),l in zip(C(v,2),r[5:]):
            if l:s.add(u if l>0 else w)
        if len(s)==1:b[t]+=1
    return b
def test(n):
    stem=n+'_test';K,E,L,ws,B,N=verify(stem+'_0')
    end=verify(stem+'_1')
    def sign(x,y):return E[(x,y)] if x<y else -E[y,x]
    def lift(x,y):return L[(x,y)] if x<y else -L[y,x]
    P=surface(stem+'_0')
    t=rows(stem,'S')
    for line in t:
        M,nv,H,m,i,j,k,l,*f=map(int,line[1:])
        assert M==len(K) and nv==N and len({i,j,k,l})==4
        star={s for s in K if m in s};assert len(star)==8
        u=set().union(*star)-{m}
        wall=tuple(sorted(x for x in u if not sign(m,x)));assert len(wall)==4
        apex=u-set(wall);assert len(apex)==2
        K-=star;K.update(tuple(sorted((*wall,z))) for z in apex)
        for x in u:
            e=tuple(sorted((x,m)));del E[e];del L[e]
        pool=defaultdict(list)
        for s in K:
            for x in s:
                g=tuple(z for z in s if z!=x)
                if not sign(g[0],g[1]) and all(sign(x,y)==sign(x,g[0])!=0 for y in g) and all(sign(a,b)==0 for a,b in C(g,2)):pool[g].append(x)
        accepted={g:v for g,v in pool.items() if len(v)==2 and sign(g[0],v[0])==-sign(g[0],v[1])}
        assert len(accepted)==H and wall in accepted and tuple(f) in accepted
        tips=accepted[tuple(f)]
        for x in tips:
            K.remove(tuple(sorted((*f,x))))
            K.update(tuple(sorted((*g,x,m))) for g in C(f,3))
        for x in f+tips:
            e=tuple(sorted((x,m)));sg=1 if m<x else -1
            E[e]=sg*sign(f[0],x) if x in tips else 0
            L[e]=sg*lift(f[0],x) if x!=f[0] else 0
        P[i]-=3;P[k]+=3;B[i]-=3;B[j]-=3;B[k]+=3;B[l]+=3
    assert K==end[0] and E==end[1] and L==end[2] and len(t)>0
    assert list(B)==list(map(int,rows(stem,'M')[0][18:]))
    assert any(np.array_equal(np.roll(P,i),surface(stem+'_1')) for i in range(10))
    print(stem,len(t),'exact',flush=True)
if __name__=='__main__':
    for n in names:test(n)
