from pilot import *
def run_check(n):
    stem=n+'_qa1'
    K,E,L,W,V,N=verify(stem+'_0')
    initial=K,E,L
    for line in rows(stem,'Q'):
        x,y,v,k=map(int,line[1:5]);a,b=map(float,line[5:7]);cuts=ints(line[7:]).reshape(-1,4)
        H,A,B=collapse(K,E,L,x,y)
        assert len(K)-len(H)==k
        u={minus(t,y) for t in K if y in t and x not in t}
        obj=object.__new__(Parent);obj.K=H;obj.E=A;obj.L=B;obj.T={e for e,z in A.items() if z}
        obj.Q={i:[t for t in H if i in t] for i in (x,v)}
        obj.G={i:Link({minus(t,i) for t in g}) for i,g in obj.Q.items()}
        for j,part,logp in [(x,u,a),(v,{keyz(t) for t in cuts},b)]:
            G=obj.G[j];q=G.template(part)
            assert abs(math.log(G.probability(q,k))-logp)<1e-8
            assert obj.screen(j,q,k)=='possible'
            if j==x:assert obj.restore(x,y,q,label(L,x,y))==(K,E,L)
            else:
                K,E,L=obj.restore(v,y,q,0)
                assert collapse(K,E,L,v,y)==(H,A,B)
                assert verify_data(K,E,L)=='ok'
    target=verify(stem+'_1')
    assert target[:3]==(K,E,L)
    assert N==target[-1] and len(initial[0])==len(K)
    print(n,len(rows(stem,'Q')),'replayed',flush=True)
if __name__=='__main__':
    for n in names:run_check(n)
