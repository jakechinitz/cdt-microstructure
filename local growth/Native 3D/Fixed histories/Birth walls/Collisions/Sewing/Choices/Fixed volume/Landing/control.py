from rerun import *
def test():
    out=[]
    for mode in ('claude','bounded','boundedMin','near'):
        R=tableset(mode)
        counts=[2,2,0,0,0,0,0,1,0,1]
        V,A,C=tables(R,0)
        # Two different allocations of the same total wait. One walk is
        # 4-5-6-4-5-6-4. Another is 4-6-5-4-6-5-4. Every width is visited.
        w0=91*64+61*216;w1=152*125
        assert w0==w1
        r=dict(rule=mode,D=356,V=w0+counts@V,angular=counts@A)
        print(r);out.append(r)
        # Verify short window by explicit generation of ordered transitions
        # and individual dwell lengths via dynamic recursion on remaining volume.
        T=info(R,0,136,125,.001)
        s=measure(T,0,136,125,.001,'both','action')[0]
        edges={v:[] for v in widths}
        for k,x in enumerate(R):
            for n,m in [(x['n'],x['m']),(x['m'],x['n'])]:
                edges[n].append((m,V[k],C[k]+A[k]))
        Z=[]
        def visit(n,D,vol,c,e):
            if n==4 and abs(vol-64*D)<=17+1e-8:Z.append((c,e))
            for m,v,a in edges[n]:
                for t in range(D-34-(34 if m!=4 else 0)+1):
                    visit(m,D-34-t,vol-n**3*t-v,c+a,e+int(n==4))
        visit(4,136,17000,0.,0)
        l,e=np.array(Z).T
        assert abs(logsumexp(l)-s['logZ'])<1.e-8
        assert abs(e@np.exp(l-s['logZ'])-s['episodes'])<1.e-8
        r.update(ordered=len(Z),delta=abs(logsumexp(l)-s['logZ']))
    csvout(folder/datetime.now().strftime('control_%Y%m%d_%H%M%S.csv'),out)
if __name__=='__main__':test()
