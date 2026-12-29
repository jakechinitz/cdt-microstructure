from results import *
def term(v):
    return np.fft.fft(v)[1]/sum(v)
def parts(P,B):
    S=P+np.roll(P,-1);R=B-S
    assert np.all(R%2==0)
    return S,R
def read_input(stem):
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    B=phase(data)
    # Count positive, zero or negative contribution simplex by simplex.
    by=np.zeros((10,3),int)
    for r,k in zip(data,B):
        t=[(x,y) for (x,y),s in zip(C(r[:5],2),r[5:]) if s]
        walls=sum(all(v in e for e in t) for v in r[:5])
        by[k,walls]+=1
    P=surface(stem)
    S,R=parts(P,by.sum(axis=1))
    assert np.array_equal(R,by[:,0]-by[:,2])
    return P,by.sum(axis=1)
def checkall():
    out=[]
    for n in names:
        P,B=read_input(n+'_trace_0');S,R=parts(P,B)
        assert sum(R)>0
        for tag in ['shortP','shortBase','shortNew','longNew']:
            stem=n+'_'+tag
            v=decoded(stem,'M');p=decoded(stem,'P')
            for i,r in enumerate(v):
                b=np.array(list(map(int,r[18:])));q=P if not p else np.array(list(map(int,p[i][2:])))
                s,l=parts(q,b)
                if tag=='shortP':assert np.array_equal(R,l)
                if tag.endswith('New'):assert np.array_equal(S,s)
                out.append(dict(run=n,tag=tag,trial=i,M=sum(b),walls=sum(q),residual=sum(l),spatialMove=abs(abs(term(q))-abs(term(P))),residualMove=abs(abs(term(l))-abs(term(R))),netMove=abs(abs(term(b))-abs(term(B)))))
        print(n,'fraction from wall incidence',sum(S)/sum(B))
    for tag in ['shortP','shortBase','shortNew','longNew']:
        group=[t for t in out if t['tag']==tag]
        print(tag,*(round(np.sqrt(np.mean([t[k]**2 for t in group])),5) for k in ['spatialMove','residualMove','netMove']))
    save('split.csv',out)
if __name__=='__main__':checkall()
