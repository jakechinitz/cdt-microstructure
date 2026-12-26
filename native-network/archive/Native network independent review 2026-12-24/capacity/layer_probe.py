from beginning_audit import *
def test(s):
    V,q,f,_=point(web(s))
    A=np.array([[int(p in a) for a in f] for p in q])
    y=np.linalg.lstsq(A,list(q.values()),rcond=None)[0]
    return np.linalg.norm(A@y-list(q.values()))<1e-6
if __name__=='__main__':
    keep=[i for i,s in enumerate([*L.values(),*M.values(),*B.values()]) if test(s)]
    print(keep)
    for i in keep[1:5]:
        print(i,'links',Counter(ix[j] for k,j in swaps[ids[i]]),'up',Counter(ix[j] for k,r,j in up[ids[i]] if ix[j] in keep))
    p,l=matrices(True)
    for h in (.05,.2,1):
        a=np.einsum('i,ijk->jk',[.26893,.514,-h,-2*h],p)[:,keep]
        u,d,v=np.linalg.svd(a,full_matrices=False)
        print(h,d,'resid start=1',np.linalg.norm(a[:,0]+a[:,1:]@np.linalg.lstsq(a[:,1:],-a[:,0],rcond=None)[0]))
    for i in keep[5:]:
        print(i,'sources',Counter(ix[k] for k,v in up.items() for f,r,j in v if ix[j]==i))
