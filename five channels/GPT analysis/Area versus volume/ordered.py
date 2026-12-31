"""Supplement after seeing initial 16k results. Exact lower bound by incidence at h=1."""
from checked import *
from scipy.sparse import coo_matrix
rows=[]
for k,(size,j,sw,file) in enumerate(inputs()):
    for i,(sl,t) in enumerate(slices(file)):
        # Rebuild dual adjacency via distinct triangle incidence.
        lookup=defaultdict(list)
        for idx,v in enumerate(t.tolist()):
            for abc in combinations(v,3):lookup[abc].append(idx)
        a,b=np.array(list(lookup.values())).T
        mat=coo_matrix((np.ones(len(a)),(a,b)),shape=(len(t),len(t))).tocsr()
        g=mat+mat.T
        assert np.all(g.sum(1)==4)
        # Preserve the original tie order (omitted vertex 0,1,2,3).
        dual=np.empty((len(t),4),int)
        for u,v in zip(a,b):
            for left,right in ((u,v),(v,u)):
                omit=next(k for k,x in enumerate(t[left]) if x not in t[right])
                dual[left,omit]=right
        g=csr_matrix((np.ones(4*len(t)),dual.ravel(),np.arange(0,4*len(t)+1,4)),shape=g.shape)
        lab,names=surfaces(g,np.random.default_rng(20261229+100+k*3+i))
        for mask,name in zip(lab.T,names):
            here=mask[a]!=mask[b]
            surface=np.array(list(lookup.keys()))[here]
            oncut=np.unique(surface)
            assert np.array_equal(np.intersect1d(t[mask],t[~mask]),oncut)
            nstar=np.isin(t,oncut).any(1).sum()
            nface=len(np.unique(np.r_[a[here],b[here]]))
            n=len(t)
            lower=nstar*(math.sqrt(2)/12)/(2*len(surface)*(math.sqrt(3)/4))
            rows.append(dict(size=size,slot=j,sweep=sw,layer=sl,cut=name,nf=len(surface),n=n,
                             star=nstar/n,face=nface/n,vonly=(nstar-nface)/n,bound=lower))
write('ordered.csv',rows)
