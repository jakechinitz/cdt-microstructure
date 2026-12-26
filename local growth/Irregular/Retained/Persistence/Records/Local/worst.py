from verify import *
from scipy.linalg import svdvals
def operator(c,g,H):
    s=np.sqrt(g.vol)
    links=csr_matrix((g.w.ravel(),g.adj.ravel(),np.arange(0,4*len(s)+1,4)),shape=(len(s),len(s)))
    P=diags(1-g.w.sum(1)/160/g.vol)+diags(1/s)@links@diags(1/s)/160
    a=H;b=P@H;out=c[0]*a+c[1]*b
    for coeff0 in c[2:]:
        a,b=b,2*(P@b)-a;out+=coeff0*b
    return out
def worst(rule,c):
    n=7;op=Update(coeff());a=op(np.zeros((n,)*3,bool),settings)
    b=op(next(fronts(n,1201,rule)),settings)
    ia,ib,children,owner=route_counts(a,b)
    H=np.zeros((len(ib),len(ia)));H[np.flatnonzero(ib),np.flatnonzero(ia)]=1.
    H[children[:,:,None],owner[:,None,:]]=split_matrix()
    Z=operator(c,b,H)
    x=np.sqrt(a.vol/a.vol.sum());y=np.sqrt(b.vol/b.vol.sum())
    T=polar.dense(a,b);u,s,v=np.linalg.svd(T-np.outer(y,y@T),full_matrices=False)
    Q=u[:,:-1]@v[:-1]+np.outer(y,x)
    sv=svdvals(Z)
    return dict(vis_min=sv[-1],vis_max=sv[0],max_hidden_fraction=1-sv[-1]**2,
        relative_constant=np.linalg.norm(Z@x-y),worst_vs_pinned=svdvals(Q-Z)[0])
if __name__=='__main__':
    d=json.loads((directory/sys.argv[1]).read_text());c=np.array(d['actual'])
    o=out('worst')
    for r in ('threshold','seed'):
        info=worst(r,c);print(r,info);save(o/(r+'.json'),info)
