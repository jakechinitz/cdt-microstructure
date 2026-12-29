"""Look for actual closed paths by joining rational causal chords in each piece."""
from strict import *
from scipy.sparse.csgraph import connected_components
from itertools import combinations_with_replacement
from functools import lru_cache
@lru_cache(None)
def local(sig,m,only):
    s=np.array(sig).reshape(5,5);D=1-2*(s!=0)-np.eye(5,dtype=int)
    a,b=np.column_stack(np.nonzero(s==1))[0]
    v=np.array([np.bincount(q,minlength=5) for q in combinations_with_replacement(range(5),m) if len(set(q))<5])
    dot=v@D@v.T;d=np.diag(dot)
    score=v@(D[:,b]-D[:,a])
    i,j=np.where(((d[:,None]+d[None,:]-2*dot)>=only)&(score[:,None]<score[None,:]))
    return v,i,j
def search(stem,m,only=0,savepath=False):
    p,sg,f,_,_=mesh(stem);f=f.astype(int)
    nodes={};V=[];A=[];B=[];W=[]
    for z,part in enumerate(p):
        v,i,j=local(tuple(sg[z].ravel()),m,only)
        ids=[];w=[]
        for h in v:
            key=tuple(sorted((int(part[k]),int(h[k])) for k in np.flatnonzero(h)))
            if key not in nodes:nodes[key]=len(nodes);V.append(key)
            ids.append(nodes[key]);w.append(f[z,list(part).index(key[0][0])])
        ids=np.array(ids);w=np.array(w)
        A.append(ids[i]);B.append(ids[j]);W.append(w[j]-w[i])
    a,b,w=map(np.concatenate,[A,B,W]);n=len(nodes)
    lift=3
    i=np.concatenate([a+q*n for q in range(lift)])
    j=np.concatenate([b+(w+q)*n for q in range(lift)])
    ok=(j>=0)&(j<lift*n)
    adj=sp.csr_matrix((np.ones(int(ok.sum()),dtype=bool),(i[ok],j[ok])),shape=(n*lift,n*lift))
    count,cc=connected_components(adj,directed=True,connection='strong')
    print(stem,m,only,n,adj.nnz,'largest SCC',max(np.bincount(cc)),flush=True)
    if savepath and count!=lift*n:
        from collections import deque
        best=None
        for x in range(n*lift):
            q=deque([x]);prev={x:None};dist={x:0}
            while q:
                r=q.popleft()
                if best and dist[r]+2>=len(best):break
                for y in adj.indices[adj.indptr[r]:adj.indptr[r+1]]:
                    if y==x:
                        path=[x]
                        while r is not None:path.append(r);r=prev[r]
                        best=path[::-1];q.clear();break
                    if y not in prev:prev[y]=r;dist[y]=dist[r]+1;q.append(y)
        assert best
        print('shortest path in lift',len(best)-1,flush=True)
        with open(stem+'_closed.csv','x',newline='') as out:
            writer=csv.writer(out);writer.writerow(('piece','from0','from1','from2','from3','from4','to0','to1','to2','to3','to4'))
            for x,y in zip(best,best[1:]):
                for z,part in enumerate(p):
                    X=dict(V[x%n]);Y=dict(V[y%n])
                    if not (set(X)|set(Y))<=set(part):continue
                    if f[z,list(part).index(min(Y))]-f[z,list(part).index(min(X))]!=y//n-x//n:continue
                    writer.writerow([z]+[X.get(k,0) for k in part]+[Y.get(k,0) for k in part]);break
                else:raise RuntimeError()
    return count!=lift*n
if __name__=='__main__':
    for s in sys.argv[1:]:
        for m in (2,3,4,5):
            if search(s,m):
                search(s,m,1);break
