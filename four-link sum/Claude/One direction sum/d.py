import numpy as np,scipy.sparse as sp
rng=np.random.default_rng(2);L=22;n=L**4;ix=np.arange(n).reshape((L,)*4)
def web(p):
    h=(rng.random(n)<p);x=np.full(n,-1);x[h]=n+np.arange(h.sum());M=n+h.sum();I=[];J=[];u=np.arange(n)
    nx=[np.roll(ix,-1,f).ravel() for f in range(4)]
    I+=[u[~h],u[h],x[h]];J+=[nx[0][~h],x[h],nx[0][h]]
    for f in (1,2,3):
        I.append(u);J.append(nx[f]);k=h&h[nx[f]];I.append(x[k]);J.append(x[nx[f][k]])
    I=np.concatenate(I);J=np.concatenate(J);A=sp.csr_matrix((np.ones(len(I),np.float32),(I,J)),shape=(M,M));return A+A.T,M
def ball(A,M,K=12,R=10):
    o=np.zeros(R+1)
    for s in rng.choice(M,K,replace=False):
        v=np.zeros(M,bool);v[s]=1;fr=np.array([s]);o[0]+=1
        for r in range(1,R+1):
            q=np.unique(A[fr].indices);q=q[~v[q]];v[q]=1;fr=q;o[r]+=v.sum()
    return o/K
b0=None
for p in (0.,.047,.235,.507,1.):
    A,M=web(p);o=ball(A,M);d=np.log(o[9]/o[5])/np.log(9.5/5.5);deg=np.diff(A.indptr);print('filled %.3f: events %d, busiest %d links, average %.2f | within 3 6 9 links: %s | growth power %.2f'%(p,M,deg.max(),deg.mean(),np.round(o[[3,6,9]]).astype(int).tolist(),d),flush=True)
