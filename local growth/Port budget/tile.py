"""Periodic reduction for plane-wave convergence checks. The actual operator
can be run on the entire graph. Complex arithmetic represents two real inputs."""
from nativewave import *
from scipy.sparse import csr_matrix
class Beam:
    def __init__(self,t,axis,n):
        k=np.array(axis)*2*np.pi/n
        self.om=np.linalg.norm(np.linalg.solve(F.T,k))*n/L
        self.ops=[];self.targets=[];self.transfers=[];self.weight=[]
        self.n=n;self.axis=axis
        for i,g in enumerate(t.mesh):
            idx=g.order[:,0];nb=g.adj[idx];self.weight.append(g.vol[idx])
            c=g.w.ravel()
            w=np.vstack([c[g.rev],g.w])[idx]
            x=(g.raw//3)*3
            phase=np.exp(1j*(relative(x[nb]-x[idx,None],9)@k))
            # Use physical displacements for selecting image of shifted B at the seam.
            anchor=np.indices((9,)*3).reshape(3,-1).T[np.tile(g.parent,2)]
            pos=g.pos-anchor+anchor%3
            delta=relative(anchor[nb]-anchor[idx,None],9)+anchor[idx,None]%3-anchor[nb]%3
            phase=np.exp(1j*(delta@k))
            mat=csr_matrix(((w*phase).ravel(),g.rep[nb].ravel(),np.arange(len(idx)+1)*4),shape=(len(idx),len(idx)))
            self.ops.append((diags(4*(n/L)**2/g.vol[idx])@(mat-diags(w.sum(1)))).tocsr())
            self.targets.append(np.exp(1j*(pos[idx]@k)))
            if i==0:
                alpha=1+np.exp(-1j*k).sum()
                self.u0=self.targets[0].copy()
                self.u0[len(idx)//2:]*=np.exp(-1j*k.sum()/4)*alpha.conjugate()/abs(alpha)
            else:
                T=t.T[i-1][idx].tocoo()
                aa=anchor[idx[T.row]]
                bb=last[T.col]
                delta=relative(bb-aa,9)+aa%3-bb%3
                self.transfers.append(coo_matrix((T.data*np.exp(1j*(delta@k)),(T.row,t.mesh[i-1].rep[T.col])),
                    shape=(len(idx),self.ops[i-1].shape[0])).tocsr())
            last=anchor
        self.times=[0]+t.moves+[1.05];self.a=t.a
    def solve(self,precision=None,budgeted=False):
        om=self.om
        q=self.u0.copy();p=-1j*om*q;y=1.;v=-1j*om
        results=[];steps=0
        worst=0
        for i,(start,end) in enumerate(zip(self.times,self.times[1:])):
            if i:
                T=self.transfers[i-1]
                q=T@q;p=T@p
            m=round((end-start)/.005*self.n/9)
            if budgeted:m-=[57,57,58,62,0][i]
            assert m>0
            dt=(end-start)/m
            a=self.a(np.linspace(start,end,m+1));b=self.a(np.linspace(start+dt/2,end-dt/2,m))
            Lh=self.ops[i];u=self.targets[i];w=self.weight[i]
            def report():
                d=np.sqrt(w@abs(q-y*u)**2/w.sum())/abs(y)
                return float(d)
            def force(z):
                if precision:
                    quant=lambda r:np.clip(np.rint(r*2**(precision-2)),-2**(precision-1),2**(precision-1)-1)/2**(precision-2)
                    z=quant(z.real)+1j*quant(z.imag)
                return Lh@z
            f=force(q)
            for j in range(m):
                p=p+.5*dt*a[j]*f;v=v-.5*dt*a[j]*om**2*y
                q=q+dt*p/b[j]**3;y+=dt*v/b[j]**3
                f=force(q)
                p=p+.5*dt*a[j+1]*f;v=v-.5*dt*a[j+1]*om**2*y
                worst=max(worst,report())
            results.append(report());steps+=m+1
        return dict(axis=self.axis,n=self.n,end=results[-1],stages=results,peak=worst,rounds=steps)
if __name__=='__main__':
    out=folder('scale')
    for mode,degree,width in [('bare',2,48),('harmonic',2,48),('harmonic',3,96)]:
        t=Test(9,mode,degree,width)
        r=[]
        for n in [9,12,15,18,24,30,36,45,54,72]:
            a=[Beam(t,ax,n).solve() for ax in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,1,1),(1,-1,0)]]
            r+=a;print(mode,degree,n,' '.join('%.4f'%v['end'] for v in a),flush=True)
        save(out/(mode+str(degree)+'.json'),r)
