"""History orbit simulation. One reversible root channel per event orbit."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import argparse,csv
from pathlib import Path
from math import sqrt,pi
from collections import Counter
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import simpson
from scipy.special import jv
rows=np.loadtxt(Path(__file__).with_name('history_edges.csv'),delimiter=',',skiprows=1,dtype=int).tolist()
assert __debug__
def make(rule,large=False,extra='both'):
    n=6377 if large else 174
    sizes=np.zeros(n,dtype=int)
    edges=[r for r in rows if r[1]<n]
    if extra!='both':
        assert large and extra in ('swaps','joins')
        edges=[r for r in edges if r[1]<174 or (r[2]==r[3])==(extra=='swaps')]
        mapping={x:i for i,x in enumerate(sorted(set(a for r in edges for a in r[:2])))}
        edges=[[mapping[u],mapping[v],*rest] for u,v,*rest in edges]
        n=len(mapping);sizes=np.zeros(n,dtype=int)
    counts=Counter((r[0],r[1]) for r in edges)
    if rule in ('collapsed','old_root','old_marked'):
        merged={}
        for u,v,l,h,f,g,c,a,b in edges:
            rec=merged.setdefault((u,v),[u,v,l,h,f,g,0,0,0])
            rec[7]+=a;rec[8]+=b
        edges=list(merged.values())
    bonds=[0]*n
    I=[];J=[];X=[]
    for u,v,l,h,f,g,c,a,b in edges:
        sizes[u]=l;sizes[v]=h
        bonds[u]=2*l;bonds[v]=2*h
        if rule in ('unit','old_root'):a=b=1
        if rule=='old_marked' and l<h:a*=3;b*=3
        rev=-1 if rule=='phase' and counts[u,v]>1 and c%2==0 else 1
        if rule=='direct':
            I.append(u);J.append(v);X.append(sqrt(a*b))
            continue
        m,k=(1,21) if l<h else (2,2)
        z=len(bonds);bonds.append(2*l-m)
        for count,end,r,sign in [(m,u,a,1),(k,v,b,rev)]:
            previous=z
            for j in range(1,count+1):
                s=sqrt(j*(count+1-j)/(2 if j==1 else 1))
                if rule=='budget' and j>1:s*=sqrt((m+k)/(2*(count+1-j)))
                if j==count:dst=end;s*=sign*sqrt(r)
                else:dst=len(bonds);bonds.append(bonds[z]+j)
                I.append(previous);J.append(dst);X.append(s)
                previous=dst
    assert all(sizes)
    H=sp.csr_matrix((X,(I,J)),shape=(len(bonds),)*2)
    return H+H.T,sizes,np.array(bonds)
def propagation(H,sz,bonds,steps=2048,verify=False):
    # Disjoint parity spaces. Write psi_even = a, psi_odd = -i b.
    # Then a'=-B b and b'=B^T a. Real Chebyshev basis for that evolution.
    if (H.diagonal()!=0).any():raise ValueError()
    if len(bonds)==len(sz):
        d,U=np.linalg.eigh(H.toarray())
        p=abs((np.exp(-1j*np.outer(np.linspace(0,4*pi,steps+1),d))*U[1])@U.T)**2
        return np.column_stack([p[:,1],p[:,2:20].sum(1),p[:,sz==30].sum(1),p[:,sz==40].sum(1),p[:,0],np.zeros(len(p)),p@bonds]),abs(p.sum(1)-1).max()
    A=abs(H)
    w=np.ones(len(bonds))
    for _ in range(35):
        w=A@w+w;w=w/w.max()+1e-12
    scale=max((A@w)/w)*1.00001
    del A
    H=H.tocsr()
    op=sp.diags(np.where(bonds%2,1.,-1.))@H
    assert abs(op+op.T).max()==0
    dt=4*pi/steps
    chunk=64 if len(bonds)>20000 else 256
    T=np.arange(chunk+1)*dt
    K=int(scale*T[-1]+13*(scale*T[-1])**(1/3)+23)
    alpha=2*jv(np.arange(K+1)[:,None],scale*T)
    alpha[0]*=.5
    assert abs(alpha[-4:]).max()<1e-14
    Q=np.empty((K+1,len(bonds)))
    v=np.zeros(len(bonds));v[1]=1;start=v.copy()
    S=op*(2/scale)
    N=len(sz);traces=[];err=0
    for pos in range(0,steps,chunk):
        Q[0]=v;Q[1]=(S@v)*.5
        for i in range(2,K+1):Q[i]=S@Q[i-1]+Q[i-2]
        Z=alpha.T@Q
        v=Z[-1].copy()
        Z*=Z
        err=max(err,abs(Z.sum(1)-1).max())
        p=Z[:,:N]
        val=np.column_stack([p[:,1],p[:,2:20].sum(1),p[:,sz==30].sum(1),p[:,sz==40].sum(1),p[:,0],Z[:,N:].sum(1),Z@bonds])
        traces.append(val if pos+chunk==steps else val[:-1])
    if verify:
        err_rev=np.linalg.norm(expm_multiply(-4*pi*op,v)-start)
        print('independent reverse residual',err_rev,flush=True)
        assert err_rev<1e-9
    assert err<1.e-10
    return np.vstack(traces),err
def scores(x):
    return [*x,20+10*(x[2]+2*x[3]-x[4])/sum(x[:5])]
def run(prefix):
    hd='same rearranged up30 up40 down10 unfinished bonds'.split()
    with open(prefix+'_scores.csv','x',newline='') as f,open(prefix+'_series.csv','x',newline='') as t:
        w=csv.writer(f);z=csv.writer(t)
        w.writerow(['model','boundary','dimension','sample',*hd,'closed_N','norm_err','grid_diff'])
        z.writerow(['model','boundary','gt',*hd])
        for wide in (False,True):
            for rule in (['sewn','unit'] if wide else ['sewn','collapsed','unit','phase','old_root','old_marked','direct','budget']):
                H,s,E=make(rule,wide)
                steps=4096 if rule in ('old_marked','direct') else 2048
                p,err=propagation(H,s,E,steps,rule=='sewn' and not wide)
                if rule=='sewn':ref=p
                if rule=='collapsed':
                    print('collapsed vs orbit-resolved',abs(p-ref).max())
                    assert abs(p-ref).max()<1e-9
                b='outer' if wide else 'core'
                z.writerows([rule,b,x,*row] for x,row in zip(np.linspace(0,4*pi,steps+1),p))
                mid=steps//2
                for name,y in [('pi/2',p[mid//4]),('early',p[:mid+1]),('late',p[mid:])]:
                    diff=0.
                    if y.ndim==2:
                        a=simpson(y,axis=0)/mid
                        diff=abs(simpson(y[::2],axis=0)*2/mid-a).max()
                        assert diff<1e-5,diff
                    else:a=y
                    w.writerow([rule,b,len(E),name,*scores(a),err,diff])
                    if name!='pi/2': print(rule,b,len(E),name,np.round(scores(a),6),flush=True)
                t.flush();f.flush()
if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('--prefix',required=True)
    run(par.parse_args().prefix)
