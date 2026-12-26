"""Reversible four-way test. Run python -B four_way.py --prefix repeat for fresh files."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import argparse,csv
from pathlib import Path
from math import sqrt,pi
import numpy as np
from scipy import sparse as sp
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import simpson
from four_cell import blocks
assert __debug__
path=Path(__file__).with_name('four_graph.csv')
G=np.loadtxt(path,delimiter=',',skiprows=1,dtype=int)
rules=['root','one_budget','reversible_entropy','per_link_0.5','partial_cell_0.5','partial_cell_1']
def model(rule,graph='core',depth=210):
    wide=graph=='outer'
    matched=graph.startswith('match')
    chosen=int(graph[5:]) if matched else None
    pen=float(rule.split('_')[-1]) if rule.startswith('partial') else 0
    slope=.5 if rule=='per_link_0.5' else 0
    n=6377 if wide else 174
    size=np.zeros(n,dtype=int)
    for u,v,N,M,a,b in G:
        if v<n:size[u]=N;size[v]=M
    assert np.all(size)
    diag=list((size*2-40)*slope)
    I=[];J=[];X=[]
    def node(d):
        diag.append(d);return len(diag)-1
    def hop(i,j,w):
        I.append(i);J.append(j);X.append(w)
    if pen:
        box=blocks(pen)[:2*depth,:2*depth]
        bi,bj=np.nonzero(np.triu(box,1))
        bx=box[bi,bj].tolist()
    count=0
    for u,v,N,M,a,b in G.tolist():
        if v>=n:continue
        if matched and (u,v) not in [(0,1),(1,2),(1,3),(1,chosen)]:continue
        count+=1
        if rule=='direct':
            hop(u,v,1);continue
        m,h=(1,21) if M>N else (2,2)
        fixed=2*N-m-40
        junction=node(slope*fixed+pen*(2*m))
        # Edges on a given side share an end. In the marked comparison,
        # internal route orbits couple to endpoints with sqrt(incidence).
        for end,k,inc in [(u,m,a),(v,h,b)]:
            mult=sqrt(inc) if graph=='marked' else 1.
            if rule=='equal_ends' and k==21:mult/=sqrt(42)
            if rule=='mirror' and M>N:mult*=sqrt(42) if k==1 else 1/sqrt(42)
            if k==21 and pen:
                offset=len(diag)
                diag.extend(box.diagonal().tolist())
                I.extend((bi+offset).tolist());J.extend((bj+offset).tolist());X.extend(bx)
                hop(junction,offset,sqrt(21/2))
                hop(offset+1,end,sqrt(21)*mult)
                continue
            last=junction
            for j in range(k):
                dst=end if j+1==k else node(slope*(fixed+j+1)+pen*2*(k-j-1))
                strength=sqrt((j+1)*(k-j))
                if rule=='reversible_entropy':
                    strength*=(m+h)/(2*k)
                    if j==0:strength*=sqrt(2.**(-k)/(2.**(-m)+2.**(-h)))
                elif j==0:strength/=sqrt(2)
                elif rule=='one_budget':strength*=sqrt((m+h)/(2*(k-j)))
                hop(last,dst,strength*(mult if dst==end else 1.))
                last=dst
    A=sp.csr_matrix((X,(I,J)),shape=(len(diag),)*2)
    H=A+A.T+sp.diags(diag,dtype=float)
    assert abs(H-H.T).max()==0
    return H.tocsr(),size,count
def evolve(H,size,times,check=False):
    # Bound spectrum by a positive-vector row bound on |H|. Evaluate exp(-iHt)
    # with Chebyshev recurrence. Keep every endpoint and check full state at Tmax.
    P=abs(H)
    w=np.ones(H.shape[0])
    for l in range(25):
        y=P@w+w
        w=y/y.max()+1e-13
    radius=max((P@w)/w)*1.00001
    del P
    z=radius*times
    K=int(z[-1]+16*z[-1]**(1/3)+32)
    a=jv(np.arange(K+1)[:,None],z[None,:])*2
    a[0]/=2
    assert abs(a[-6:]).max()<1e-14
    a[2::4]*=-1;a[1::4]*=-1
    v=np.zeros(len(w));v[1]=1
    init=v.copy()
    u=np.zeros_like(v)
    re=u.copy();im=u.copy()
    end=np.empty((K+1,len(size)))
    B=H*(2/radius)
    for k,row in enumerate(a):
        end[k]=v[:len(size)]
        if k%2:im+=v*row[-1]
        else:re+=v*row[-1]
        u,v=v,B@v-u
        if k==0:v*=.5
    state=re+1j*im
    norm=abs(np.vdot(state,state)-1)
    assert norm<1e-10,norm
    if check:
        err=np.linalg.norm(expm_multiply((1j*times[-1])*H,state)-init)
        print('independent reversal error',err,flush=True)
        assert err<1e-9
    def endpoint(k):
        return (a[:k:2].T@end[:k:2])**2+(a[1:k:2].T@end[1:k:2])**2
    p=endpoint(K+1)
    assert np.max(abs(p[-1]-abs(state[:len(size)])**2))<1e-11
    closed=p.sum(1)
    assert closed.max()<=1+1e-10
    out=np.array([p[:,1],p[:,size==20].sum(1)-p[:,1],p[:,size==30].sum(1),p[:,size==40].sum(1),p[:,0],1-closed]).T
    return out,norm
def metrics(p):
    stay,swap,g30,g40,down,inc=p
    return [*p,10*(g30+2*g40-down)/(1-inc),g30+g40-down]
def run(prefix):
    headers=['same','other20','up30','up40','down10','unfinished','closed_delta_N','up_minus_down']
    variants=[(r,'core') for r in rules+['equal_ends','mirror','direct']]+[(r,'outer') for r in ['root','direct']]+[('root','marked')]+[('root','match'+str(j)) for j in range(20,25)]
    with open(prefix+'_traces.csv','x',newline='') as tf,open(prefix+'_scores.csv','x',newline='') as sf:
        trace=csv.writer(tf);scores=csv.writer(sf)
        trace.writerow(['rule','graph','gt',*headers[:6]])
        scores.writerow(['rule','graph','sample',*headers,'dimension','routes','norm_error'])
        for rule,g in variants:
            factor=8 if (rule=='reversible_entropy' or g=='marked') else (1 if g=='outer' else 2)
            t=np.linspace(0,4*pi,1024*factor+1)
            H,s,c=model(rule,g)
            p,e=evolve(H,s,t,rule=='root' and g=='core')
            if rule.startswith('partial'):
                A,_,_=model(rule,g,170)
                diff=abs(p-evolve(A,s,t)[0]).max()
                print('depth 170 vs 210 max difference',diff,flush=True)
                assert diff<1e-8
            trace.writerows([rule,g,x,*vals] for x,vals in zip(t[::factor],p[::factor]))
            report=[]
            mid=512*factor
            for name,a in [('pi/2',p[mid//4]),('early',p[:mid+1]),('late',p[mid:])]:
                if a.ndim==2:
                    vals=simpson(a,axis=0)/mid
                    diff=abs(vals-simpson(a[::2],axis=0)*2/mid).max()
                    print('quadrature',diff,flush=True)
                    assert diff<1e-5
                else:vals=a
                row=metrics(vals)
                scores.writerow([rule,g,name,*row,H.shape[0],c,e])
                report.append(tuple(round(float(z),7) for z in [row[2]+row[3],row[4],row[5],row[6]]))
            tf.flush();sf.flush()
            print(rule,g,H.shape[0],report,flush=True)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--prefix',required=True)
    run(arg.parse_args().prefix)
