import sys,itertools,random,numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import splu
A=sys.argv[1:];sys.argv=['x'];sys.path.insert(0,'/tmp/patch');sys.path.insert(0,'/tmp/mv')
import chk;from chk import load,PERM,INV
def loops(s):
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};seen=set();out=[]
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st
            if x in seen: continue
            cyc=[]
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l
                if c0<n: b,g=s[c0,r];G=PERM[g];cyc.append((c0,r,1));x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];cyc.append((a,p,-1));x=(a,p,G[i],G[l])
            out.append(cyc)
    return out
def shape(s,w):
    n=len(s)//4;r=[];c=[];v=[];W=np.zeros((4*n,3))
    for k,((a,p),(b,g)) in enumerate(sorted(s.items())): r+=[k,k];c+=[a,n+b];v+=[-1,1];W[k]=w[a,p]
    d=sp.csr_matrix((v,(r,c)),shape=(4*n,2*n));L=(d.T@d).tolil();L[0,0]+=1;phi=splu(L.tocsc()).solve(-(d.T@W));F=W+d@phi;return F.T@F
def swap(s,w,m):
    a,p,a2,p2,k1,k2=m;s2=dict(s);b,g=s[a,p];b2,g2=s[a2,p2];q=PERM[g][p];q2=PERM[g2][p2]
    al=lambda x,y:[h for h in range(12) if PERM[h][x]==y]
    s2[a,p]=(b2,al(p,q2)[k1]);s2[a2,p2]=(b,al(p2,q)[k2]);w2=dict(w);u={(a,p):0,(a2,p2):1};R=[];Y=[]
    for cyc in loops(s2):
        co=[0,0];t=np.zeros(3)
        for x,y,z in cyc:
            if (x,y) in u: co[u[x,y]]+=z
            else: t+=z*w[x,y]
        if any(co): R.append(co);Y.append(-t)
    if not R: return None
    sol,res,rk,_=np.linalg.lstsq(np.array(R,float),np.array(Y),rcond=None)
    if rk<2 or np.abs(np.array(R)@sol-np.array(Y)).max()>1e-6: return None
    w2[a,p]=np.rint(sol[0]);w2[a2,p2]=np.rint(sol[1]);return s2,w2
import subprocess
def write(s,fn):
    f=open(fn,'w');f.write("%d\n"%(len(s)//4))
    for (a,p),(b,g) in sorted(s.items()): f.write("%d %d %d %d %d %d %d\n"%((a,p,b)+PERM[g]))
    f.close()
def moves(s):
    write(s,'tmpw');o=subprocess.run(['./lm','tmpw'],capture_output=True,text=True).stdout.split('\n');return [tuple(map(int,l.split())) for l in o if l]
def marks(s,dim):
    # box bonds carry the winding; solve for any missing by closing loops
    n=len(s)//4;Ax,By,Cz=dim;n0=Ax*By*Cz;w={}
    for (a,p),(b,g) in s.items():
        if a<n0 and b<n0:
            X=(a%Ax,a//Ax%By,a//Ax//By);d=[(p==1),(p==2),(p==3)];w[a,p]=np.array([float(X[i]+d[i]>=dim[i]) for i in range(3)])
        else: w[a,p]=None
    un=[k for k in w if w[k] is None];ix={k:i for i,k in enumerate(un)};R=[];Y=[]
    for cyc in loops(s):
        row=np.zeros(len(un));t=np.zeros(3);any_=False
        for x,y,z in cyc:
            if (x,y) in ix: row[ix[x,y]]+=z;any_=True
            else: t+=z*w[x,y]
        if any_: R.append(row);Y.append(-t)
        else: assert abs(t).max()<1e-9
    sol=np.linalg.lstsq(np.array(R),np.array(Y),rcond=None)[0];assert np.abs(np.array(R)@sol-np.array(Y)).max()<1e-6
    for k in un: w[k]=sol[ix[k]]
    return w
def strain(D,D2,N):
    e,v=np.linalg.eigh(D);h=v@np.diag(e**-.5)@v.T;E=-.5*h@(D2-D)@h;tr=np.trace(E)/3;E0=E-tr*np.eye(3);return N*np.sqrt((E0**2).sum()),N*tr
if __name__=='__main__':
    random.seed(1)
    for dim,fn in (((4,4,4),'p4x4x4'),((6,6,6),'p6x6x6')):
        s=load(fn);N=len(s)//2;w=marks(s,dim);D=shape(s,w);q=[]
        for m in moves(s):
            z=swap(s,w,m);q.append(strain(D,shape(*z),N))
        q=np.array(q);print(fn,'swaps',len(q),'strain x cells: mean square %.3f, values'%(q[:,0]**2).mean(),sorted(set(np.round(q[:,0],2))),'size part',sorted(set(np.round(q[:,1],2))))
    # irregular web: random legal swaps from many pockets at the same marks
    dim=(5,5,5);s=load('pm');w=marks(s,dim);N=len(s)//2;Xs=[]
    import collections
    for step in range(260):
        M=moves(s);random.shuffle(M);E=sum(1 for _ in loops(s))/2
        for m in M:
            z=swap(s,w,m)
            if z is None: continue
            E2=sum(1 for _ in loops(z[0]))/2
            if abs(E2-2*N)<=6 or abs(E2-2*N)<abs(E-2*N): s,w=z;break
        else: break
    M=moves(s);D=shape(s,w);q=np.array([strain(D,shape(*z),N) for z in (swap(s,w,m) for m in random.sample(M,min(60,len(M)))) if z]);nu=len(M)/N
    print('irregular web',N,'cells, bend',sum(1 for _ in loops(s))/2-2*N,'swaps per cell %.3f'%nu,'mean square strain %.3f'%(q[:,0]**2).mean(),'t needed %.1f'%(33/(nu*(q[:,0]**2).mean())))
    ev=np.linalg.eigvalsh(D);print('shape stays round? eigenvalues',np.round(ev/ev.mean(),2))
