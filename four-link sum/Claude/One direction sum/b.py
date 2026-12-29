import csv,numpy as np,itertools,sys,os,time
R=list(csv.DictReader(open('/home/claude/cdt-microstructure/quantum growth/GPT/Partial layers/main.csv')))
sys.path.insert(0,'/home/claude/cdt-microstructure/quantum growth/GPT/Partial layers')
sites=list(itertools.product(range(2),repeat=3))
# order of bits in the table: found by checking it against the geometry below
import re;src=open('/home/claude/cdt-microstructure/quantum growth/GPT/Partial layers/cuts.py').read();print(re.findall(r'sites ?=.*',src))
C=np.zeros(256)
for r in R: C[int(float(r['mask']))]=float(r['cost'])
bit={s:i for i,s in enumerate(sites)};phi=C.copy()
for b in range(8):
    for m in range(256):
        if m>>b&1: phi[m]-=phi[m^(1<<b)]
canon=[m for m in range(1,256) if all(min(sites[i][a] for i in range(8) if m>>i&1)==0 for a in range(3))]
# consistency: a shifted pattern must have the same term
bad=0
for m in range(1,256):
    S=[sites[i] for i in range(8) if m>>i&1];mn=np.min(S,0);T=sum(1<<bit[tuple(np.subtract(s,mn))] for s in S);bad=max(bad,abs(phi[m]-phi[T]))
print('largest mismatch between shifted patterns %.1e'%bad)
EB=np.zeros(256)
for m in range(256): EB[m]=sum(phi[T] for T in canon if T&m==T)
np.savetxt('/tmp/sum1/blocks.txt',EB)
def cost_list(S):
    S=set(S);lo=np.min(list(S),0)-1;hi=np.max(list(S),0)+1;t=0
    for p in itertools.product(*[range(lo[a],hi[a]) for a in range(3)]):
        m=sum(1<<i for i,s in enumerate(sites) if (p[0]+s[0],p[1]+s[1],p[2]+s[2]) in S);t+=EB[m]
    return t
if __name__=='__main__':
    os.chdir('/tmp/cont');sys.path.insert(0,'/tmp/cont');from cost2 import *
    rng=np.random.default_rng(9);t0=time.time()
    for box,p in (((3,3,3),.3),((3,3,3),.5),((3,3,3),.7),((3,3,3),.9),((4,3,2),.5),((4,3,3),.5),((4,4,2),.6),((5,3,2),.5),((4,4,3),.5)):
        S=[c for c in itertools.product(*map(range,box)) if rng.random()<p];w=Web('plain','mirror',1,cells=S,R=3.2);P=w.pieces();a,b=w.isok(P);c=bend2(w,P,S,0)[0];print('box %s, %d events: full geometry %.5f  list %.5f  difference %.1e  impossible %d  %.0fs'%(box,len(S),c,cost_list(S),c-cost_list(S),(~a).sum()+(~b).sum(),time.time()-t0),flush=True)
