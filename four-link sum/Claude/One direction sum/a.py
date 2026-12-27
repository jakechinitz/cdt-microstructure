import csv,numpy as np,itertools,sys,os,time
R=list(csv.DictReader(open('/home/claude/cdt-microstructure/quantum growth/GPT/Partial layers/main.csv')))
os.chdir('/tmp/cont');sys.path.insert(0,'/tmp/cont');sys.path.insert(0,'/home/claude/cdt-microstructure/quantum growth/GPT/Partial layers')
sites=list(itertools.product(range(2),repeat=3));t0=time.time()
E3=np.eye(3,dtype=int)
def feat(S):
    S=set(map(tuple,S));f=np.zeros(9);ad=lambda x,*d:tuple(np.add(x,sum(d)))
    for x in S:
        f[0]+=1
        for i in range(3):
            f[1]+=ad(x,E3[i]) in S
            for j in range(i):
                sq=[ad(x,E3[i]),ad(x,E3[j]),ad(x,E3[i],E3[j])];f[2]+=all(y in S for y in sq);f[4]+=ad(x,E3[i],E3[j]) in S
                k=3-i-j
        f[3]+=all(ad(x,np.array(y)) in S for y in sites);f[5]+=ad(x,E3[0],E3[1],E3[2]) in S
        for i in range(3):
            for j in range(3):
                if i!=j:
                    f[6]+=ad(x,E3[i],-E3[j]) in S   # same tick neighbours
                    f[7]+=(ad(x,E3[i]) in S) and (ad(x,E3[i],E3[j]) in S)
                    f[8]+=((ad(x,E3[i]) in S) and (ad(x,E3[j]) in S))
    f[6]/=1;return f
try:
    from cuts import sites as gs
except Exception as e: gs=sites;print('site order guessed',e)
X=[];y=[]
for r in R:
    m=int(float(r['mask']));S=[gs[i] for i in range(8) if m>>i&1];X.append(feat(S));y.append(float(r['cost']))
X=np.array(X);y=np.array(y);res={}
for nm,c in (('cells pairs squares cubes',[0,1,2,3]),('+ diagonals',[0,1,2,3,4,5,6]),('+ corners and bends',list(range(9)))):
    s,_,rk,_=np.linalg.lstsq(X[:,c],y,rcond=None);print(nm,'| largest error on 256: %.4f'%abs(X[:,c]@s-y).max(),'list',np.round(s,4).tolist(),'rank',rk);res[nm]=(c,s)
from cost2 import *
import collections
rng=np.random.default_rng(4)
def cost(cells,R=3.2): w=Web('plain','mirror',1,cells=cells,R=R);P=w.pieces();a,b=w.isok(P);return bend2(w,P,cells,0)[0],(~a).sum()+(~b).sum()
for t in range(7):
    box=(3,3,3) if t<5 else (4,3,2);p=[.3,.5,.5,.7,.8,.5,.7][t];S=[c for c in itertools.product(*map(range,box)) if rng.random()<p];C,bad=cost(S);f=feat(S);print('ragged %d cells, box %s: true %.4f |'%(len(S),box,C),' '.join('%.4f'%(f[c]@s) for c,s in res.values()),'| impossible',bad,'%.0fs'%(time.time()-t0),flush=True)
