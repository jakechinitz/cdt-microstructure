from launch_t import *
import math,inspect
from collections import Counter,defaultdict
from itertools import combinations as C
import numpy as np
sys.path[:0]=['../Simplex without slices','../Contact bridge','../Capacity incidence']
from causal import check
from test_rule import check as paired
import degree
f=inspect.getsource(degree.degree).replace('def degree','def phase').replace('    return p','''    assert p==10
    return np.array([h[i]%10 for i in range(len(rows))])''')
env=dict(vars(degree),np=np);exec(f,env);phase=env['phase']
def verify(stem):
    path=Path(stem+'.txt')
    data=[tuple(map(int,t.split())) for t in path.read_text().splitlines()]
    winds=[(0,*map(int,t.split())) for t in Path(stem+'.wind').read_text().splitlines()]
    assert len(data)==len(winds)
    V=set();K=set();E={};L={};walls=set()
    for r,w in zip(data,winds):
        v=r[:5];V.update(v);K.add(tuple(sorted(v)))
        for (a,b),t in zip(C(range(5),2),r[5:]):
            x,y=v[a],v[b];z=w[b]-w[a]
            if x>y:x,y=y,x;z=-z;t=-t
            assert E.setdefault((x,y),t)==t and L.setdefault((x,y),z)==z
        for h in C(sorted(v),4):
            if not any(E[e] for e in C(h,2)):walls.add(h)
    T={e for e,z in E.items() if z}
    tag,sg=check(K,T)
    assert len(K)==len(data) and tag=='ok' and len({sg[e]*E[e] for e in T})==1
    assert set(Counter(s for w in walls for s in C(w,3)).values())=={2};paired(path)
    phases=phase(data)
    b=np.bincount(phases,minlength=10)
    return K,E,L,walls,b,len(V)
def rows(stem,tag):
    return [r for r in csv.reader(open(stem+'.csv')) if r[0]==tag]
def amp(x):return abs(np.fft.fft(x)[1])/sum(x)
def inspect_run(stem,expected):
    h=rows(stem,'M')
    assert len(h)==expected
    initial=verify(stem+'_0');final=verify(stem+'_'+str(expected))
    g=list(csv.reader(open(stem+'.geom')))
    assert len(g)==len(h)+1
    for r,o in zip(h,g[1:]):
        b=np.array(list(map(int,r[18:])));M,n=map(int,r[8:10])
        assert len(b)==10 and sum(b)==M and int(o[7])==0
        assert abs(float(r[5])-amp(initial[4]))<1e-12 and abs(float(r[6])-amp(b))<1e-12
        z=n*math.log(4)-.8*M-.02*(M-1024)**2
        assert abs(z-float(o[2]))<1e-6
        if int(r[2]):
            assert M==len(initial[0]) and n==initial[5] and o[2]==g[0][2] and o[7:]==g[0][7:]
            assert all((b-initial[4])%2==0)
    assert any(np.array_equal(np.roll(b,i),final[4]) for i in range(10))
    if int(h[0][2]):assert initial[3]==final[3]
    return h,initial,final
def qa(stem):
    h,a,b=inspect_run(stem,1)
    moves=rows(stem,'Q');assert len(moves)==int(h[0][16])>0
    v=a[4].copy();K=set(a[0]);sign=dict(a[1]);lift=dict(a[2])
    for t in moves:
        M,n,H,i,j,x,y,u,w,_=map(int,t[1:11])
        assert i!=j and H>=2 and M==len(K)
        # Reconstruct the intermediate by its named edge, independent of C storage order.
        star={p for p in K if x in p and y in p};assert len(star)==4
        L=set().union(*star)-{x,y};assert len(L)==4
        K-=star;K.update(tuple(sorted(L|{z})) for z in [x,y])
        k=tuple(sorted((x,y)));assert sign.pop(k)==(1 if x<y else -1);lift.pop(k)
        table={}
        for p in K:
            for q in p:
                wall=tuple(t for t in p if t!=q)
                if wall not in table:table[wall]=q
                else:
                    tip=table[wall];table[wall]=(tip,q)
        def d(a,b,E=sign):return E[a,b] if a<b else -E[b,a]
        valid={}
        for wall,(c,e) in table.items():
            if tuple(sorted((c,e))) in sign:continue
            z=d(c,wall[0])+d(wall[0],e)
            if abs(z)!=1:continue
            if z<0:c,e=e,c
            bits=[d(c,r) for r in wall]
            if set(bits)!={0,1} or any(d(r,e)!=1-d(c,r) for r in wall):continue
            if all(d(p,q)==d(c,q)-d(c,p) for p,q in C(wall,2)):
                valid.setdefault((c,e),[]).append(wall)
        assert sum(map(len,valid.values()))==H and tuple(sorted(L)) in valid[x,y]
        # Identify the precise receiver by its recorded wall.
        wall=tuple(map(int,t[11:15]))
        assert wall in valid[u,w]
        for z in [u,w]:K.remove(tuple(sorted(wall+(z,))))
        K.update(tuple(sorted(q+(u,w))) for q in C(wall,3))
        k=tuple(sorted((u,w)));sign[k]=1 if u<w else -1
        lift[k]=sign[k]*(d(u,wall[0],lift)+d(wall[0],w,lift))
        v[i]-=2;v[j]+=2
        p=4/(10*M)*sum((1-2*H/(5*(M-2)))**s*2/(5*(M-2)) for s in range(48))
        q=4/(10*M)*(1-(1-2*H/(5*(M-2)))**48)/H
        assert math.isclose(p,q,rel_tol=1.e-12)
    assert K==b[0] and sign==b[1] and lift==b[2] and list(v)==list(map(int,h[0][18:]))
    print(stem,len(moves),'verified',flush=True)
if __name__=='__main__':
    for n in names:qa(n+'_trace')
