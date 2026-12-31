from weights import *
import ctypes as ct,fast
from collections import deque
fast.dll=ct.CDLL(str(here/'tally.dll'))
z=json.load(open('coeffs.json'));degrees=np.array(z['order'])
def dense_adj(A,keep):
    m={v:i for i,v in enumerate(keep)}
    return np.array([[m.get(w,i) for w in A[v]] for i,v in enumerate(keep)],np.int32)
def actual(A,W):
    h=np.ones(7)/7**.5
    for _ in range(120):
        x=np.einsum('abcd,b,c,d->a',W,h,h,h); x/=np.linalg.norm(x)
        if np.linalg.norm(h-x)<2.e-15:break
        h=x
    T={4:W}
    for i in [3,2,1,0]:T[i]=T[i+1]@h
    state=[]
    for i,row in enumerate(A):
        idx=[tuple(sorted((i,int(k)))) for k in row if k!=i]
        state.append((idx,T[len(idx)]/T[0]))
    while len(state)>1:
        choices=[]
        for i,(x,_) in enumerate(state):
            for j in range(i+1,len(state)):
                y=state[j][0];common=set(x)&set(y)
                if not common:continue
                choices.append((len(x)+len(y)-2*len(common),len(x)+len(y),i,j,sorted(common)))
        n,tot,i,j,s=min(choices)
        if n>6 or n+len(s)>8:return None
        y,B=state.pop(j);x,U=state.pop(i)
        C=np.tensordot(U,B,axes=([x.index(k) for k in s],[y.index(k) for k in s]))
        state.append(([k for k in x+y if k not in s],C))
    assert not state[0][0]
    return float(np.log(state[0][1]))
def test(A,name):
    c=fast.calc(A,np.zeros(len(A),np.int32),1)[0]
    def one(case):
        exact=actual(A,tc.tensor(1,*cases[case]))
        if exact==None:return
        terms=np.bincount(degrees,weights=c*np.array(z[case]['w']),minlength=9).cumsum()
        return [exact]+terms[3:].tolist()
    soft=one('soft')
    if soft:return dict(name=name,n=len(A),soft=soft,hard=one('hard'),only=one('only'))
def samples():
    small=json.loads((here.parent/'Label trace and geometry/trace_results.json').read_text())
    for name in ['A','B']:
        A=dual(np.array(small[name]['tets']))
        x=test(A,name)
        if x:
            for case,ref in zip(cases,['soft_J','hard','only_exclusion']):
                assert abs(np.log(small[ref][name]['Z'])-len(A)*z[case]['bulk']-x[case][0])<1.e-10
            yield x
    for j in [0,1]:
        tet,L,meta=extract(*pu.new('final',180000,j))
        for layer in range(40):
            A=dual(tet[L==layer])
            if len(A)<=25:
                x=test(A,'closed'+str(j)+'_'+str(layer))
                if x:yield x
            if len(A)>.35*meta[:,0].max():
                for root in [0,len(A)//2]:
                    q=deque([root]);found=set([root]);order=[]
                    while q and len(order)<36:
                        u=q.popleft();order.append(u)
                        for v in A[u]:
                            if v not in found:q.append(v);found.add(v)
                    for n in (36,24,16):
                        x=test(dense_adj(A,order[:n]),'patch'+str(j)+'_'+str(layer)+'_'+str(root))
                        if x:yield x;break
if __name__=='__main__':
    with open('accuracy.jsonl','x') as f:
        for x in samples():print(json.dumps(x),file=f,flush=True)
