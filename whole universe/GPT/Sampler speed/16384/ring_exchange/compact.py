from belt import *
import inspect
# Start with geometry in all four directions. Keep the spatial partition.
# Enforce that every cut spatial vertex belongs to a single simple equator.
def proposed(A,d,S,x,P):
 L,W,_,_=side(A,d,S,x)
 for f,l,I,_,F in getcuts(A,d,S,x,84):
    if l<.1*len(L):continue
    yield {i for i,v in enumerate(P) if W[v][0] in I}
 rng=np.random.default_rng(177)
 J=defaultdict(set);K=defaultdict(list)
 for i,a in enumerate(P):
    for v in a:K[a-{v}].append(i)
 for u,v in K.values():J[u].add(v);J[v].add(u)
 for seed in range(750):
    i=int(rng.integers(len(P)));todo=[i];seen={i}
    for j in todo:
        ns=sorted(J[j]-seen);rng.shuffle(ns);todo.extend(ns);seen.update(ns)
    yield set(todo[:int(rng.uniform(.04,.31)*len(P))])
src=inspect.getsource(belts)
exec(src[:src.index(' rng=')]+' for a in proposed(A,d,S,x,P):\n    '+src[src.index('b=set(todo)'):].replace('b=set(todo)','b=set(range(len(P)))'))
if __name__=='__main__':
 exec(open(home/'belt.py').read().split("if __name__=='__main__':")[1].replace('belt.txt','compact.txt').replace(" for t in times","if True:\n for t in times"))
