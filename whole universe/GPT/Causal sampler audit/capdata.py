from exact import *
def web():
    # Stellar refine eight spatial tetrahedra through vertex 0, retaining an S^3.
    B=set(C(range(5),4))
    for v in range(5,13):
        q=min(f for f in B if 0 in f)
        B.remove(q)
        B.update(tuple(sorted((*s,v))) for s in C(q,3))
    K=set()
    for t in range(4):
        for f in B:
            for j in range(4):
                K.add(tuple(sorted([13*t+x for x in f[:j+1]]+[13*((t+1)%4)+x for x in f[j:]])))
    T={e for s in K for e in C(s,2) if e[0]//13!=e[1]//13}
    e=(0,13);m=52
    old={s for s in K if e in C(s,2)}
    new={tuple(sorted((set(s)-{i})|{m})) for s in old for i in e}
    J=K.difference(old)|new;U=(T-{e})|{(0,m),(13,m)}
    assert check(K,T)[0]==check(J,U)[0]=='ok'
    print(len(K),len(old),len(new),len(facets(old,2)),len(facets(new,2)))
    return K,old,new
if __name__=='__main__':
    with open('cap.h','x') as f:
        for tag,L in zip(('start','before','after'),web()):
            f.write('static int '+tag+'[][5]={\n')
            for s in sorted(L):f.write('{'+','.join(map(str,s))+'},\n')
            f.write('};\n')
