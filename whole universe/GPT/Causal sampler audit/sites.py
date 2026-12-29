from exact import *
a=json.load(open('directed.json'))
ix={key([tuple(s) for s in v['simplices']],set(map(tuple,v['arrows'])))[0]:v['id'] for v in a}
def masks(K):
    return sorted(sum(1<<v for v in s) for s in K)
K,T=seed(3)
with open('sites.h','x') as w:
    w.write('static const int choices[][14]={\n')
    for k,L,A,e in states():
        if not e:continue
        i=ix[key(L,A)[0]]
        p=masks(K-L);q=masks(L-K)
        w.write('{'+','.join(map(str,[i,len(p)]+p+[0]*(4-len(p))+q+[0]*(8-len(q))))+'},\n')
    w.write('};\n')
