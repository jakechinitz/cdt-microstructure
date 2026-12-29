from validate import *
class Mesh:
    def __init__(self,data):self.data=data
    def read_text(self):return '\n'.join(' '.join(map(str,t)) for t in self.data)
def inspect_parent(K,E,L,V,x,y):
    def d(a,b,G):return G[a,b] if a<b else -G[b,a]
    def im(z):return x if z==y else z
    def potential(z):return d(x,y,L) if z==y else 0
    def merge(k):return keyz(map(im,k))
    keep=[k for k in K if x not in k or y not in k]
    new=set(map(merge,keep));assert len(new)==len(keep)
    T={};W={}
    for a,b in E:
        u,v=im(a),im(b)
        if u==v:continue
        t=E[a,b];w=L[a,b]+potential(a)-potential(b)
        if u>v:u,v=v,u;t=-t;w=-w
        assert T.setdefault((u,v),t)==t and W.setdefault((u,v),w)==w
    edges={e for e,l in T.items() if l}
    label,sg=check(new,edges)
    if label!='ok':return str(label)
    if len({sg[e]*T[e] for e in edges})!=1:return 'orientation'
    walls={f for k in new for f in C(k,4) if edges.isdisjoint(C(f,2))}
    if set(Counter(q for f in walls for q in C(f,3)).values())!={2}:return 'pair'
    data=[(*k,*(T[e] for e in C(k,2))) for k in new]
    paired(Mesh(data));p=phase(data)
    phases={merge(k):V[k] for k in keep}
    origin={(phases[k]-j)%10 for k,j in zip([tuple(t[:5]) for t in data],p)}
    if len(origin)!=1:return 'rephase'
    return 'ok'
if __name__=='__main__':
    candidates=list(csv.DictReader(open('contract.csv')));output=[]
    for n in names:
        s=n+'_audit_0';K,E,L,_,_,_=verify(s)
        data=[tuple(map(int,t.split())) for t in Path(s+'.txt').read_text().splitlines()]
        V={keyz(row[:5]):int(b) for row,b in zip(data,phase(data))}
        for r in candidates:
            if r['start']==n and 10<=int(r['simplices'])<=14:
                r['status']=inspect_parent(K,E,L,V,int(r['x']),int(r['y']));output.append(r)
        print(n,Counter(r['status'] for r in output if r['start']==n),flush=True)
    with open('parents.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=output[0]);w.writeheader();w.writerows(output)
