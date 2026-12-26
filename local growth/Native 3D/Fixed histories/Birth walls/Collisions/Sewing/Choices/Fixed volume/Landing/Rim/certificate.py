from shift import *
A=(10,16,39.666667,49,10,36.25,45,26.666667,37,10)
B0=(18,28,34,39.666667,10,16,18,10,16,10)
def identify(g):
    q=label(g,resolve(g)[0]);pi=g['pi'];T=g['T']
    left=defaultdict(list);right=defaultdict(list)
    for k,row in enumerate(pi):
        a=tuple(q[row])
        if a==A:left[int(row[2])].append(k)
        if a==B0:right[int(row[3])].append(k)
    both=sorted(left.keys()&right.keys())
    print('width',g['n'],'A',len(left),'B',len(right),'common',len(both),flush=True)
    if not both:return
    j=both[len(both)//2]
    z=dict(n=g['n'],common=len(both),A_only=len(left)-len(both),B_only=len(right)-len(both),edge=g['edges'][j].tolist(),simplices=[])
    for k in [left[j][0],right[j][0]]:
        row=pi[k];f=g['V'][k]
        form=dict(points=f.tolist(),ticks=g['tt'][f].tolist(),ids=row.tolist(),unit=(g['unit'][row]>=0).tolist(),nine_q=q[row].tolist(),seed=g['seed'][row].tolist())
        z['simplices'].append(form)
    return z
def factors():
    x,y,z=sp.symbols('x y z')
    out=[]
    for f,t in [(A,[0,1,2,6,7]),(B0,[0,3,4,5,6])]:
        M=sp.zeros(5)
        for h,(k,l) in enumerate(ij):
            v=f[h]
            M[k,l]=M[l,k]={26.666667:x,36.25:y,39.666667:z}.get(v,int(v)-(t[l]-t[k])**2)
        P=sp.Matrix(D.astype(int))
        H=-P*M*P.T
        print('det(18G)',sp.factor(H.det()),flush=True)
        out.append(sp.factor(H.det()))
    assert out==[-288*(z-9)**2,-288*z*(z-24)]
if __name__=='__main__':
    factors()
    with (here/datetime.now().strftime('certificate_%Y%m%d_%H%M%S.jsonl')).open('x') as f:
        for n in map(int,sys.argv[1:]):
            print(json.dumps(identify(gather(n))),file=f,flush=True);gc.collect()
