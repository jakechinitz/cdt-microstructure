from isolate import *
def scan():
    short=[Q(sys.argv[1]) if len(sys.argv)>1 else Q(3,4),Q(4,3)]
    for x in short:
        worst=100;bad=0
        for spans in combinations(range(1,13),4):
            try:worst=min(worst,engine.shape((0,*spans),x)[0])
            except (ValueError,np.linalg.LinAlgError,AssertionError):bad+=1
        print('q6',x,'bad out of 495',bad,'smallest valid eigenvalue',worst)
    res=[]
    for d,n in [(None,1)]+sorted(classes(4).items()):
        B=[o] if d is None else [o,(*d[:3],8)]
        mult=64*n//(1 if not d or not any(d) else 2)
        w=History(4,39,B)
        stats=aggregate(w,34)
        row={'d':d,'mult':mult,'a':evaluate(stats,short[0]),'b':evaluate(stats,short[1])}
        print(row,flush=True)
        res.append(row)
        del stats,w;gc.collect()
    for k in ['a','b']:
        v=[r['mult']*math.exp(r[k]['angular']) for r in res]
        print(k,'one',125/64*v[0]**2,'two repeated only',216/64*v[1]**2,'all two',216/64*sum(v[1:])**2,'different only',216/64*sum(v[2:])**2,'repeat share',v[1]/sum(v[1:]))
    with (here/datetime.now().strftime('compare_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(res,f,indent=2)
if __name__=='__main__':
    pairs.ext=engine.length=fix
    scan()
