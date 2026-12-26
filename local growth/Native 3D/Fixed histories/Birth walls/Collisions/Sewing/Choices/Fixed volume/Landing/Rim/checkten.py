from patch import *
def lookup():
    forms=json.loads(sorted(here.glob('elimination_*json'))[-1].read_text())['forms']
    return {tuple(e['nineQ']):e['free'] for e in forms}
def run():
    sols=json.loads(sorted(here.glob('integer_*.json'))[-1].read_text())['psd']
    w,keys,cnt=setup()
    free=lookup()
    g=gather(4);s=resolve(g)[0];tags=label(g,s);p=g['pi']
    out=[]
    for h,(a,b,c) in enumerate(sols):
        u=dict(zip([18,28,34,36,25,37,45,49,26.666667,36.25,39.666667],a+b+c))
        params={k:q for k,q in u.items()}
        vals=np.array([[u[k]+t**2 if f else k for k,t,f in zip(row,z['ticks'],z['free'])] for row in keys for z in json.loads(sorted(here.glob('elimination_*json'))[-1].read_text())['forms'] if tuple(row)==tuple(z['nineQ'])])
        r,area=audit(vals,cnt)
        # Change only those classes in the whole block, leaving the rest at the baseline
        new=s.copy()
        for k,j in params.items():new[(tags==k)&(g['unit']<0)]=j/9
        e,bad=check(g,new)
        print(h+1,'bent',sum(abs(r)>1.e-7),'angular',w@(r*area),'abs',w@(abs(r)*area),'bad',bad,flush=True)
        out.append(dict(i=h+1,bent=int(sum(abs(r)>1.e-7)),signed=float(w@(r*area)),absolute=float(w@(abs(r)*area)),bad=bad.tolist(),deficits=r.tolist()))
    with (here/datetime.now().strftime('ten_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(out,f)
if __name__=='__main__':run()
