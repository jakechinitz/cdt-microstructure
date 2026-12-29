from driver import *
def read_v(p):
    with p.open('rb') as f:buf=f.read(800000)
    k=buf.index(b'"pent"')
    return {int(i):t for i,t in json.loads(buf[buf.index(b'{',buf.index(b'"vtime"')):buf.rindex(b'}',0,k)+1]).items()}
def probe(n):
    p=archive/n/'pilot.json'
    q=archive/n/'archive/810800.json'
    cfg=json.loads((archive/n/'cfg.json').read_bytes())
    g=Geometry(arrays(p))
    d=json.loads(p.read_bytes());r=d['extra']['cdt4_engine']['rng_state'];k4=d['extra']['born_k4'];b=d['next_vid']
    rng,stats=g.step((*CP[:2],k4,*CP[3:]),g.info()['N4'],cfg['seed'],'' if n.endswith('B') else r)
    h,v,a=g.pack()
    v=dict(v.tolist());old=read_v(q)
    items=sorted((k-b,t,v.get(k)) for k,t in old.items() if b<=k<h[1])
    print(n,h[1]-b,len(items),sum(1 for i,t,u in items if t==u),items[:10])
if __name__=='__main__':
    for n in ['C40','C40B','C15','C15B']:probe(n)
