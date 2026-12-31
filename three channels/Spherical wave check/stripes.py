from fixed import *
def getbits(L,amp,random):
    target=amp*inputs(L)['positive']
    if random:rank=np.random.default_rng(313+L).random((20,L,L)).argsort(axis=0)
    else:rank=np.arange(20)[:,None,None]
    bits=np.where(rank<10+target,1,-1)
    assert np.allclose(bits.mean(0),target/10)
    return bits
def check(L,amp,random,c=(20,3)):
    g=getbits(L,amp,random)
    p,v=mesh(L,g,c)
    h,B,vol=read(p,v,L,c)
    assert np.allclose(h*np.sqrt(2),g.mean(0))
    info=fit(h,B)
    print(L,random,amp,round(info['ss'][0],7),round(info['ss'][2],7),info['gain'],guard.mem(),flush=True)
    return dict(L=L,amp=amp,random=random,count=len(v),volume=vol,fit=info,H=h,B=B)
def main():
    rows=[]
    for L in [6,10]:
        for random in [False,True]:
            for amp in [0,1,-1,2,-2]:
                guard.gate()
                path=here/f'stripe_{L}_{int(random)}_{amp}.json'
                if path.exists():r=json.loads(path.read_bytes())
                else:
                    r=check(L,amp,random)
                    put(path,r)
                rows.append(r)
    print('Complete',len(rows))
if __name__=='__main__':
    job=guard.limit()
    main()
