from pulse import *
def probe(o,rule,at,kind='q',mult=1):
    n=15;seed=1201;prep=Update(coeff())
    ref=json.loads((root/'local_20261226_123148_413664'/(rule+'.json')).read_text())[at-1]
    g=prep(np.zeros((n,)*3,bool),settings)
    masks=list(fronts(n,seed,rule))
    for i in range(at-1):g=prep(masks[i],settings)
    assert ref['inputs']==len(g.pos)
    z=np.zeros((2,len(g.pos)))
    z[int(kind=='p'),ref['at']]=1.
    old=z.copy()
    base=[propagate(g,old,i,mult) for i in range(at,6)]
    growing=[];jumps=[]
    for i in range(at,6):
        if i<5:
            g,z=move(g,z,prep,masks[i-1])
        data=propagate(g,z,i,mult)
        jumps.append(data[0]['H']/(growing[-1][-1]['H'] if growing else base[0][0]['H']))
        growing.append(data)
    if kind=='q' and move is original_move:
        assert abs(growing[0][0]['norm']/base[0][0]['norm']-ref['packets'])<1e-8
    d=dict(n=n,seed=seed,rule=rule,kind=kind,stage=at,which=ref['at'],mult=mult,control=base,active=growing,jumps=jumps)
    save(o/(rule+str(at)+kind+'x'+str(mult)+'.json'),d)
    print(rule,at,kind,mult,np.round(jumps,4),'ratio %.5g peak %.6f'%(growing[-1][-1]['H']/base[-1][-1]['H'],growing[-1][-1]['peak']),flush=True)
original_move=move
if __name__=='__main__':
    o=out('spikes')
    for r in ['threshold','seed']:
        for at in [4,3,1]:
            probe(o,r,at)
        probe(o,r,4,'p')
        probe(o,r,4,'q',2)
