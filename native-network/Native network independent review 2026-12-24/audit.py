"""Independent checks of trajectory endpoints and every sampled time boundary."""
from pilot import trace,out,BASE
from growth import rot,inv,unpack
import json,math,hashlib,statistics as st
def cross(raw,other):
    # Label the B half-ports 4*b+q. Follow a bond across the boundary via B.
    def links(v):
        return [4*(b//12)+rot[b%12][i%4] for i,b in enumerate(v)]
    x,y=links(raw),links(other)
    origin={b:i for i,b in enumerate(y)}
    assert len(origin)==len(x)==len(set(x))
    target=[origin[b] for b in x]
    frames=[[inv[other[target[i]]%12][rot[a%12][p]] for p in range(4)] for i,a in enumerate(raw)]
    score=0
    for i,j in enumerate(target):
        assert target[j]==i
        if i>j:continue
        q=frames[i] if i==j else [frames[j][p] for p in frames[i]]
        assert q[i%4]==i%4
        score+=3 if q==[0,1,2,3] else 1
    return score
def independent_ball(g,i):
    seen={i}
    result=[1]
    for _ in range(8):
        seen=seen.union(*(set(g[j]) for j in seen))
        result.append(len(seen))
    return result
if __name__=='__main__':
    assert trace(out/'after_only.jsonl')==[trace(out/'check.jsonl')[-1]]
    print('Replay matches unmodified terminal state, including RNG words.')
    for seed in (24121,24122):
        common=None
        for bits in (2,3,4,5):
            f=out/f'seed{seed}_b{bits}.jsonl'
            frames=trace(f)
            if common is None:common=frames[0]
            assert frames[0]==common
            assert [o['w'] for o in frames]==list(range(24,825,100))
            results=json.loads(f.with_suffix('.growth.json').read_text())
            assert len(results)==9
            for o,v in zip(frames,results):
                assert v['summary']['sweep']==o['w']
                assert all(t['components']==1 for t in v['slices'])
                scores=sum(cross(a,b) for a,b in zip(o['ports'],o['ports'][1:]+[o['ports'][0]]))
                assert scores==o['time3']
                if o['w'] in (24,824):
                    g,_=unpack(o['ports'][0])
                    expected=[st.mean(a) for a in zip(*(independent_ball(g,i) for i in range(len(g))))]
                    assert expected==v['slices'][0]['mean_cells'][:9]
            print(seed,bits,'six %.4f -> %.4f, prepared %.4f -> %.4f, other %.4f -> %.4f, ball5 %.2f -> %.2f, error %.5f -> %.5f'%tuple(q['summary'][key] for key in ('six','six_prep_A','six_other_A','ball5','origin_error') for q in (results[0],results[-1])))
        print('Paired start digest',hashlib.sha256(json.dumps(common,sort_keys=True).encode()).hexdigest())
    print('All histories matched their paired starts. All 864 slice graphs connected. All 864 variant B boundaries verified. First and last slice-0 curves checked with independent set expansion.')
