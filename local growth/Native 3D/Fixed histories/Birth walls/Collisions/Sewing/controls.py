from pairs import *
if __name__=='__main__':
    out=here/datetime.now().strftime('controls_%Y%m%d_%H%M%S_%f')
    out.mkdir()
    print(out)
    for n in [3,4,5]:
        b=Block(n,[(0,0,0,8)],40)
        # For a perfect straight-through match each omitted coordinate must
        # be reflected to itself, so d_i is twice the omitted label in Z_m.
        d=(4%b.m,)*4
        extra=(sum(d)+2*b.origin-2*b.end-3)%b.m
        L=b.end;R=L+extra
        s=Sewn(b,L,d,R)
        a=s.audit();a.update(L=L,R=R,delta=d,returned=s.wire_plan(),**s.recovery())
        assert a['returned']==4*n**3
        print(a,flush=True)
        with (out/f'align{n}.json').open('x') as f:json.dump(a,f)
        del b,s
    for d in sorted(classes(4)):
        w=History(4,39,[(0,0,0,8),(*d[:3],8)])
        z=check(w,4,34)
        assert not z['boundary_inside'] and not z['folds'] and z['chart_min']>0 and abs(z['chart_total_error'])<1e-6 and z['out'].keys()=={4}
        print(d,z['chart_min'],z['folds'],flush=True)
        with (out/'pairs_checked.jsonl').open('a') as f:print(json.dumps(dict(z,d=d)),file=f)
        del w;gc.collect()
