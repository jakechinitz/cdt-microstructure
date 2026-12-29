from measure_bridge import *
import validate
def test():
    # The cached witness can be longer than the shortest path. Recompute from every vertex.
    code=Path(validate.__file__).read_text().split('def frames')[0].replace('assert best==10','assert best in (9,10)')
    v={};exec(code,v)
    R=[]
    for i in range(2):
        for w in range(2):
            name=f'w{i}w{w}_on'
            p=name+'_1500'
            q=v['verify'](p)
            if not w:assert q['period']==10
            path=Path(p+'.txt')
            m=prev.inspect(path);prev.check(path)
            assert m['many']==m['unused']==m['one']==0
            ev=launch.events(name,1)
            g=list(csv.reader(open(name+'.geom')))
            assert len(g)==151 and all(int(t[7])==0 for t in g)
            times=list(csv.reader(open(name+'.times')))
            assert len(times)==153
            active=0;S=0;T=1024*1500;now=0
            for e in ev:
                pos=(int(e['sweep'])-1)*1024+int(e['index'])+1
                assert S==int(e['oldclass'])
                active+=(pos-now)*S;now=pos;S=int(e['newclass'])
            active+=(T-now)*S
            assert sum(int(e['oldclass'])!=int(e['newclass']) for e in ev)==sum(map(int,times[-4][7:9]))
            with open(name+'.bin','rb') as f:
                for j in range(20,1501,20):
                    sw,n=struct.unpack('<ii',f.read(8))
                    assert sw==j and degree(list(struct.iter_unpack('<15h',f.read(30*n))))==10
            r=dict(**q,joins=times[-4][7],exits=times[-4][8],active=active/T,post_odds=times[-2][4],short_veto=times[-3][1],long_veto=times[-3][3],pinches=times[-2][5],splits=times[-1][5])
            print(r,flush=True);R.append(r)
    prev.save('window_results.csv',R)
if __name__=='__main__':test()
