"""Dry checks only. No Monte Carlo steps performed."""
from grow_fresh32 import *
import io
from unittest.mock import patch
def test():
    q=preflight()
    t=np.array([target('ramp',i) for i in range(16001)])
    assert (t[::2]==np.arange(16000,32001,2)).all() and (t[1::2]==t[2::2]).all()
    assert attempts(t[0])==28160 and attempts(t[-1])==56320
    assert all(target(l,k)==32000 for l,n in PLAN[1:] for k in (1,n))
    print('PASS ramp and proposal counts',t[[0,1,2,8000,15999,16000]])
    try:endpoint()
    except RuntimeError as e:assert 'missing completion record' in str(e)
    else:raise AssertionError('early launch')
    p=max(p for p in (OUT/'measurement').glob('block_*') if (p/'verified.json').exists())
    sw=int(p.name[6:]);X,streams,gen=old.load(p,sw)
    assert [x['id'] for x in X]==[0,1] and len(set(streams))==2
    print('PASS early launch blocked, both 40-layer geometries restored and audited at',sw)
    row=dict(sweeps=200000,k4=K,slots=[d.state(x) for x in X])
    done=dict(end=200000,cumulative=280000,cp=list(FIXED)+[16000.],gates='short',long='long')
    def fopen(path,*args,**kwargs):return io.BytesIO(b' '*24000+json.dumps(row).encode()+b'\n')
    with patch.object(Path,'exists',return_value=True),patch('grow_fresh32.read',side_effect=[done,read(p/'verified.json')]),patch('grow_fresh32.lines',side_effect=[range(40),range(10)]),patch.object(d,'sha',side_effect=['short','long']),patch.object(Path,'open',fopen),patch.object(old,'load',return_value=(X,streams,gen)) as restored:
        assert endpoint()[1]==streams
        restored.assert_called_once_with(END,200000)
    print('PASS synthetic final handoff')
    for n in [5000,20000]:
        data=np.broadcast_to([32000,24000],(n,2,2)).copy()
        a=monitoring(data,n,None)
        assert a['volume_ok'] and all(x['ok'] for x in a['inner'])
        data[:,0,0]+=2
        b=monitoring(data,2*n,a)
        assert not b['volume_ok'] and len(b['between'])==2
        json.dumps(b)
    class Recorder:
        def __init__(self,i):self.i=i;self.calls=[]
        def step(self,cp,a,seed,rng):
            assert cp[:4]==tuple(q['cp'][:4]) and a==attempts(int(cp[4]))
            assert seed==SEEDS[self.i] and rng==(streams[self.i] if not self.calls else 'mock')
            self.calls.append(cp)
            return 'mock',np.zeros((7,3),dtype=np.int64)
        def counts(self):
            z=int(self.calls[-1][-1])
            return [40,0,0,0,z+23000,z,23000]
        def info(self):return X[self.i]['g'].info()
    for i in range(2):
        for label,n in PLAN:
            for j in (4,n):
                g=Recorder(i)
                rng,c,stats=do4(dict(g=g),SEEDS[i],streams[i],label,j)
                assert [x[0] for x in c]==[target(label,k) for k in range(j-3,j+1)]
    print('PASS both stream selections, fixed action, volume and ratio diagnostics, current slots',capacity())
if __name__=='__main__':test()
