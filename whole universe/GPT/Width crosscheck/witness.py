from read_histories import *
from itertools import combinations as C
sys.path[:0]=['../Simplex without slices','../Contact bridge','../Capacity incidence']
from causal import check
from test_rule import check as pair
import degree
class Frame:
    def read_text(self):return data
for path in sorted((root/'Long mixed run/data').glob('thin_*.bin')):
    bytime={int(row[0]):list(map(int,row[5:])) for row in csv.reader(open(path.with_suffix('.vol')))}
    with path.open('rb') as f:
        while hdr:=f.read(8):
            sw,n=struct.unpack('<ii',hdr)
            r=np.frombuffer(f.read(n*30),'<i2').reshape(n,15)
            if sw<34000 or min(bytime[sw])!=16:continue
            z=signed_vol(r)
            assert np.array_equal(z,bytime[sw]) and degree.degree(r.astype(int).tolist())==10
            data='\n'.join(' '.join(map(str,t)) for t in r)
            pair(Frame())
            K=set();E={}
            for t in r.astype(int).tolist():
                K.add(tuple(sorted(t[:5])))
                for (u,v),d in zip(C(t[:5],2),t[5:]):
                    if v<u:u,v,d=v,u,-d
                    assert E.setdefault((u,v),d)==d
            tag,sign=check(K,{e for e,d in E.items() if d})
            assert tag=='ok' and len(K)==n and len({s*E[e] for e,s in sign.items()})==1
            print(path.name,sw,n,z,'period ten, signed cone and paired incidence checks passed')
            sys.exit(0)
raise RuntimeError('no witness')
