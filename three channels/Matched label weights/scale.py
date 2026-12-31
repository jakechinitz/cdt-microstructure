from summary import *
def scale():
    d={}
    for name in ('16_1','16_2','32_1','32_2','H1','H2','H3','H4'):
        rows=load(name)
        assert len(rows)==(80 if name.startswith('32') else 20)
        per=sum(r['W'] for r in rows)/sum(r['N'] for r in rows)
        d[name]={c:[float(-z[c]['bulk']-v) for v in per[i:i+6]] for c,i in [('soft',0),('hard',6),('only',12)]}
    return d
if __name__=='__main__':
    for k,v in scale().items():print(k,'soft orders 3-8', np.round(v['soft'],6),'hard',round(v['hard'][-1],6))
