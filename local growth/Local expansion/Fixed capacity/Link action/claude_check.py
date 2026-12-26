"""Reanalyse the rounded data in Free webs 2026-12-26 / One rule / outputs.txt. No new Regge simulations."""
import numpy as np
from itertools import combinations
from predict import out,save
def audit(n,y):
    n=np.array(n);y=np.array(y)
    def fit(select,order):
        return np.polyfit(1/n[select],y[select],order)[-1]
    def leave(order):
        vals=[fit(list(sub),order) for sub in combinations(range(len(y)),len(y)-1)]
        return [min(vals),max(vals)]
    return dict(n=n.tolist(),ratios=y.tolist(),linear=fit(slice(None),1),quadratic=fit(slice(None),2),
        omit_linear=leave(1),omit_quadratic=leave(2),ascending=bool(np.all(np.diff(y)>=0)))
if __name__=='__main__':
    d=out('claude')
    for tag,y in [('blur',[1.0046,.9852,.9778,.9838,.9793]),('relax',[.9017,.9159,.9302,.9448])]:
        r=audit(range(3,len(y)+3),y);save(d/(tag+'.json'),r);print(tag,r)
