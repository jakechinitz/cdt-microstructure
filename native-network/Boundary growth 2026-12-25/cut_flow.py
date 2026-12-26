"""Direct integer ledger for a four-neighbour refinement, independent of its profile convolution."""
from collections import Counter, defaultdict
from math import comb
import csv
from bridge import counts

def audit(m,seed,meshes,steps,hist):
    y,facets=counts(m,seed,True)
    inc=Counter()
    for axes,base in facets:
        offsets=[0]
        for j in axes: offsets += [v | (1<<j) for v in offsets]
        for off in offsets:
            for j in axes:
                if not off & (1<<j): inc[base|off, j]+=1
    assert sum(inc.values())==32*len(facets)
    stars=defaultdict(lambda:[0,0,0,0])
    for (x,j),w in inc.items():
        a=stars[x]; b=stars[x|(1<<j)]
        a[1]+=1; a[3]+=w; b[0]+=1; b[2]+=w
    assert len(stars)==2*sum(comb(m-1,i) for i in range(5))
    layers=[Counter() for t in range(m+1)]
    for x,(di,do,si,so) in stars.items():
        layers[x.bit_count()][di,do,si,so]+=1
        assert stars[((1<<m)-1)^x]==[do,di,so,si]
    totals=Counter()
    old=old_edges=nm=0
    for t,layer in enumerate(layers):
        c=Counter()
        for (di,do,si,so),n in sorted(layer.items()):
            d=6*(so-si)
            c['events']+=n; c['old_edges']+=di*n; c['edges']+=do*n
            c['old_flags']+=6*si*n; c['flags']+=6*so*n
            c['positive']+=n*max(d,0); c['negative']+=n*max(-d,0)
            if di==do==4:
                c['balanced']+=n; c['active44']+=n*(d!=0)
                c['positive44']+=n*max(d,0)
                c['negative44']+=n*max(-d,0)
            hist.writerow((m,seed,t,di,do,si,so,d,n))
        assert old==c['old_flags'] and old_edges==c['old_edges']
        assert c['flags']==(y[t] if t<m else 0)
        assert c['flags']-old==c['positive']-c['negative']
        if (m,seed,t) in meshes:
            assert meshes[m,seed,t]==(c['flags'],c['edges']);nm+=1
        steps.writerow([m,seed,t]+[c[a] for a in cols])
        if 0<t<m: totals.update(c)
        old=c['flags'];old_edges=c['edges']
    assert totals['positive']==totals['negative']
    return [m,seed,nm]+[totals[a] for a in cols]+[totals['positive44']/totals['positive']]

cols='events balanced active44 old_edges edges old_flags flags positive negative positive44 negative44'.split()
if __name__=='__main__':
    with open('bridge_mesh.csv') as f:
        meshes={(int(r['m']),int(r['seed']),int(r['t'])):(int(r['flags']),int(r['points'])) for r in csv.DictReader(f)}
    with open('cut_flow.csv','x',newline='') as f, open('cut_layers.csv','x',newline='') as g, open('cut_events.csv','x',newline='') as h:
        summary,steps,hist=map(csv.writer,(f,g,h))
        summary.writerow(['m','seed','meshes']+cols+['fraction_positive44'])
        steps.writerow(['m','seed','t']+cols)
        hist.writerow('m seed t indegree outdegree incoming_incidence outgoing_incidence delta_flags events'.split())
        hits=0
        for m,seed in [(m,31) for m in [5,6,8,10,12,16,20]]+[(20,s) for s in [32,33,34]]:
            row=audit(m,seed,meshes,steps,hist)
            hits+=row[2];summary.writerow(row); print(row,flush=True)
        assert hits==len(meshes)
