"""Shared configurations. Dimensionless time, exact symmetry and shell reduction."""
from history_sim import rows, propagation, scores, np, sp, pi, sqrt, simpson, Path, argparse, Counter,csv
import json
D=json.loads(Path(__file__).with_name('present_graph.json').read_text())
C=D['C'];F=D['holes'];close={p:d for p,d,c in D['close']}
second={(p,q):l for p,q,l in D['second']}
aut={};sz={}
for u,v,l,h,f,g,*_ in rows:
    aut[u]=f;aut[v]=g;sz[u]=l;sz[v]=h
def model(bound,rule):
    tagged=rule.startswith('tag')
    stage=[2,6,12] if 'broad' in rule else [2,6,6,6]
    def keep(v,join):
        return v<174 or bound=='outer' or (bound=='joins' and join) or (bound=='swaps' and not join)
    js=[r for r in D['joins'] if keep(r[1],True)]
    ws=[r for r in D['swaps'] if keep(r[1],False)]
    ix={x:i for i,x in enumerate(sorted({z for r in js+ws for z in r[:2]}))}
    size=np.array([sz[x] for x in ix])
    bonds=list(2*size)
    I=[];J=[];X=[]
    def edge(a,b,w):
        assert abs(bonds[a]-bonds[b])==1
        I.append(a);J.append(b);X.append(w)
    def node(k):
        bonds.append(k)
        return len(bonds)-1
    actual={};links=set()
    def one(p):
        if p not in actual:
            a=actual[p]=node(F[p]);d=close[p]
            edge(a,ix[d],sqrt(aut[d]/C[p]))
        return actual[p]
    for u,v,p,q,c in js:
        if tagged:
            start=node(F[p]);end=node(F[q])
            edge(ix[u],start,sqrt(aut[u]/c))
            edge(end,ix[v],sqrt(aut[v]/c))
        else:start=one(p);end=one(q)
        i=start;k=0
        for n in stage:
            for j in range(n):
                k+=1
                t=end if k==20 else node(F[p]+k)
                w=sqrt((n-j)*(j+1))
                if 'flat' in rule:w=1.
                if 'budget' in rule:w/=sqrt(n-j)
                if 'fast' in rule:w=sqrt(k*(22-k))
                edge(i,t,w);i=t
    for u,v,h,p,q,s,t,c in ws:
        if tagged:
            hub=node(F[h])
            for x in [u,v]:
                mid=node(F[h]+1)
                edge(ix[x],mid,sqrt(2*aut[x]/c))
                edge(mid,hub,sqrt(2))
        else:
            if h not in actual:actual[h]=node(F[h])
            for y in [p,q,s,t]:
                if (h,y) in links:continue
                links.add((h,y))
                w=sum(sqrt(C[h]*C[y])/z for z in second[h,y])
                edge(actual[h],one(y),w)
    A=sp.csr_matrix((X,(I,J)),shape=(len(bonds),)*2)
    H=A+A.T
    assert H.nnz==2*len(X)
    return H,size,np.array(bonds),len(js),len(ws),actual
def run(prefix):
    with open(prefix+'_scores.csv','x',newline='') as f,open(prefix+'_series.csv','x',newline='') as g:
        w=csv.writer(f);s=csv.writer(g)
        hd='same rearranged up30 up40 down10 unfinished bonds'.split()
        w.writerow(['model','boundary','dimension','sample',*hd,'closed_N','norm_err','grid_diff','start_norm2'])
        s.writerow(['model','boundary','gt',*hd])
        for b,r in [('core','shared'),('core','tag'),('outer','shared'),('outer','tag'),('swaps','shared'),('joins','shared'),('core','broad'),('outer','broad'),('core','budget'),('outer','budget'),('core','fast'),('outer','fast')]:
            H,N,E,nj,nw,idx=model(b,r)
            norm2=H[1].multiply(H[1]).sum()
            print(b,r,'classes',len(N),'dim',len(E),'joins',nj,'swaps',nw,'start norm2',norm2,flush=True)
            steps=1024 if r!='fast' else 2048
            P,err=propagation(H,N,E,steps,verify=b=='core' and r=='shared')
            s.writerows([r,b,x,*row] for x,row in zip(np.linspace(0,4*pi,steps+1),P))
            m=steps//2
            for name,y in [('pi/2',P[m//4]),('early',P[:m+1]),('late',P[m:])]:
                diff=0
                if y.ndim==2:
                    a=simpson(y,axis=0)/m
                    diff=abs(simpson(y[::2],axis=0)*2/m-a).max()
                    assert diff<1.e-4,diff
                else:a=y
                w.writerow([r,b,len(E),name,*scores(a),err,diff,norm2])
                if name!='pi/2':print(name,np.round(scores(a),7),flush=True)
            f.flush();g.flush()
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--prefix',required=True)
    run(arg.parse_args().prefix)
