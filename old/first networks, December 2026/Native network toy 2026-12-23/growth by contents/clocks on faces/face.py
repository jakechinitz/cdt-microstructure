import pickle
src=open('/tmp/begin/proj.py').read().split("print('5!*12^5")[0];exec(src)
def inc(s):
    P,t=points(s);pl=sorted(set(P.values()));ix_={p:i for i,p in enumerate(pl)};K=sorted(s);M_=np.zeros((len(pl),len(K)))
    for j,k in enumerate(K):
        for p in facepts(P,s,k): M_[ix_[p],j]=1
    return M_,np.array([2-t[p]/2 for p in pl]),pl,K
def dead(s):
    M_,q,_,_=inc(s);x=np.linalg.lstsq(M_,q,rcond=None)[0];return abs(M_@x-q).max()>1e-8
print('A. forced to zero: 20 cells %d of %d, 30 cells %d of %d'%(sum(map(dead,L1.values())),len(L1),sum(dead(s) for c,s in n2.items()),len(n2)),'| start',dead(next(iter(L0.values()))))
def rest(s): M_,q,_,_=inc(s);f=M_.T@q;return abs(q).max()<1e-9,abs(f).max()<1e-9,np.linalg.matrix_rank(M_),len(q),f
f0_,cl,mv_,up_,ent_=pickle.load(open('/tmp/lock/small.pkl','rb'))
for nm,G_ in (('flat 16',{0:f0_}),('26 cells, torus',cl),('20 cells, sphere',L1),('30 cells, sphere',n2),('flat 54',{0:load('/tmp/exact/f3x3x3')}),('54+pocket',{0:load('/tmp/exact/p3x3x3')}),('irregular a5',{0:load('/tmp/irr/a5')}),('irregular g1',{0:load('/tmp/irr/g1')})):
    r=[rest(s) for s in G_.values()];print('B. %-17s webs %3d | rest by points %d, by faces %d | independent clocks per point %.2f'%(nm,len(r),sum(x[0] for x in r),sum(x[1] for x in r),np.mean([x[2]/x[3] for x in r])),'| largest face sum %.1f'%max(abs(x[4]).max() for x in r))
