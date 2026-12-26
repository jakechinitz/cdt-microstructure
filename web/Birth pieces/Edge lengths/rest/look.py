from rest import *
p=R(4,30,[(0,0,0,8)]);t=p.hi
def allrule(sign):
    sp=np.zeros(len(p.E));ch=0
    for q,(a,b) in enumerate(p.E):
        r=p.paths(a,b,sign)
        if r is None: # cut-off end
            sp[q]=p.sp[q];continue
        v=np.array(sorted(r[1]))@n3;sp[q]=(v.mean(0)**2).sum();ch+=(not p.free[q]) and abs(sp[q]-p.sp[q])>1e-9
    return sp,ch
def test(sp):
    l=(sp+p.T**2/9)[p.pi];g=np.linalg.eigvalsh(np.array(gv(jnp.array(l))));h=np.linalg.eigvalsh(np.array(gv(jnp.array((sp-p.T**2/9)[p.pi]))));return g[:,0],h
for nm,sg in (('fewest for every pair',-1),('most for every pair',1)):
    sp,ch=allrule(sg);g,h=test(sp);print(nm,'| ordinary pairs changed',ch,'| not real imaginary',(g<1e-9).sum(),' real',((h[:,1]<1e-9)|(h[:,0]>-1e-9)).sum(),'smallest %.3f'%g.min())
# the bad pieces under B
x,_,_=p.rule(-1);sp=p.sp.copy();sp[p.fi]=x;g,h=test(sp);bad=np.nonzero((g<1e-9)|(h[:,1]<1e-9)|(h[:,0]>-1e-9))[0]
seen={}
for q in bad:
    v=p.P[q][0];k=(tuple(t[a]-t[v[0]] for a in v),round(g[q],3),round(h[q,1],3));seen.setdefault(k,[]).append(q)
for k,L in seen.items():
    q=L[0];v=p.P[q][0];print('bad',len(L),'ticks',k[0],'eig',k[1:]);
    for z,(i,j) in enumerate(PR):
        e=p.pi[q,z];a,b=p.E[e];F=p.paths(a,b,-1);M=p.paths(a,b,1);print('    %d-%d ticks %d %s space^2 %.3f | fewest %d %s  most %d %s'%(i,j,p.T[e],'left' if p.free[e] else 'ord ',sp[e],F[0],[tuple(int(c) for c in d) for d in F[1]],M[0],[tuple(int(c) for c in d) for d in M[1]]))
