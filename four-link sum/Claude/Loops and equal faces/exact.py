import sympy as sp, itertools
def rep(name,L3):
    s={e:sp.Integer(1) for e in itertools.combinations(range(5),2)}
    for e in L3:s[e]=sp.Integer(3)
    S=lambda i,j:sp.Integer(0) if i==j else s[min(i,j),max(i,j)]
    G=lambda V:sp.Matrix(len(V)-1,len(V)-1,lambda i,j:(S(V[0],V[i+1])+S(V[0],V[j+1])-S(V[i+1],V[j+1]))/2)
    print('==',name,'16*area^2:',{2*(a*b+b*c+c*a)-a*a-b*b-c*c for t in itertools.combinations(range(5),3) for a,b,c in [[S(t[0],t[1]),S(t[1],t[2]),S(t[0],t[2])]]})
    g=G(range(5));print(' det',g.det(),'4-volume^2*576 =',g.det(),' eig',[round(float(sp.re(x)),4) for x in g.eigenvals(multiple=True)])
    n={}
    for v in range(5):
        V=[u for u in range(5) if u!=v];h=G(V);d=h.det();print('  cell without',v,'det',d,'space-like' if d>0 else 'light-like' if d==0 else 'time-like')
    # boost at triangles between space-like cells, from gradients (inverse Gram)
    gi=g.inv();B={i+1:sp.Matrix(4,1,lambda r,c:1 if r==i else 0) for i in range(4)};B[0]=-sum((B[i] for i in range(1,5)),sp.zeros(4,1))
    ip=lambda a,b:(B[a].T*gi*B[b])[0]
    for a,b in itertools.combinations(range(5),2):
        if ip(a,a)<0 and ip(b,b)<0:
            c=ip(a,b)/sp.sqrt(ip(a,a)*ip(b,b));print('  two space-like cells',a,b,'cosh boost',sp.nsimplify(c),' boost',sp.N(sp.acosh(abs(c)),15),' ln2',sp.N(sp.log(2),15),'same side' if c<0 else 'opposite sides')
rep('A: one long edge',[(0,1)])
for L in ([(0,1),(0,2)],[(0,1),(2,3)]):rep('two long edges %s'%L,L)
