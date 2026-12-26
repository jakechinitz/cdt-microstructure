# Algebra only. One birth: extra sheet of family a = phi_a on x_a = 0, x_k >= 0. Metric change h_ab = g_ab (phi_a + phi_b).
import sympy as sp
c=sp.Rational(1,3);A=1-c**2;B=-sp.Rational(1,3)-c**2;g=sp.Matrix(4,4,lambda i,j:A if i==j else B);gi=g.inv();x=sp.symbols('x0:4')
def einstein(h):
    H=lambda a,b:h[a,b];R=sp.zeros(4,4);up=lambda f:sum(gi[m,n]*sp.diff(f,x[m],x[n]) for m in range(4) for n in range(4));tr=sum(gi[m,n]*H(m,n) for m in range(4) for n in range(4))
    for a in range(4):
        for b in range(4):
            s=sum(gi[m,n]*(sp.diff(H(n,b),x[m],x[a])+sp.diff(H(n,a),x[m],x[b])) for m in range(4) for n in range(4));R[a,b]=(s-up(H(a,b))-sp.diff(tr,x[a],x[b]))/2
    S=sum(gi[m,n]*R[m,n] for m in range(4) for n in range(4));return (R-g*S/2).applyfunc(sp.simplify),sp.simplify(S)
f=[sp.Function('f%d'%i) for i in range(4)]
h=sp.Matrix(4,4,lambda a,b:g[a,b]*(f[a](x[a])+f[b](x[b])));G,S=einstein(h);print('full sheets, no edges: Einstein tensor zero:',G==sp.zeros(4,4))
# with edges: phi_0 depends on x0 and on the edge x1 only
p=sp.Function('p')(x[0],x[1]);h=sp.Matrix(4,4,lambda a,b:g[a,b]*(p*int(a==0)+p*int(b==0)));G,S=einstein(h)
print('one sheet with an edge along x1: Einstein tensor nonzero entries:',sum(1 for z in G if z!=0),'; without the edge it is zero:',einstein(sp.Matrix(4,4,lambda a,b:g[a,b]*(int(a==0)+int(b==0))*sp.Function("q")(x[0])))[0]==sp.zeros(4,4))
b=sp.Matrix([-1,1,0,0]);l,m=sp.Matrix([0,0,1,0]),sp.Matrix([0,0,0,1]);d=lambda u,v:(u.T*g*v)[0]
print('mismatch vector squared',d(b,b),'; along the edge',d(b,l),d(b,m),'; edge surface metric det',sp.Matrix([[d(l,l),d(l,m)],[d(m,l),d(m,m)]]).det(),'length^2 of e_l+e_m',d(l+m,l+m),'; time part of mismatch',sum(b))
