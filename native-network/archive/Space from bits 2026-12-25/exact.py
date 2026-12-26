import mpmath as mp, sympy as sp
mp.mp.dps=40
p=mp.mpf(2)*10**5;e=mp.mpf('0.2056')
R={'A same steps':(lambda r:(1-mp.mpf(1)/(2*r))**2,lambda r:mp.mpf(1),lambda r:mp.mpf(1)),
   'B same everywhere':(lambda r:1-1/r,lambda r:1/(1-1/r),lambda r:1/(1-1/r)),
   'C equivalence':(lambda r:1-1/r,lambda r:1/(1-1/r),lambda r:mp.mpf(1))}
for n,(N,G,S) in R.items():
    rm,rp=p/(1+e),p/(1-e);A=mp.matrix([[1/N(rm),-1/(S(rm)*rm**2)],[1/N(rp),-1/(S(rp)*rp**2)]]);s=mp.lu_solve(A,mp.matrix([1,1]));E2,L2=s[0],s[1]
    def g(t):
        u=((1/rm+1/rp)+(1/rm-1/rp)*mp.cos(t))/2;r=1/u;F=(E2/N(r)-1-L2/(S(r)*r*r))/G(r)
        return mp.sqrt(L2)/(S(r)*r*r)/mp.sqrt(F)*r*r*(1/rm-1/rp)/2*mp.sin(t)
    v=2*mp.quad(g,[mp.mpf('1e-12'),mp.pi/2,mp.pi-mp.mpf('1e-12')])-2*mp.pi
    print('%-18s Mercury %.2f arcsec per century (seen: 43.0)'%(n,42.98*v/(3*mp.pi/p)))
# one budget: q = 1 - a/r - H^2 r^2 with rule C. Does it solve Einstein's equations with Lambda = 3H^2?
t,r,th,ph,a,H=sp.symbols('t r theta phi a H',positive=True);X=[t,r,th,ph]
def test(q,name,gr,gs):
    g=sp.diag(-q,gr,gs*r**2,gs*r**2*sp.sin(th)**2);gi=g.inv()
    Ga=[[[sum(gi[i,l]*(sp.diff(g[l,j],X[k])+sp.diff(g[l,k],X[j])-sp.diff(g[j,k],X[l])) for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
    Ric=sp.Matrix(4,4,lambda j,k:sp.simplify(sum(sp.diff(Ga[i][j][k],X[i])-sp.diff(Ga[i][j][i],X[k])+sum(Ga[i][i][l]*Ga[l][j][k]-Ga[i][k][l]*Ga[l][j][i] for l in range(4)) for i in range(4))))
    print(name,'left over in Einstein\'s equations with Lambda = 3H^2:',[sp.simplify(Ric[i,i]/g[i,i]-3*H**2) for i in range(4)])
q=1-a/r-H**2*r**2
test(q,'C',1/q,1)
test(q,'B at H=0',1/q,1/q) if 0 else None
q0=1-a/r;g=None
