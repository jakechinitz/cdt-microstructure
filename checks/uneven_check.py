# Are the evolution equations of layers.py Einstein's equations with a vacuum term? From the metric, symbolically.
import sympy as s
t,x,L=s.symbols('t x Lambda');X,S,P=[s.Function(n)(t,x) for n in ('X','s','P')]
c=[t,x]+list(s.symbols('y z'));g=s.diag(-1,s.exp(2*X),s.exp(2*S+2*P),s.exp(2*S-2*P));gi=g.inv()
Ga=[[[sum(gi[i,l]*(s.diff(g[l,j],c[k])+s.diff(g[l,k],c[j])-s.diff(g[j,k],c[l])) for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
R=s.zeros(4)
for a in range(4):
    for b in range(a,4):R[a,b]=s.simplify(sum(s.diff(Ga[l][a][b],c[l])-s.diff(Ga[l][a][l],c[b])+sum(Ga[l][l][m]*Ga[m][a][b]-Ga[l][b][m]*Ga[m][a][l] for m in range(4)) for l in range(4)))
D=lambda f:s.exp(-X)*s.diff(f,x);k,u,w=[s.diff(f,t) for f in (X,S,P)];v,r=D(S),D(P);th=k+2*u
rate={s.diff(X,t,2):L+2*(D(v)+v**2+r**2)-th*k,s.diff(S,t,2):L+D(v)+2*v**2-th*u,s.diff(P,t,2):D(r)+2*v*r-th*w}
E=[s.simplify((R[i,i]*gi[i,i]-L).subs(rate)) for i in (1,2,3)];print('space equations left over',E)
R0=sum(gi[i,i]*R[i,i] for i in range(4));H=s.simplify(2*(R[0,0]-g[0,0]*R0/2+L*g[0,0])-2*(2*k*u+u**2-w**2-2*D(v)-3*v**2-r**2-L)/2);print('energy rule left over',s.simplify(H.subs(rate)))
print('momentum rule left over',s.simplify(R[0,1]*s.exp(-X)+2*(D(u)-(k-u)*v+w*r)),'or',s.simplify(R[0,1]*s.exp(-X)-2*(D(u)-(k-u)*v+w*r)))
