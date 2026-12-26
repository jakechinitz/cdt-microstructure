"""Separate zero-vacuum diagnostic. Average the action with its spatial inverse."""
from timing import *
from native import DIRECTIONS
class Both(Fast):
    def acceleration(self,g,v,vac):
        f=super().acceleration
        return (f(g,v,vac)+inv(f(inv(g),inv(v),vac)))/2

    def energy_field(self,g,v):
        V,B,T,ell,d,tet=self.terms(g,v,0)
        R=(ell*d).sum(axis=-1)/2
        for i,m in enumerate(DIRECTIONS):
            R+=np.roll(ell[...,i]*d[...,i],tuple(-m),axis=AX)/2
        return T-R/V

    def balance(self,g,v):
        return abs((self.energy_field(g,v)+inv(self.energy_field(inv(g),inv(v))))/2).max()

if __name__=='__main__':
    out=output('mirror')
    for n in (20,24):
        w=Both(n,8)
        c=Control(8)
        z=sample(start(n+1),n)
        rows=[]
        for j in range(6):
            if j:
                for _ in range(4):z=w.step(*z,0,.1)
            b=c.readings(sample(z,n+1),0)
            row=dict(t=.4*j,angular=w.balance(*z),energy=b['energy'],momentum=b['momentum'])
            print(n,row,flush=True)
            rows.append(row)
        write(out/f'n{n}.json',rows)
