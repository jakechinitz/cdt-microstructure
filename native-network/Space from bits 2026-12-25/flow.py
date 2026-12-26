# two masses: does light bending add? one common flow (speed^2 = total share, along its gradient) against bit by bit
import numpy as np
def bend(two,flow,b,R=1.,eps=1e-3):
    x=np.concatenate([-np.logspace(5,-4,60001),np.logspace(-4,5,60001)])
    src=[(0.,0.,1.)]+([(R,0.,1.)] if two else [])
    def I(y):
        sh=0;vx=0;gx=0;gy=0;lin=0
        for X,Y,M in src:
            dx=x-X;dy=y-Y;r=np.hypot(dx,dy);sh=sh+M/r;gx=gx+M*dx/r**3;gy=gy+M*dy/r**3;lin=lin+M/r*dx*dx/r**2
        cross=lin if not flow else sh*gx*gx/(gx*gx+gy*gy)
        return np.trapezoid(.5*sh+.5*cross,x)
    return -(I(b+eps)-I(b-eps))/(2*eps)
for b in (.5,1.,3.):
    e=sum(1/ (b) for _ in (0,1)) # each mass bends by 2a/b x 1/... compare with single
    s=bend(False,False,b);print('b %.1f  bit by bit: two / (2 x one) %.3f   common flow %.3f'%(b,bend(True,False,b)/(2*s),bend(True,True,b)/(2*s)))
