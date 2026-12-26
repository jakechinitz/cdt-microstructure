"""Coordinate and bare gauge comparison for the regular event lattice."""
import numpy as np
from itertools import combinations
def run():
    n=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    def spans(tau,sign):
        return [round(sum(n[:m])@sum(n[:m])+sign*(tau*m)**2,12) for m in range(1,5)]
    print('event, Euclidean and Lorentzian',spans(1/3,1),spans(1/3,-1))
    print('I.2 equal-transfer spacing',4*np.sqrt(2)/3,'event ticks per product step for equal spatial d',4*np.sqrt(2))
    print('effective rho if forced to coincide',(3/4/3)**2-1)
    print('direction mean and second moment',np.mean(n,axis=0),n.T@n/4)
    # One vertex per primitive translation cell, six mixed parallelograms.
    E=np.array([n[j]-n[i] for i,j in combinations(range(4),2)])
    B=np.array([np.cross(n[i],n[j]) for i,j in combinations(range(4),2)])
    print('electric per tau^2',E.T@E,'magnetic',B.T@B)
    print('electric-magnetic match in the equal rhombus action',np.sqrt(np.trace(B.T@B)/np.trace(E.T@E)))
    print('magnetic multiplier required at 1/3',np.trace(E.T@E)/(9*np.trace(B.T@B)))
if __name__=='__main__':run()
