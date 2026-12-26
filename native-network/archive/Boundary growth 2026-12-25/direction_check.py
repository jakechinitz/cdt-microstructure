"""Diagnostic: does the pre-generated direction list predict which spatial direction has the softest trial mode?"""
from cap_data import groups,read
from capped import data
from zones import dirs
from scipy.linalg import eigh
import numpy as np,csv
def traceless(A):
    return A-np.eye(4)*(np.trace(A)/4)
def cosine(A,B):return np.sum(A*B)/(np.linalg.norm(A)*np.linalg.norm(B))
def check(s,L,mats,f):
    V,_,_,cap,_=data(s)
    u=dirs(len(V)-1,s)
    C=np.cumsum(u[:,:,None]*u[:,None,:],axis=0)
    lines=[]
    for x in read(f,s,L):
        K,H=mats[np.minimum(x[1:],x[:-1]),abs(np.diff(x))].sum(0)
        K+=2*cap*np.eye(4);H+=2*cap*C[3]/12
        ev,v=eigh(K,H)
        soft=v[:,0]/np.linalg.norm(v[:,0])
        scatter=C[x.max()-1]/x.max()
        z=np.linalg.eigh(scatter)[1][:,-1]
        # Scalar Rayleigh anisotropy: large H per stiffness indicates low eigenvalue.
        q=traceless(H/H.trace()-K/K.trace())
        line=[x.max(),abs(soft@z)**2,cosine(q,traceless(scatter)),ev.std()/ev.mean(),np.linalg.norm(traceless(scatter))]
        lines.append(line)
    return np.array(lines).mean(0)
if __name__=='__main__':
    with open('direction_check.csv','x',newline='') as dest:
        w=csv.writer(dest);w.writerow('seed L directions top_alignment_squared quadrupole_cosine trial_cv scatter_size'.split())
        for seed in range(5):
            mats=np.load(f'ambient_{seed}.npz')['m']
            for f,s,L in groups():
                if s!=seed or f not in ('caps','caps_E'):continue
                row=check(s,L,mats,f)
                w.writerow([s,L,*row])
                print(s,L,row.round(3))
