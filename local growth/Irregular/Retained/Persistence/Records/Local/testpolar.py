from pathlib import Path
import sys
directory=Path(__file__).resolve().parent
sys.path.insert(0,str(directory.parent))
import polar
from amplitude import *
from scipy.linalg import svdvals
def out(tag):
    d=directory/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    d.mkdir();print(d.name,flush=True);return d
def ratio(g,z):
    q=z/np.sqrt(g.vol)
    return (np.sum(g.w*abs(q[g.adj]-q[:,None])**2,axis=1)*g.factor)@g.vol
def check(rule):
    n=7;op=Update(coeff());a=op(np.zeros((n,)*3,bool),settings)
    b=op(next(fronts(n,1201,rule)),settings)
    T=polar.dense(a,b)
    x=np.sqrt(a.vol/a.vol.sum());y=np.sqrt(b.vol/b.vol.sum())
    left,w,right=np.linalg.svd(T-np.outer(y,y@T),full_matrices=False)
    Q=left[:,:-1]@right[:-1]+np.outer(y,x)
    C=Q*(T!=0)
    data={}
    for name,M in [('old',T),('polar',Q),('cut',C)]:
        s=svdvals(M)
        row=dict(min=s[-1],max=s[0],dc=np.linalg.norm(M@x-y),op_delta=svdvals(M-Q)[0],modes=[])
        for axis in [[1,0,0],[1,1,1],[1,-1,0]]:
            k=np.array(axis)*2*np.pi/n
            z=x*np.exp(1j*(a.pos@k))
            row['modes'].append(dict(k=axis,energy_ratio=ratio(b,M@z)/ratio(a,z),error=np.linalg.norm(M@z-y*np.exp(1j*(b.pos@k)))))
        data[name]=row
        print(rule,name,round(row['op_delta'],6),round(s[0],6),[round(u['energy_ratio'],4) for u in row['modes']],flush=True)
    return data
if __name__=='__main__':
    o=out('polar')
    for rule in ('threshold','seed'):save(o/(rule+'.json'),check(rule))
