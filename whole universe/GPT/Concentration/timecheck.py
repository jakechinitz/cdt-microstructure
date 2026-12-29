from metrics import *
from strict import solve_strict
from curved import fit
from verify_clocks import verify as exact
def check(stem):
    if Path(stem+'_exact.txt').exists() or Path(stem+'_quadratic.txt').exists() or solve_strict(stem) or fit(stem):
        return exact(stem)
    return dict(stem=stem,pieces=len(np.loadtxt(stem+'.txt')),type='unresolved',integer_checks=0)
if __name__=='__main__':
    out=[]
    for r in [0,1]:
        for s in paths(16000,r):
            for m in [8000,16000]:
                stem=s.name+f'_{m}'
                if Path(stem+'.txt').exists():out.append(check(stem))
    save('certs'+str(len(out))+'.csv',out)
    print(Counter(row['type'] for row in out))
