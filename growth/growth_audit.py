"""Additional checks. Verify spin intervals on all facets. Use the same counts as the wiring test."""
from growth_shell import *
from growth_rate import root
from growth_free import solve
def spin(m,n,a,b,T):
    X,S=topology(m,n)
    Y=X.copy()
    Y[:,1:]=(Y[:,1:]-.5)*(a+(b-a)*Y[:,:1]);Y[:,0]*=T
    # Test even sectors on all four faces of all tetrahedra including internal facets
    arr=[]
    for f in combinations(range(5),4):
        areas=[]
        for tri in combinations(f,3):
            v=Y[S[:,tri]]
            e=v[:,1:]-v[:,:1]
            areas.append(np.sqrt(np.linalg.det(e@e.transpose(0,2,1)))/2)
        arr.append(np.array(areas).T)
    A=np.vstack(arr)
    for M in (1000,100000):
        lo=2*np.floor(A*M/2)
        margin=np.min(lo.sum(axis=1)-2*lo.max(axis=1)-2)
        print('counts, min, worst triangle margin',M,lo.min(),margin)
        assert lo.min()>0 and margin>=0
def main():
    for m,n,a,b,T in [(2,3,2,3,2),(3,4,3,4,3),(5,6,5,6,5),(5,5,5,6,5),(6,5,6,5,5)]:
        print('geometry',m,n,a,b,T)
        spin(m,n,a,b,T)
        print('angular',*evaluate(m,n,a,b,T))
    print('width 5 to 6 with Lambda=0.03, vertex step in normalized units')
    # scale all lengths by 0.1 to use Lambda=3
    T=root(.5,.6)/.1
    print('lapse',T,'log growth per proper time',math.log(6/5)/T)
    spin(5,6,5,6,T)
    print('Euclidean slab at that time magnitude',*evaluate(5,6,5,6,T))
    for q in (.4,.8,1.2):
        print('change initial spatial grid',q,*solve(128,3,1,5,q))
if __name__=='__main__':main()
