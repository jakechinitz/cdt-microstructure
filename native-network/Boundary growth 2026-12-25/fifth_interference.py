"""Split squared transition strength into same-parent terms and inter-parent interference."""
from fifth_reduce import earlier,root,here
from scipy.sparse import diags,load_npz
import numpy as np,csv
F,A=earlier()
G=[m.T@diags(a.astype(float))@m for m,a in zip(F,A[1:])]+[load_npz(root/'gram.npz').astype(float)]
h=np.ones(1)
with open(here/'fifth_interference.csv','w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow('source same_parent different_parent total target required_fraction_for_exact'.split())
    for i,g in enumerate(G):
        den=A[i]@h**2
        incoherent=g.diagonal()@h**2/den
        full=h@(g@h)/den
        target=240*(i+1)*(i+2)
        interference=full-incoherent
        ratio=(target-incoherent)/interference if interference>1e-8 else np.nan
        print(10*(i+1),incoherent,interference,full,target,ratio)
        wr.writerow([10*(i+1),incoherent,interference,full,target,ratio])
        if i<3:h=F[i]@h
print('max micro change through 2')
d=np.genfromtxt(here/'fifth_trace40.csv',delimiter=',',names=True)
print(max(1-d['micro10']))
